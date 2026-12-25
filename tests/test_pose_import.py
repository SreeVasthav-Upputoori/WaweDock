"""Reading docked poses from files this program did not write.

PoseLab is worth having to someone who already has results from Vina, smina,
Glide or GOLD. These tests cover what happens at that door: what is accepted,
what is refused and why, and that nothing is guessed on the way in.
"""

from __future__ import annotations

import pytest

from mds.chem.pose_import import (PoseImportError, read_poses, read_reference,
                                  scores_comparable, _strip_pose_suffix)


def _write_sdf(path, entries):
    """Write a tiny multi-pose SDF. Each entry is (name, {tag: value})."""
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom

    writer = Chem.SDWriter(str(path))
    for name, props in entries:
        mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
        rdDistGeom.EmbedMolecule(mol, randomSeed=11)
        mol.SetProp("_Name", name)
        for tag, value in props.items():
            mol.SetProp(tag, str(value))
        writer.write(mol)
    writer.close()
    return path


def test_poses_group_into_compounds_by_name(tmp_path):
    path = _write_sdf(tmp_path / "docked.sdf", [
        ("aspirin_pose_1", {}), ("aspirin_pose_2", {}), ("caffeine_pose_1", {})])
    result = read_poses(path)
    assert result.compounds == ["aspirin", "caffeine"]
    assert [p.rank for p in result.poses] == [1, 2, 1]
    assert result.poses[1].label == "aspirin #2"


def test_pose_order_in_the_file_is_the_ranking_and_is_not_resorted(tmp_path):
    path = _write_sdf(tmp_path / "d.sdf", [
        ("lig", {"minimizedAffinity": -5.0}),
        ("lig", {"minimizedAffinity": -9.0}),      # out of order on purpose
    ])
    result = read_poses(path)
    assert [p.score for p in result.poses] == [-5.0, -9.0]
    assert [p.rank for p in result.poses] == [1, 2]


def test_the_score_is_read_under_whichever_tag_the_program_used(tmp_path):
    smina = _write_sdf(tmp_path / "smina.sdf", [("a", {"minimizedAffinity": -7.5})])
    glide = _write_sdf(tmp_path / "glide.sdf", [("b", {"r_i_docking_score": -9.25})])
    gold = _write_sdf(tmp_path / "gold.sdf", [("c", {"Gold.PLP.Fitness": 71.4})])
    assert read_poses(smina).poses[0].score == -7.5
    assert read_poses(glide).poses[0].score_tag == "r_i_docking_score"
    assert read_poses(gold).poses[0].score == 71.4


def test_scores_from_two_programs_are_not_treated_as_comparable(tmp_path):
    smina = _write_sdf(tmp_path / "s.sdf", [("a", {"minimizedAffinity": -7.5})])
    gold = _write_sdf(tmp_path / "g.sdf", [("b", {"Gold.PLP.Fitness": 71.4})])
    assert scores_comparable(read_poses(smina))
    assert not scores_comparable(read_poses([smina, gold]))


def test_a_pdb_is_refused_because_nothing_in_it_rebuilds_the_bonds(tmp_path):
    path = tmp_path / "poses.pdb"
    path.write_text("ATOM      1  C   LIG A   1       0.0   0.0   0.0\nEND\n")
    with pytest.raises(PoseImportError) as exc:
        read_poses(path)
    assert "bond orders" in str(exc.value)
    assert "SDF" in str(exc.value), "the message has to say what to do instead"


def test_an_unreadable_file_is_skipped_and_the_rest_still_import(tmp_path):
    good = _write_sdf(tmp_path / "good.sdf", [("a", {})])
    bad = tmp_path / "bad.sdf"
    bad.write_text("this is not a molfile\n")
    result = read_poses([good, bad])
    assert result.compounds == ["a"]
    assert result.skipped and "bad.sdf" in result.skipped[0]


def test_every_file_failing_is_an_error_not_an_empty_result(tmp_path):
    bad = tmp_path / "bad.sdf"
    bad.write_text("not a molfile\n")
    with pytest.raises(PoseImportError):
        read_poses(bad)


def test_a_reference_file_must_hold_exactly_one_pose(tmp_path):
    one = _write_sdf(tmp_path / "ref.sdf", [("BEN", {})])
    many = _write_sdf(tmp_path / "many.sdf", [("BEN", {}), ("BEN", {})])
    assert read_reference(one).GetProp("_Name") == "BEN"
    with pytest.raises(PoseImportError) as exc:
        read_reference(many)
    assert "one pose" in str(exc.value)


def test_a_pose_with_no_coordinates_is_refused(tmp_path):
    from rdkit import Chem

    path = tmp_path / "flat.sdf"
    writer = Chem.SDWriter(str(path))
    writer.write(Chem.MolFromSmiles("CCO"))     # no conformer
    writer.close()
    with pytest.raises(PoseImportError) as exc:
        read_poses(path)
    assert "coordinates" in str(exc.value)


@pytest.mark.parametrize("name, expected", [
    ("aspirin_pose_1", "aspirin"), ("aspirin-2", "aspirin"), ("lig conf 3", "lig"),
    ("CHEMBL25_mode_10", "CHEMBL25"), ("benzamidine", "benzamidine"), ("7", "7"),
])
def test_a_trailing_pose_number_does_not_split_a_compound(name, expected):
    assert _strip_pose_suffix(name) == expected


def test_the_job_input_is_the_shape_the_consistency_job_expects(tmp_path):
    path = _write_sdf(tmp_path / "d.sdf", [("a", {}), ("a", {})])
    triples = read_poses(path).as_job_input()
    assert triples[0][0] == ("a", 1)
    assert triples[0][1] == "a #1"
    assert triples[0][2].GetNumConformers() == 1


# ---------------------------------------------------------------- PDBQT
import glob
from pathlib import Path

DEMO_PDBQT = sorted(glob.glob("docs/demo/run/project/runs/*/*/conf1/poses.pdbqt"))
needs_demo = pytest.mark.skipif(not DEMO_PDBQT, reason="no cached demo run on this machine")


@needs_demo
def test_a_meeko_pdbqt_is_rebuilt_with_its_real_bond_orders():
    from rdkit import Chem

    result = read_poses([Path(DEMO_PDBQT[0])])
    pose = result.poses[0]
    smiles = Chem.MolToSmiles(Chem.RemoveHs(pose.mol))
    assert "c1ccccc1" in smiles or "c1ccc" in smiles, smiles
    assert pose.mol.GetNumConformers() == 1, "one molecule per pose, not one carrying them all"


@needs_demo
def test_the_vina_score_is_read_from_the_pdbqt():
    result = read_poses([Path(DEMO_PDBQT[0])])
    assert result.poses[0].score_tag == "vina_affinity"
    assert result.poses[0].score < 0
    # Vina writes its poses best first, so pose 1 must not be worse than pose 2.
    assert result.poses[0].score <= result.poses[1].score


@needs_demo
def test_a_run_laid_out_as_ligand_conf_poses_names_the_ligand():
    """``aspirin/conf1/poses.pdbqt`` is aspirin, not "conf1" and not "poses"."""
    result = read_poses([Path(p) for p in DEMO_PDBQT])
    assert len(result.compounds) == len(DEMO_PDBQT), result.compounds
    assert "conf1" not in result.compounds and "poses" not in result.compounds


def test_a_pdbqt_without_a_smiles_record_is_refused_with_the_remedy(tmp_path):
    path = tmp_path / "old.pdbqt"
    path.write_text("MODEL 1\nATOM      1  C   LIG A   1       0.0   0.0   0.0\nENDMDL\n")
    with pytest.raises(PoseImportError) as exc:
        read_poses(path)
    assert "REMARK SMILES" in str(exc.value)
    assert "Meeko" in str(exc.value), "the message has to say what to do instead"


def test_two_different_molecules_never_share_one_compound_name(tmp_path):
    """Names come from files, and two files can offer the same one."""
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom

    def write(folder, smiles):
        folder.mkdir(parents=True)
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        rdDistGeom.EmbedMolecule(mol, randomSeed=7)
        writer = Chem.SDWriter(str(folder / "poses.sdf"))
        writer.write(mol)
        writer.close()
        return folder / "poses.sdf"

    one = write(tmp_path / "a" / "ligand", "CCO")
    two = write(tmp_path / "b" / "ligand", "c1ccccc1O")
    result = read_poses([one, two])
    assert len(result.compounds) == 2, result.compounds
    assert result.compounds[0] == "ligand"
    assert result.compounds[1] != "ligand", "the second must not be merged into the first"


def test_the_same_molecule_in_two_files_stays_one_compound(tmp_path):
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom

    def write(folder):
        folder.mkdir(parents=True)
        mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        rdDistGeom.EmbedMolecule(mol, randomSeed=7)
        writer = Chem.SDWriter(str(folder / "poses.sdf"))
        writer.write(mol)
        writer.close()
        return folder / "poses.sdf"

    result = read_poses([write(tmp_path / "a" / "lig"), write(tmp_path / "b" / "lig")])
    assert result.compounds == ["lig"]
    assert [p.rank for p in result.poses] == [1, 2]
