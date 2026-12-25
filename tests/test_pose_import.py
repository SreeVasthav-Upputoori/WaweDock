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


def test_a_file_without_bond_orders_is_refused_with_a_reason(tmp_path):
    path = tmp_path / "poses.pdbqt"
    path.write_text("MODEL 1\nENDMDL\n")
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
