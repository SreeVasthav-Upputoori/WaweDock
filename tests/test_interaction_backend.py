"""Which backend classifies interactions, and what the weakest one still gets right.

PLIP and ProLIF both need Open Babel, which is GPL-2.0 and so cannot be bundled in the
packaged application. Everything built on classified contacts (the Interactions screen,
the pharmacophore, PoseLab's interaction axis) therefore falls back to the distance-based
classification in :mod:`mds.chem.contacts`. These tests pin down which backend is picked
and in what order, that a result says which one produced it, and that the fallback gets
hydrogen-bond direction right, which is the one thing a pharmacophore cannot be wrong
about.
"""

from __future__ import annotations

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem", reason="Requires the optional RDKit backend",
                           exc_type=ImportError)
from rdkit.Chem import AllChem

from mds.chem import interactions, plip_backend
from mds.chem.contacts import DISTANCE_CAVEAT
from mds.chem.pharmacophore import derive


def _embedded(smiles: str):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def _write_pdb(path, atoms):
    """A minimal receptor: (atom name, residue name, residue number, xyz, element)."""
    lines = []
    for serial, (name, resname, resnum, xyz, element) in enumerate(atoms, 1):
        x, y, z = xyz
        lines.append(f"ATOM  {serial:5d} {name:<4s} {resname:>3s} A{resnum:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {element:>2s}")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _facing(mol, index, offset):
    """A point `offset` angstroms from one ligand atom, along x."""
    position = np.array(mol.GetConformer().GetAtomPosition(index))
    return tuple(position + np.array([offset, 0.0, 0.0]))


@pytest.fixture
def benzamidine_site(tmp_path):
    """Benzamidine with an aspartate carboxylate next to its amidine, as in trypsin's S1."""
    pose = _embedded("NC(=[NH2+])c1ccccc1")
    nitrogens = [a.GetIdx() for a in pose.GetAtoms() if a.GetSymbol() == "N"]
    carbon = next(a.GetIdx() for a in pose.GetAtoms()
                  if a.GetSymbol() == "C" and not a.GetIsAromatic())
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("OD1", "ASP", 189, _facing(pose, nitrogens[0], 2.8), "O"),
        ("OD2", "ASP", 189, _facing(pose, nitrogens[1], 2.9), "O"),
        ("CG", "ASP", 189, _facing(pose, carbon, 3.6), "C"),
    ])
    return pdb, pose


def _only(monkeypatch, *names: str) -> None:
    """Pretend only these backends are installed, whatever this machine actually has."""
    monkeypatch.setattr(interactions, "prolif_available", lambda: "prolif" in names)
    monkeypatch.setattr(plip_backend, "plip_available", lambda: "plip" in names)
    monkeypatch.setattr(interactions, "_preferred", "auto", raising=False)


def _without_prolif(monkeypatch):
    """No GPL backend at all, which is the packaged application's situation."""
    _only(monkeypatch, "distance")


# --------------------------------------------------------------- which backend


def test_without_open_babel_the_distance_backend_classifies_the_pose(monkeypatch,
                                                                     benzamidine_site):
    pdb, pose = benzamidine_site
    _without_prolif(monkeypatch)

    protein, result = interactions.classify(pdb, pose, diagram=False)

    assert protein is None, "the distance backend needs no protein model, so none is cached"
    assert result.backend == "distance"
    assert result.caveat == DISTANCE_CAVEAT
    assert result.contacts, "the fallback must produce contacts, not an empty result"
    assert result.n_interactions == len(result.contacts)
    assert [r.residue for r in result.residues] == ["ASP189:A"]


def test_with_open_babel_prolif_classifies_the_pose_and_its_model_is_cached(monkeypatch,
                                                                           benzamidine_site):
    pdb, pose = benzamidine_site
    _only(monkeypatch, "prolif")
    monkeypatch.setattr(interactions, "protein_to_rdkit", lambda path: f"model of {path.name}")
    seen = {}

    def fake(protein, ligand, diagram=True):
        seen.update(protein=protein, diagram=diagram)
        return interactions.InteractionResult([], None, 0, [])

    monkeypatch.setattr(interactions, "compute_interactions", fake)
    protein, result = interactions.classify(pdb, pose, diagram=False)

    assert seen == {"protein": "model of receptor.pdb", "diagram": False}
    assert protein == "model of receptor.pdb", "the caller caches this to skip the rebuild"
    assert result.backend == "prolif"
    assert result.caveat == interactions.CAVEAT


def test_a_cached_protein_model_is_reused_rather_than_rebuilt(monkeypatch, benzamidine_site):
    pdb, pose = benzamidine_site
    _only(monkeypatch, "prolif")
    monkeypatch.setattr(interactions, "protein_to_rdkit",
                        lambda path: pytest.fail("the cached model should have been used"))
    monkeypatch.setattr(interactions, "compute_interactions",
                        lambda protein, ligand, diagram=True:
                        interactions.InteractionResult([], None, 0, []))

    protein, _ = interactions.classify(pdb, pose, diagram=False, protein_rdkit="cached")
    assert protein == "cached"


# ------------------------------------------------------- what the fallback gets right


def test_an_amidine_facing_a_carboxylate_donates_rather_than_accepts(monkeypatch,
                                                                     benzamidine_site):
    """The direction a pharmacophore has to get right.

    ``RemoveHs`` without sanitising leaves ``GetTotalNumHs`` at zero, which would turn
    every donor into an acceptor; the flags are counted on the molecule as handed in.
    """
    pdb, pose = benzamidine_site
    _without_prolif(monkeypatch)

    _, result = interactions.classify(pdb, pose, diagram=False)
    kinds = {contact.interaction for contact in result.contacts}

    assert "HBDonor" in kinds
    assert "HBAcceptor" not in kinds, "both amidine nitrogens carry hydrogens"


def test_an_oxygen_with_no_hydrogen_accepts(monkeypatch, tmp_path):
    pose = _embedded("COc1ccccc1")
    oxygen = next(a.GetIdx() for a in pose.GetAtoms() if a.GetSymbol() == "O")
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("NZ", "LYS", 60, _facing(pose, oxygen, 2.9), "N"),
    ])
    _without_prolif(monkeypatch)

    _, result = interactions.classify(pdb, pose, diagram=False)
    kinds = {contact.interaction for contact in result.contacts}

    assert "HBAcceptor" in kinds
    assert "HBDonor" not in kinds, "an ether oxygen carries no hydrogen to donate"


def test_a_charged_amidine_salt_bridges_with_aspartate(monkeypatch, benzamidine_site):
    pdb, pose = benzamidine_site
    _without_prolif(monkeypatch)

    _, result = interactions.classify(pdb, pose, diagram=False)
    assert "Cationic" in {contact.interaction for contact in result.contacts}


def test_every_fallback_contact_carries_both_ends_so_it_can_be_drawn(monkeypatch,
                                                                     benzamidine_site):
    pdb, pose = benzamidine_site
    _without_prolif(monkeypatch)

    _, result = interactions.classify(pdb, pose, diagram=False)
    for contact in result.contacts:
        assert contact.ligand_xyz is not None and contact.protein_xyz is not None
        assert contact.label and contact.label != contact.interaction, "needs readable wording"


def test_a_pharmacophore_can_be_derived_without_open_babel(monkeypatch, benzamidine_site):
    """The point of the fallback: Derive is not a dead button in the packaged build."""
    pdb, pose = benzamidine_site
    _without_prolif(monkeypatch)

    _, result = interactions.classify(pdb, pose, diagram=False)
    pharmacophore = derive(result.contacts, pose, source="test")

    assert pharmacophore.features
    assert "Cation" in {feature.kind for feature in pharmacophore.features}


# ------------------------------------------------------- PoseLab's interaction axis


class _Context:
    """Enough of :class:`JobContext` for a job to report progress and not be cancelled."""

    def __init__(self) -> None:
        self.messages: list[str] = []

    def progress(self, percent: float, message: str = "") -> None:
        self.messages.append(message)

    def check_cancelled(self) -> None:
        return None


def test_poselab_measures_the_interaction_axis_without_open_babel(monkeypatch,
                                                                  benzamidine_site):
    """PoseLab's Interaction Tc column was dark in the packaged build before the fallback."""
    from mds.chem.pose_consistency import ConsistencyOptions
    from mds.jobs import science_jobs

    pdb, pose = benzamidine_site
    monkeypatch.setattr(science_jobs, "prolif_available", lambda: False)
    _without_prolif(monkeypatch)

    shifted = Chem.Mol(pose)
    conformer = shifted.GetConformer()
    for index in range(shifted.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        conformer.SetAtomPosition(index, (point.x + 0.4, point.y, point.z))

    options = ConsistencyOptions(shape=False, features=False)
    job = science_jobs.PoseConsistencyJob(pose, "reference", [("key", "pose 1", shifted)],
                                          options, receptor_pdb=pdb)
    _, results = job.run(_Context())

    (_, outcome), = results
    assert outcome.ifp_tanimoto is not None, "the axis must be measured, not skipped"
    assert outcome.ifp_tanimoto > 0
    assert not [note for note in outcome.notes if "Interaction" in note]


def test_the_interaction_axis_is_dropped_with_no_receptor_rather_than_crashing(monkeypatch,
                                                                              benzamidine_site):
    from mds.chem.pose_consistency import ConsistencyOptions
    from mds.jobs import science_jobs

    _, pose = benzamidine_site
    monkeypatch.setattr(science_jobs, "prolif_available", lambda: False)
    _without_prolif(monkeypatch)

    options = ConsistencyOptions(shape=False, features=False)
    job = science_jobs.PoseConsistencyJob(pose, "reference", [("key", "pose 1", Chem.Mol(pose))],
                                          options, receptor_pdb=None)
    _, results = job.run(_Context())

    (_, outcome), = results
    assert outcome.ifp_tanimoto is None
    assert any("No prepared receptor" in note for note in outcome.notes)
