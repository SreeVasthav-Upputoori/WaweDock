"""PLIP as an interaction backend: that it is chosen, and that its answers are translated.

PLIP is handed one PDB file holding receptor and pose together and reports back in index spaces
and residue names of its own, so almost everything that can go wrong here is a translation bug
that still produces plausible-looking output. These tests pin down the three translations that
would be silently wrong: the residue names PDB2PQR writes, the atom indices, and the hydrogens.
"""

from __future__ import annotations

import pytest

Chem = pytest.importorskip("rdkit.Chem", reason="Requires the optional RDKit backend",
                           exc_type=ImportError)
from rdkit.Chem import AllChem

from mds.chem import interactions, plip_backend
from mds.chem.plip_backend import (VARIANT_RESIDUES, build_receptor, classify_with_plip,
                                   plip_available)
from mds.chem.report import PreparationError

requires_plip = pytest.mark.skipif(not plip_available(),
                                   reason="Requires the optional PLIP backend")


def _embedded(smiles: str):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def _write_pdb(path, atoms):
    """A minimal receptor. ``atoms`` is ``(name, resname, resnum, (x, y, z), element)``."""
    lines = []
    for serial, (name, resname, resnum, (x, y, z), element) in enumerate(atoms, start=1):
        lines.append(f"ATOM  {serial:5d} {name:<4s} {resname:>3s} A{resnum:4d}    "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}")
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    return path


# ------------------------------------------------------------------- choosing


def test_plip_is_preferred_over_prolif_when_both_are_installed(monkeypatch):
    monkeypatch.setattr(interactions, "prolif_available", lambda: True)
    monkeypatch.setattr(plip_backend, "plip_available", lambda: True)
    monkeypatch.setattr(interactions, "_preferred", "auto")

    assert interactions.available_backends() == ("plip", "prolif", "distance")
    assert interactions.resolve_backend() == "plip"


def test_a_backend_that_is_asked_for_but_absent_falls_back_instead_of_failing(monkeypatch):
    """A preference saved while PLIP was installed must not break the feature once it is gone."""
    monkeypatch.setattr(interactions, "prolif_available", lambda: True)
    monkeypatch.setattr(plip_backend, "plip_available", lambda: False)
    interactions.set_preferred_backend("plip")
    try:
        assert interactions.preferred_backend() == "plip", "the choice is remembered"
        assert interactions.resolve_backend() == "prolif", "but a backend that can run is used"
    finally:
        interactions.set_preferred_backend("auto")


def test_an_unknown_backend_name_is_not_accepted():
    interactions.set_preferred_backend("something-else")
    try:
        assert interactions.preferred_backend() == "auto"
    finally:
        interactions.set_preferred_backend("auto")


def test_asking_for_plip_without_it_installed_explains_how_to_get_it(monkeypatch, tmp_path):
    monkeypatch.setattr(plip_backend, "plip_available", lambda: False)
    pdb = _write_pdb(tmp_path / "receptor.pdb", [("OD1", "ASP", 189, (0.0, 0.0, 0.0), "O")])

    with pytest.raises(PreparationError, match="pip install"):
        classify_with_plip(pdb, _embedded("c1ccccc1"))


# ------------------------------------------------------- rewriting the complex


def test_protonation_variant_residues_are_renamed_for_plip_but_reported_as_written(tmp_path):
    """PLIP would profile HIP/CYX as ligands of their own and leave them out of the site.

    Open Babel decides what is an amino acid by name, and the names PDB2PQR writes are not on
    its list. Renaming them is what keeps the catalytic histidine inside the binding site.
    """
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("NE2", "HIP", 57, (0.0, 0.0, 0.0), "N"),
        ("SG", "CYX", 191, (3.0, 0.0, 0.0), "S"),
        ("OD1", "ASH", 102, (6.0, 0.0, 0.0), "O"),
    ])

    receptor = build_receptor(pdb)

    assert [line[17:20] for line in receptor.lines] == ["HIS", "CYS", "ASP"]
    assert receptor.residue_names == {("A", 57): "HIP", ("A", 191): "CYX", ("A", 102): "ASH"}


def test_every_variant_maps_to_a_name_open_babel_knows_as_an_amino_acid():
    standard = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
                "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
    assert set(VARIANT_RESIDUES.values()) <= standard


def test_records_are_padded_to_eighty_columns_so_hydrogens_survive(tmp_path):
    """PLIP throws away any ATOM record whose text ends with 'H'.

    It is guarding against PDBQT files. A trimmed hydrogen record ends with its element symbol,
    so trimming silently costs about half the file and most of the hydrogen bonds.
    """
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("N", "GLY", 10, (0.0, 0.0, 0.0), "N"),
        ("H", "GLY", 10, (1.0, 0.0, 0.0), "H"),
    ])

    lines = build_receptor(pdb).lines

    assert all(len(line) == 80 for line in lines)
    assert not any(line.endswith("H") for line in lines)


def test_inserted_residues_get_numbers_of_their_own(tmp_path):
    """PLIP identifies a residue by number and chain only, so 184 and 184A would merge."""
    pdb = tmp_path / "receptor.pdb"
    pdb.write_text(
        "ATOM      1  N   GLY A 184       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  N   GLY A 184A      3.000   0.000   0.000  1.00  0.00           N\n"
        "END\n", encoding="utf-8")

    receptor = build_receptor(pdb)
    numbers = [int(line[22:26]) for line in receptor.lines]

    assert numbers[0] == 184
    assert numbers[1] != 184, "the inserted residue needs a number PLIP will keep apart"
    assert receptor.display_labels == {f"GLY{numbers[1]}:A": "GLY184A:A"}


def test_the_rewritten_receptor_is_cached_until_the_file_changes(tmp_path):
    pdb = _write_pdb(tmp_path / "receptor.pdb", [("OD1", "ASP", 189, (0.0, 0.0, 0.0), "O")])

    first = plip_backend.cached_receptor(pdb)
    assert plip_backend.cached_receptor(pdb) is first

    _write_pdb(pdb, [("OD1", "ASP", 189, (0.0, 0.0, 0.0), "O"),
                     ("OD2", "ASP", 189, (1.2, 0.0, 0.0), "O")])
    assert len(plip_backend.cached_receptor(pdb).lines) == 2, "a changed file is read again"


def test_a_pose_with_no_coordinates_is_refused(tmp_path):
    pdb = _write_pdb(tmp_path / "receptor.pdb", [("OD1", "ASP", 189, (0.0, 0.0, 0.0), "O")])

    with pytest.raises(PreparationError, match="no 3D coordinates"):
        classify_with_plip(pdb, Chem.MolFromSmiles("c1ccccc1"))


def test_an_empty_receptor_is_refused(tmp_path):
    pdb = tmp_path / "empty.pdb"
    pdb.write_text("REMARK nothing here\nEND\n", encoding="utf-8")

    with pytest.raises(PreparationError, match="No protein atoms"):
        build_receptor(pdb)


# ------------------------------------------------------------ real profiling


@pytest.fixture
def phenol_site(tmp_path):
    """A phenol with an aspartate carboxylate placed to accept from its hydroxyl."""
    pose = _embedded("Oc1ccccc1")
    oxygen = next(a.GetIdx() for a in pose.GetAtoms() if a.GetSymbol() == "O")
    hydrogen = next(n.GetIdx() for n in pose.GetAtomWithIdx(oxygen).GetNeighbors()
                    if n.GetSymbol() == "H")
    conformer = pose.GetConformer()
    start = conformer.GetAtomPosition(oxygen)
    direction = conformer.GetAtomPosition(hydrogen) - start
    direction.Normalize()
    first = (start.x + direction.x * 2.8, start.y + direction.y * 2.8, start.z + direction.z * 2.8)
    second = (first[0] + 1.25, first[1], first[2])
    # A whole aspartate side chain, so Open Babel reads a carboxylate and PLIP a charge.
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("OD1", "ASP", 189, first, "O"),
        ("OD2", "ASP", 189, second, "O"),
        ("CG", "ASP", 189, ((first[0] + second[0]) / 2, first[1] + 1.2, first[2]), "C"),
    ])
    return pdb, pose, oxygen


@requires_plip
def test_plip_classifies_a_hydrogen_bond_and_says_it_was_plip(phenol_site):
    pdb, pose, _oxygen = phenol_site

    result = classify_with_plip(pdb, pose)

    assert result.backend == "plip"
    assert "PLIP" in result.caveat
    assert result.n_interactions, "the hydroxyl is 2.8 A from the carboxylate and pointed at it"
    assert {"HBDonor", "HBAcceptor"} & {c.interaction for c in result.contacts}
    assert result.network_html is None, "the backend classifies; classify() draws"


@requires_plip
def test_both_ends_of_every_contact_point_back_at_real_atoms(phenol_site):
    """The indices the 3D view and the pharmacophore read. A wrong one draws in the wrong place."""
    pdb, pose, _oxygen = phenol_site

    result = classify_with_plip(pdb, pose)
    receptor_atoms = len(plip_backend.cached_receptor(pdb).lines)

    assert result.contacts
    for contact in result.contacts:
        assert contact.ligand_atoms, f"{contact.interaction} has no ligand end"
        assert contact.protein_atoms, f"{contact.interaction} has no protein end"
        assert all(0 <= i < pose.GetNumAtoms() for i in contact.ligand_atoms)
        assert all(0 <= i < receptor_atoms for i in contact.protein_atoms)
        assert contact.ligand_xyz is not None and contact.protein_xyz is not None


@requires_plip
def test_the_ligand_index_is_the_pose_atom_plip_actually_meant(phenol_site):
    """PLIP numbers ligand atoms in a space of its own, starting again at 1."""
    pdb, pose, oxygen = phenol_site

    result = classify_with_plip(pdb, pose)
    bonded = {index for contact in result.contacts
              if contact.interaction in ("HBDonor", "HBAcceptor")
              for index in contact.ligand_atoms}

    assert oxygen in bonded, "the hydroxyl oxygen is the only ligand atom that can bond here"


@requires_plip
def test_a_residue_is_named_the_way_the_prepared_receptor_names_it(tmp_path):
    """PLIP reports the standard name this module substituted; the original must come back."""
    pose = _embedded("Oc1ccccc1")
    oxygen = next(a.GetIdx() for a in pose.GetAtoms() if a.GetSymbol() == "O")
    conformer = pose.GetConformer()
    start = conformer.GetAtomPosition(oxygen)
    pdb = _write_pdb(tmp_path / "receptor.pdb", [
        ("NE2", "HIP", 57, (start.x + 2.9, start.y, start.z), "N"),
        ("CE1", "HIP", 57, (start.x + 2.9, start.y + 1.3, start.z), "C"),
        ("ND1", "HIP", 57, (start.x + 4.1, start.y + 1.9, start.z), "N"),
    ])

    result = classify_with_plip(pdb, pose)

    residues = {entry.residue for entry in result.residues}
    assert residues == {"HIP57:A"}, \
        "HIS is the name PLIP was given back; HIP is the one the receptor carries"


@requires_plip
def test_classify_routes_to_plip_and_caches_no_protein_model(phenol_site, monkeypatch):
    """PLIP reads the receptor file itself, so there is no model worth keeping between poses."""
    pdb, pose, _oxygen = phenol_site
    monkeypatch.setattr(interactions, "_preferred", "auto")
    monkeypatch.setattr(interactions, "protein_to_rdkit",
                        lambda path: pytest.fail("PLIP must not build a ProLIF model"))

    protein, result = interactions.classify(pdb, pose, diagram=False)

    assert result.backend == "plip"
    assert protein is None


@requires_plip
def test_every_interaction_name_plip_reports_has_a_label_and_a_colour():
    """A name with no entry would draw grey and read as its raw PLIP name in the table."""
    from mds.chem.interactions import INTERACTION_COLORS, _INTERACTION_LABELS

    produced = {"HBDonor", "HBAcceptor", "Hydrophobic", "WaterBridge", "Anionic", "Cationic",
                "FaceToFace", "EdgeToFace", "PiStacking", "PiCation", "CationPi", "XBDonor",
                "MetalDonor", "MetalAcceptor"}
    assert produced <= set(_INTERACTION_LABELS)
    assert produced <= set(INTERACTION_COLORS)


# ------------------------------------------------------- PoseLab's interaction axis


class _Context:
    """Enough of :class:`JobContext` for a job to report progress and not be cancelled."""

    def __init__(self) -> None:
        self.messages: list[str] = []

    def progress(self, percent: float, message: str = "") -> None:
        self.messages.append(message)

    def check_cancelled(self) -> None:
        return None


@requires_plip
def test_poselab_measures_the_interaction_axis_through_plip(phenol_site, monkeypatch):
    from mds.chem.pose_consistency import ConsistencyOptions
    from mds.jobs import science_jobs

    pdb, pose, _oxygen = phenol_site
    monkeypatch.setattr(interactions, "_preferred", "plip")

    shifted = Chem.Mol(pose)
    conformer = shifted.GetConformer()
    for index in range(shifted.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        conformer.SetAtomPosition(index, (point.x + 0.3, point.y, point.z))

    options = ConsistencyOptions(shape=False, features=False)
    job = science_jobs.PoseConsistencyJob(pose, "reference", [("key", "pose 1", shifted)],
                                          options, receptor_pdb=pdb)
    _, results = job.run(_Context())

    (_, outcome), = results
    assert outcome.ifp_tanimoto is not None, "the axis must be measured, not skipped"
    assert not [note for note in outcome.notes if "Interaction axis unavailable" in note]


@requires_plip
def test_the_job_names_the_backend_it_will_use(phenol_site, monkeypatch):
    from mds.jobs import science_jobs

    pdb, pose, _oxygen = phenol_site
    monkeypatch.setattr(interactions, "_preferred", "plip")

    assert science_jobs.InteractionJob(pdb, pose).name == "Interaction analysis (PLIP)"


@requires_plip
def test_one_backend_is_used_for_every_pose_in_a_comparison(phenol_site, monkeypatch):
    """A fingerprint axis compares pose contacts to reference contacts.

    Classifying the two by different rules would make the number meaningless, so the backend is
    resolved once per job rather than per call.
    """
    from mds.chem.pose_consistency import ConsistencyOptions
    from mds.jobs import science_jobs

    pdb, pose, _oxygen = phenol_site
    monkeypatch.setattr(interactions, "_preferred", "auto")
    seen: list[str] = []
    real = interactions.classify

    def recording(receptor, mol, **kwargs):
        seen.append(kwargs.get("backend") or interactions.resolve_backend())
        return real(receptor, mol, **kwargs)

    monkeypatch.setattr(science_jobs, "classify", recording)

    options = ConsistencyOptions(shape=False, features=False)
    job = science_jobs.PoseConsistencyJob(
        pose, "reference",
        [("a", "pose 1", Chem.Mol(pose)), ("b", "pose 2", Chem.Mol(pose))],
        options, receptor_pdb=pdb)
    job.run(_Context())

    assert len(seen) == 3, "the reference and both poses"
    assert len(set(seen)) == 1, f"every pose must use one backend, saw {set(seen)}"
