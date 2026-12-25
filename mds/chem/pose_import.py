"""Read docked poses and a reference pose from files this program did not write.

Why this exists
---------------
The analysis in :mod:`mds.chem.pose_consistency` only ever saw poses from a run
made here. That makes it useless to the person who already has results from
Vina, smina, Glide or GOLD and wants to know which of their compounds land the
way a known binder does. PoseLab takes files, so the analysis is worth having
without first redoing the docking.

What is deliberately not done
-----------------------------
Nothing here invents chemistry. Bond orders are taken from the file and never
guessed, because a wrong bond order silently corrupts every RMSD and every
pharmacophore feature measured afterwards.

PDBQT does not record bond orders in its own right, but Meeko (the standard
ligand preparation for Vina, and the one this program uses) writes a
``REMARK SMILES`` line into the file, and that is enough to rebuild the
molecule exactly. A PDBQT carrying it is read; one prepared by an older tool
that does not write it is refused, and the message says what to do instead.

Scores are read if the file records one, under whichever tag the writing
program used, and are carried only as a label. They are never compared across
sources: a GlideScore and a Vina kcal/mol are different quantities, and
:func:`scores_comparable` is what the caller asks before ranking on them.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from rdkit import Chem

#: SD tags that docking programs write their score under, best known first.
#: The value is the unit the program reports, used only to say so on screen.
SCORE_TAGS: tuple[tuple[str, str], ...] = (
    ("Score_kcal_per_mol", "kcal/mol"),         # this program's own SDF export
    ("minimizedAffinity", "kcal/mol"),          # smina, gnina
    ("CNNaffinity", "pK"),                      # gnina
    ("vina_affinity", "kcal/mol"),
    ("Vina score", "kcal/mol"),
    ("docking_score", ""),
    ("r_i_docking_score", "kcal/mol"),          # Glide
    ("r_i_glide_gscore", "kcal/mol"),           # Glide
    ("Gold.PLP.Fitness", "fitness"),            # GOLD, higher is better
    ("Gold.Goldscore.Fitness", "fitness"),
    ("Gold.ChemPLP.Fitness", "fitness"),
    ("MolDock Score", ""),
    ("SCORE", ""),
    ("Score", ""),
)

#: Tags whose score improves as it goes up, rather than down.
HIGHER_IS_BETTER = {"Gold.PLP.Fitness", "Gold.Goldscore.Fitness", "Gold.ChemPLP.Fitness",
                    "CNNaffinity"}

SUPPORTED_SUFFIXES = (".sdf", ".sd", ".mol", ".mol2", ".pdbqt")

#: Names a docking program gives its own files and folders, which say nothing
#: about the compound. A path is walked outwards past these, because runs are
#: usually laid out as ``<ligand>/conf1/poses.pdbqt`` and the part worth taking
#: is the one further up.
_GENERIC_PARTS = {"poses", "out", "output", "docked", "result", "results", "ligand_out",
                  "vina_out", "docking", "runs"}
_GENERIC_PATTERN = re.compile(r"^(?:conf(?:ormer)?|pose|mode|rank|run|model|replica)[\s_\-]*\d*$",
                              re.IGNORECASE)

CAVEAT = ("Poses were read from files this program did not produce. Scores are reported as the "
          "writing program recorded them and are not comparable between programs, so the ranking "
          "here is by binding-mode agreement with the reference, never by score.")


def example_files() -> tuple[Path, Path]:
    """The reference and the docked poses shipped as PoseLab's worked example.

    Real data, not a mock-up: benzamidine's crystal pose from 3PTB, and four
    compounds docked against trypsin in an actual run of this program. The
    scores in the file are the scores that run produced.
    """
    from mds.core.paths import data_dir

    folder = Path(data_dir()) / "example"
    return folder / "poselab_reference.sdf", folder / "poselab_docked.sdf"


class PoseImportError(Exception):
    """A file could not be read as docked poses, with a reason fit to show a user."""


@dataclass
class ImportedPose:
    """One pose read from a file."""

    compound: str
    rank: int
    mol: "Chem.Mol"
    score: float | None = None
    score_tag: str = ""
    source: Path | None = None

    @property
    def label(self) -> str:
        return f"{self.compound} #{self.rank}"

    @property
    def key(self) -> tuple[str, int]:
        return (self.compound, self.rank)


@dataclass
class ImportedPoses:
    """Everything read from one import, with what had to be skipped and why."""

    poses: list[ImportedPose] = field(default_factory=list)
    skipped: list[str] = field(default_factory=list)
    sources: list[Path] = field(default_factory=list)

    @property
    def compounds(self) -> list[str]:
        seen: list[str] = []
        for pose in self.poses:
            if pose.compound not in seen:
                seen.append(pose.compound)
        return seen

    @property
    def score_tags(self) -> set[str]:
        return {pose.score_tag for pose in self.poses if pose.score_tag}

    def as_job_input(self) -> list[tuple[tuple[str, int], str, "Chem.Mol"]]:
        """The ``(key, label, molecule)`` triples the consistency job expects."""
        return [(pose.key, pose.label, pose.mol) for pose in self.poses]


def scores_comparable(poses: ImportedPoses) -> bool:
    """Whether every pose's score came from the same program, so they can be ranked together."""
    return len(poses.score_tags) <= 1


def read_reference(path: Path) -> "Chem.Mol":
    """Read the one molecule a reference file holds, with its bonds as the file gives them."""
    molecules = _read_molecules(Path(path))
    if not molecules:
        raise PoseImportError(f"No molecule could be read from {Path(path).name}.")
    if len(molecules) > 1:
        raise PoseImportError(
            f"{Path(path).name} holds {len(molecules)} molecules. A reference is one pose: "
            "split the file, or load the single pose you want to measure against.")
    return molecules[0]


def read_poses(paths: list[Path] | Path) -> ImportedPoses:
    """Read docked poses from one or more files, grouping them into compounds.

    Poses are numbered in the order the file gives them, which is the order every
    docking program writes its ranking in. Nothing is re-sorted here, because a
    file whose poses are not in rank order would then be silently renumbered.
    """
    if isinstance(paths, (str, Path)):
        paths = [Path(paths)]
    result = ImportedPoses()
    counts: dict[str, int] = {}
    identities: dict[str, str] = {}
    for path in [Path(p) for p in paths]:
        result.sources.append(path)
        try:
            molecules = _read_molecules(path)
        except PoseImportError as exc:
            result.skipped.append(str(exc))
            continue
        if not molecules:
            result.skipped.append(f"{path.name}: no molecule could be read.")
            continue
        for index, mol in enumerate(molecules):
            name = _compound_name(mol, path, index)
            name = _disambiguate(name, mol, path, identities, counts)
            counts[name] = counts.get(name, 0) + 1
            score, tag = _score_of(mol)
            result.poses.append(ImportedPose(name, counts[name], mol, score, tag, path))
    if not result.poses:
        raise PoseImportError("No poses could be read. " + (
            " ".join(result.skipped) or "Supported formats are SDF, MOL and MOL2."))
    return result


# ---------------------------------------------------------------- reading
def _read_molecules(path: Path) -> list["Chem.Mol"]:
    from rdkit import Chem
    from rdkit import RDLogger

    if not path.is_file():
        raise PoseImportError(f"{path} does not exist.")
    suffix = path.suffix.lower()
    if suffix == ".pdbqt":
        return _read_pdbqt(path)
    if suffix in (".pdb", ".ent"):
        raise PoseImportError(
            f"{path.name} is a PDB file, which does not record bond orders and carries nothing "
            "to rebuild them from. Guessing them would corrupt every RMSD and feature measured "
            "from the pose. Convert the poses to SDF first, keeping their order.")
    if suffix not in SUPPORTED_SUFFIXES:
        raise PoseImportError(f"{path.name}: unsupported format. Use SDF, MOL, MOL2 or PDBQT.")

    RDLogger.DisableLog("rdApp.*")
    try:
        if suffix == ".mol2":
            molecules = [Chem.MolFromMol2File(str(path), removeHs=False, sanitize=True)]
        else:
            molecules = list(Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True))
    finally:
        RDLogger.EnableLog("rdApp.*")
    kept = [m for m in molecules if m is not None and _has_3d_coordinates(m)]
    if molecules and not kept:
        raise PoseImportError(
            f"{path.name}: every entry failed to parse, or none carries 3D coordinates. "
            "A pose needs coordinates; a 2D sketch cannot be compared with a binding mode.")
    return kept


def _disambiguate(name: str, mol: "Chem.Mol", path: Path, identities: dict[str, str],
                  counts: dict[str, int]) -> str:
    """Keep two different molecules from sharing one compound name.

    Names come from files, and two files can easily offer the same one. Letting
    them merge would put one compound's poses under another's name and make
    every count on the screen wrong, so a clash is given a distinct name
    instead.
    """
    from rdkit import Chem

    try:
        identity = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol)))
    except Exception:  # noqa: BLE001 - an unreadable identity just means no merging
        identity = f"{path}#{counts.get(name, 0)}"
    known = identities.get(name)
    if known is None:
        identities[name] = identity
        return name
    if known == identity:
        return name
    for suffix in [path.stem, path.parent.name, *(str(n) for n in range(2, 100))]:
        candidate = f"{name} ({suffix})" if suffix else name
        if identities.get(candidate) in (None, identity):
            identities[candidate] = identity
            return candidate
    return name


def _has_3d_coordinates(mol: "Chem.Mol") -> bool:
    """Whether this entry is a pose and not a flat sketch.

    A molecule written without coordinates comes back with a 2D conformer, so
    counting conformers is not enough: the z axis has to carry something.
    """
    if not mol.GetNumConformers():
        return False
    conformer = mol.GetConformer()
    if conformer.Is3D():
        return True
    return any(abs(conformer.GetAtomPosition(i).z) > 1e-6 for i in range(mol.GetNumAtoms()))


def _read_pdbqt(path: Path) -> list["Chem.Mol"]:
    """Rebuild each docked pose in a PDBQT from the SMILES Meeko wrote into it.

    The whole file is handed to Meeko at once, which gives back one molecule
    carrying every pose as a conformer. Those are split here, one molecule per
    pose, because everything downstream measures a single pose at a time.
    """
    from rdkit import Chem

    text = path.read_text(errors="replace")
    if "REMARK SMILES" not in text:
        raise PoseImportError(
            f"{path.name} has no REMARK SMILES line, so there is nothing in it to rebuild the "
            "bond orders from. It was prepared by a tool that does not record them. Prepare the "
            "ligand with Meeko, or convert the poses to SDF with the correct bond orders.")
    try:
        from meeko import PDBQTMolecule, RDKitMolCreate
        pdbqt = PDBQTMolecule(text, is_dlg=False, skip_typing=True)
        built = [m for m in RDKitMolCreate.from_pdbqt_mol(pdbqt) if m is not None]
    except PoseImportError:
        raise
    except Exception as exc:  # noqa: BLE001 - any failure here is one message to the user
        raise PoseImportError(f"{path.name} could not be rebuilt as molecules: {exc}") from exc
    if not built:
        raise PoseImportError(f"{path.name}: no pose could be rebuilt from it.")

    scores = _pdbqt_scores(text)
    molecules: list[Chem.Mol] = []
    for source in built:
        for index in range(source.GetNumConformers()):
            pose = Chem.Mol(source, confId=source.GetConformer(index).GetId())
            pose.RemoveAllConformers()
            pose.AddConformer(Chem.Conformer(source.GetConformer(index)), assignId=True)
            if len(molecules) < len(scores):
                pose.SetProp("vina_affinity", f"{scores[len(molecules)]:g}")
            molecules.append(pose)
    return molecules


_VINA_RESULT = re.compile(r"^REMARK VINA RESULT:\s+(-?\d+\.?\d*)", re.MULTILINE)


def _pdbqt_scores(text: str) -> list[float]:
    """The per-pose scores a Vina-family program wrote into the file, in file order."""
    return [float(match.group(1)) for match in _VINA_RESULT.finditer(text)]


def _compound_name(mol: "Chem.Mol", path: Path, index: int) -> str:
    """What to call this pose's compound: its own name, else the file it came from."""
    for prop in ("_Name", "Compound", "Name", "Title", "ID"):
        if mol.HasProp(prop):
            raw = mol.GetProp(prop).strip()
            if raw:
                return _strip_pose_suffix(raw)
    return _name_from_path(path)


def _name_from_path(path: Path) -> str:
    """Name a nameless pose after the first part of its path that says anything.

    A run laid out as ``aspirin/conf1/poses.pdbqt`` has two meaningless parts
    before the one that matters. Taking the nearest folder blindly would call
    every compound "conf1" and quietly merge the whole screen into one.
    """
    parts = [path.stem, *[parent.name for parent in path.parents]]
    for part in parts:
        if part and part.casefold() not in _GENERIC_PARTS and not _GENERIC_PATTERN.match(part):
            return part
    return path.stem


_POSE_SUFFIX = re.compile(r"[\s_\-]*(?:pose|conf(?:ormer)?|mode|rank)?[\s_\-]*\d+\s*$",
                          re.IGNORECASE)


def _strip_pose_suffix(name: str) -> str:
    """Drop a trailing pose number so a compound's poses group under one name.

    ``aspirin_pose_1`` and ``aspirin_pose_2`` are one compound. A name that is
    nothing but a number is left alone, because removing it would leave nothing.
    """
    stripped = _POSE_SUFFIX.sub("", name).strip(" _-")
    return stripped or name


def _score_of(mol: "Chem.Mol") -> tuple[float | None, str]:
    """The score the writing program recorded, and the tag it used, if there is one."""
    for tag, _unit in SCORE_TAGS:
        if mol.HasProp(tag):
            try:
                return float(str(mol.GetProp(tag)).split()[0]), tag
            except (ValueError, IndexError):
                continue
    return None, ""
