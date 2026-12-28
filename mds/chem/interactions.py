"""Protein-ligand interaction fingerprinting (ProLIF) and a 2D interaction diagram.

Classifies contacts into named interaction types (hydrogen bond, hydrophobic, pi-stacking,
salt bridge, etc.) using ProLIF's geometric+chemical rules (distance *and* angle, not distance
alone). This is still a **calculated** classification from a docked pose, not an experimentally
verified interaction — see :data:`CAVEAT`.

Building the protein as an RDKit molecule
------------------------------------------
ProLIF needs correct bonds/aromaticity on the protein. RDKit's own PDB reader assigns bonds by
distance only and frequently mis-kekulizes rings; MDAnalysis's RDKit converter fails outright on
some residues; Gemmi's own monomer-library bond templates (used elsewhere in this app) only cover
the standard residue names and not PDB2PQR's protonation-variant names (HID/HIE/ASH/CYX/...), so
they cannot be reused here without a much larger bundled template set. Open Babel's residue-aware
bond perception handles every variant reliably, so it builds the bonds/aromaticity (as a MOL2
block), while residue names/numbers/chains are re-attached from Gemmi's parse of the *same*
file — the two readers visit atoms in the same, file order (verified on real structures), so
atoms are matched by index.

Open Babel is GPL-2.0 licensed. It is therefore an *optional* dependency
(``pip install wawedock[interactions]``) and is never bundled into the distributed executable
(see ``wawedock.spec``'s ``excludes``) — this feature is simply unavailable in that build unless
Open Babel is installed separately into the same environment.
"""

from __future__ import annotations

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from rdkit import Chem

import json
import logging
import math
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import gemmi

from mds.chem.report import PreparationError

log = logging.getLogger(__name__)

CAVEAT = ("Interaction types are calculated from a docked pose using ProLIF's geometric and "
          "chemical rules (distance and angle, not distance alone). They are classifications of "
          "a predicted pose, not experimentally verified interactions.")

_INTERACTION_LABELS = {
    "HBDonor": "H-bond (ligand donor)", "HBAcceptor": "H-bond (ligand acceptor)",
    "Hydrophobic": "Hydrophobic contact", "PiStacking": "Pi-stacking", "PiCation": "Cation-pi",
    "CationPi": "Pi-cation", "Cationic": "Salt bridge (ligand cation)",
    "Anionic": "Salt bridge (ligand anion)", "XBDonor": "Halogen bond (ligand donor)",
    "XBAcceptor": "Halogen bond (ligand acceptor)", "MetalDonor": "Metal coordination",
    "MetalAcceptor": "Metal coordination", "VdWContact": "Van der Waals contact",
    "EdgeToFace": "Pi-stacking (edge-to-face)", "FaceToFace": "Pi-stacking (face-to-face)",
    # Only PLIP reports water-mediated bonds, and only when the receptor still has its waters.
    "WaterBridge": "Water-mediated H-bond",
}

#: One colour per kind of interaction, used both for the 3D sticks and for the
#: legend beside them so the two can never disagree. Kinds that mean the same
#: thing to a reader share a colour; hydrogen bonds keep the green they are
#: drawn in by convention, and van der Waals contacts are deliberately faint
#: because they are the weakest claim in the set.
INTERACTION_COLORS = {
    "HBDonor": "#128A4E", "HBAcceptor": "#128A4E",
    "Hydrophobic": "#B07D2B",
    "PiStacking": "#7B4FB5", "EdgeToFace": "#7B4FB5", "FaceToFace": "#7B4FB5",
    "PiCation": "#C2185B", "CationPi": "#C2185B",
    "Cationic": "#064DFF", "Anionic": "#C62828",
    "XBDonor": "#0097A7", "XBAcceptor": "#0097A7",
    "MetalDonor": "#5D4037", "MetalAcceptor": "#5D4037",
    "VdWContact": "#BDBDBD",
    # A paler relative of the hydrogen-bond green: the same kind of bond, one water further off.
    "WaterBridge": "#4FA47A",
}


@dataclass
class ResidueInteractions:
    residue: str                         # e.g. "ASP25:A"
    interactions: list[str] = field(default_factory=list)   # human-readable labels


@dataclass(frozen=True)
class InteractionContact:
    """One classified interaction, with the atoms ProLIF held responsible for it.

    ``ligand_atoms`` indexes the pose molecule itself (ProLIF's ``parent_indices``), so a
    caller can read those atoms' coordinates straight from the pose conformer, and
    ``protein_atoms`` does the same for the receptor.

    ``ligand_xyz`` and ``protein_xyz`` are the two ends of the interaction, each the mean
    position of the atoms at that end. They are carried here so that drawing the contact in
    3D needs neither molecule, which keeps the viewer out of the chemistry layer.
    """

    residue: str                         # e.g. "ASP25:A"
    interaction: str                     # ProLIF's own name, e.g. "HBDonor"
    label: str                           # human-readable label
    ligand_atoms: tuple[int, ...]        # atom indices into the pose molecule
    protein_atoms: tuple[int, ...] = ()  # atom indices into the receptor molecule
    ligand_xyz: tuple[float, float, float] | None = None
    protein_xyz: tuple[float, float, float] | None = None


@dataclass
class InteractionResult:
    residues: list[ResidueInteractions]
    network_html: str | None             # standalone HTML page for the 2D diagram, or None
    n_interactions: int
    contacts: list[InteractionContact] = field(default_factory=list)
    #: Which backend classified these: "prolif" (distance and angle) or
    #: "distance" (the bundled fallback). Shown, never hidden: the two are not
    #: the same strength of evidence.
    backend: str = "prolif"
    caveat: str = CAVEAT


def protein_to_rdkit(pdb_path: Path) -> Chem.Mol:
    """Build an RDKit molecule for a prepared receptor PDB with correct bonds and residue labels."""
    from rdkit import Chem
    try:
        from openbabel import pybel
    except ImportError as exc:
        raise PreparationError(
            "Interaction analysis needs Open Babel, which is not installed. It is GPL-licensed "
            "and kept optional/separate from this program; install it with "
            "'pip install openbabel-wheel' (or 'pip install wawedock[interactions]') into this "
            "same Python environment, then try again. It is not available in the packaged .exe."
        ) from exc

    pdb_path = Path(pdb_path)
    st = gemmi.read_structure(str(pdb_path))
    if not len(st) or not st[0].count_atom_sites():
        raise PreparationError(f"No protein atoms found in {pdb_path.name}")
    labels = []
    residue_ids = set()
    display_labels = {}
    next_number = max(res.seqid.num for ch in st[0] for res in ch) + 1
    for ch in st[0]:
        for res in ch:
            # ProLIF ignores insertion codes. Give inserted residues unique internal
            # numbers and retain a display mapping for the table and network diagram.
            icode = res.seqid.icode.strip()
            key = (ch.name, res.name, res.seqid.num, icode)
            if key in residue_ids:
                raise PreparationError(
                    f"Ambiguous residue identifier {res.name}{res.seqid} in chain {ch.name!r}"
                )
            residue_ids.add(key)
            number = res.seqid.num
            if icode:
                number = next_number
                next_number += 1
                chain_suffix = f".{ch.name}" if ch.name else ""
                display_labels[f"{res.name}{number}{chain_suffix}"] = (
                    f"{res.name}{res.seqid.num}{icode}{chain_suffix}")
            labels.extend((ch.name, res.name, number, icode, atom) for atom in res)

    ob_mol = next(pybel.readfile("pdb", str(pdb_path)), None)
    if ob_mol is None:
        raise PreparationError(f"Open Babel could not read {pdb_path.name}")
    mol = Chem.MolFromMol2Block(ob_mol.write("mol2"), removeHs=False, sanitize=False)
    if mol is None or mol.GetNumAtoms() != len(labels):
        raise PreparationError(f"Atom count mismatch while building the interaction model for "
                               f"{pdb_path.name} ({'parse failed' if mol is None else f'{mol.GetNumAtoms()} vs {len(labels)}'})")
    # Skip kekulization: Open Babel already assigned correct aromaticity; RDKit's own
    # kekulization occasionally fails on unusual ring systems even when the structure is valid.
    flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
    problems = Chem.SanitizeMol(mol, sanitizeOps=flags, catchErrors=True)
    if problems:
        raise PreparationError(f"Could not sanitise the protein model for interaction analysis "
                               f"({problems!r})")

    rw = Chem.RWMol(mol)
    conf = mol.GetConformer()
    for i, (chain, resname, resnum, icode, atom) in enumerate(labels):
        rd_atom = mol.GetAtomWithIdx(i)
        pos = conf.GetAtomPosition(i)
        distance = math.dist((pos.x, pos.y, pos.z), (atom.pos.x, atom.pos.y, atom.pos.z))
        # MOL2 rounds coordinates, so allow a small tolerance but never assign
        # residue labels solely on the basis of matching atom counts.
        if rd_atom.GetAtomicNum() != atom.element.atomic_number or not distance <= 0.002:
            raise PreparationError(
                f"Atom order mismatch at atom {i + 1} while building the interaction "
                f"model for {pdb_path.name}"
            )
        info = Chem.AtomPDBResidueInfo()
        info.SetChainId(chain)
        info.SetResidueName(f"{resname:<3}")
        info.SetResidueNumber(int(resnum))
        info.SetInsertionCode(icode)
        info.SetName(f"{atom.name:>4}")
        rw.GetAtomWithIdx(i).SetMonomerInfo(info)
    result = rw.GetMol()
    result.SetProp("_mds_residue_labels", json.dumps(display_labels))
    return result


def compute_interactions(protein_rdkit: Chem.Mol, pose: Chem.Mol, *, diagram: bool = True) -> InteractionResult:
    """Run a ProLIF fingerprint for one docked pose against the prepared receptor."""
    from rdkit import Chem
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        import prolif
        from prolif.molecule import Molecule

    prot_mol = Molecule(protein_rdkit)
    lig_mol = Molecule.from_rdkit(Chem.Mol(pose))
    display_labels = (json.loads(protein_rdkit.GetProp("_mds_residue_labels"))
                      if protein_rdkit.HasProp("_mds_residue_labels") else {})

    fp = prolif.Fingerprint(interactions=[
        "Hydrophobic", "HBDonor", "HBAcceptor", "PiStacking", "Anionic", "Cationic",
        "CationPi", "PiCation", "VdWContact", "XBDonor", "XBAcceptor",
        "MetalDonor", "MetalAcceptor",
    ], vicinity_cutoff=10.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # n_jobs=1: a single pose is fast enough sequentially, and this method may run inside a
        # worker thread (QThreadPool), where spawning a multiprocessing pool is unsafe on Windows.
        # Use a conservative vicinity filter: pi-stacking allows centroid
        # distances up to 6.5 A, so the default 6 A atom cutoff is too narrow.
        fp.run_from_iterable([lig_mol], prot_mol, progress=False, n_jobs=1)

    by_residue: dict[str, list[str]] = {}
    contacts: list[InteractionContact] = []
    n = 0
    if fp.ifp:
        for data in fp.ifp[0].interactions():
            key = _format_residue(display_labels.get(str(data.protein), str(data.protein)))
            human = _INTERACTION_LABELS.get(data.interaction, data.interaction)
            by_residue.setdefault(key, [])
            if human not in by_residue[key]:
                by_residue[key].append(human)
            ligand_atoms = _end_atoms(data.metadata, "ligand")
            protein_atoms = _end_atoms(data.metadata, "protein")
            contacts.append(InteractionContact(
                key, data.interaction, human, ligand_atoms, protein_atoms,
                _mean_position(pose, ligand_atoms),
                _mean_position(protein_rdkit, protein_atoms)))
            n += 1

    residues = [ResidueInteractions(res, sorted(types)) for res, types in sorted(by_residue.items())]

    html = None
    if diagram and n:
        try:
            html = _build_network_html(fp, lig_mol, display_labels)
        except Exception:  # noqa: BLE001 — diagram is a bonus; never fail the analysis for it
            log.warning("Could not build the interaction diagram", exc_info=True)
            html = None
    return InteractionResult(residues, html, n, contacts)


def prolif_available() -> bool:
    """Whether the ProLIF backend can run here, which means whether Open Babel is installed."""
    try:
        from openbabel import openbabel  # noqa: F401
    except Exception:  # noqa: BLE001 - any import failure means the backend is absent
        return False
    return True


#: The backends in the order ``auto`` prefers them, best evidence first.
#:
#: PLIP leads because it protonates the complex itself rather than trusting the hydrogens
#: receptor preparation happened to leave, it is the only one that reports water-mediated
#: bonds, and its rules are the ones most papers quote. ProLIF is a close second on geometry
#: and is the only backend that draws the 2D diagram, so it stays worth choosing by hand. The
#: distance fallback is last: it is bundled, so it is what the packaged .exe falls back to, and
#: it reports geometric candidates rather than classified interactions.
BACKENDS = ("plip", "prolif", "distance")

#: Short names for the user interface, which has to say which one produced a result.
BACKEND_NAMES = {"plip": "PLIP", "prolif": "ProLIF", "distance": "distance-based"}

_preferred = "auto"


def backend_available(name: str) -> bool:
    """Whether one named backend can run in this environment."""
    if name == "distance":
        return True          # pure numpy and gemmi, both bundled
    if name == "prolif":
        return prolif_available()
    if name == "plip":
        from mds.chem.plip_backend import plip_available
        return plip_available()
    return False


def available_backends() -> tuple[str, ...]:
    """The backends installed here, in :data:`BACKENDS` order. Never empty."""
    return tuple(name for name in BACKENDS if backend_available(name))


def set_preferred_backend(name: str) -> None:
    """Choose the backend to classify with, or ``"auto"`` for the best one installed.

    A name that is not a backend, or one whose libraries are missing, is accepted and simply
    resolves to the best available: a preference saved when a library was installed must not
    stop the feature working after it is removed.
    """
    global _preferred
    _preferred = name if name in BACKENDS or name == "auto" else "auto"


def preferred_backend() -> str:
    """The backend that has been asked for, which is not always one that can run."""
    return _preferred


def backend_caveat(name: str) -> str:
    """What a result from this backend may and may not be read as."""
    if name == "plip":
        from mds.chem.plip_backend import PLIP_CAVEAT
        return PLIP_CAVEAT
    if name == "prolif":
        return CAVEAT
    from mds.chem.contacts import DISTANCE_CAVEAT
    return DISTANCE_CAVEAT


def resolve_backend(preferred: str | None = None) -> str:
    """The backend that will actually classify: the one asked for if it can run, else the best."""
    wanted = preferred or _preferred
    if wanted in BACKENDS and backend_available(wanted):
        return wanted
    return available_backends()[0]


def classify(receptor_pdb: Path, pose: "Chem.Mol", *, diagram: bool = True,
             protein_rdkit=None, backend: str | None = None) -> tuple[object, InteractionResult]:
    """Classify a pose's contacts with the chosen backend, or the best one installed.

    PLIP and ProLIF both test distance *and* angle; PLIP also protonates the complex first.
    Both are GPL-licensed and so cannot be bundled, and the packaged application therefore falls
    back to the distance-only classification in :mod:`mds.chem.contacts`. That backend is weaker
    and says so in the result's caveat; the alternative was for every feature built on classified
    contacts to be missing from the build most people download.

    Returns the protein model to cache (``None`` for every backend but ProLIF, which is the only
    one that builds one) and the result.
    """
    from mds.chem.contacts import DISTANCE_CAVEAT, cached_protein_atoms, classify_contacts

    chosen = resolve_backend(backend)

    if chosen == "plip":
        from mds.chem.plip_backend import classify_with_plip
        return None, classify_with_plip(Path(receptor_pdb), pose)

    if chosen == "prolif":
        protein = protein_rdkit if protein_rdkit is not None else protein_to_rdkit(receptor_pdb)
        return protein, compute_interactions(protein, pose, diagram=diagram)

    contacts = classify_contacts(pose, cached_protein_atoms(Path(receptor_pdb)))
    by_residue: dict[str, list[str]] = {}
    for contact in contacts:
        labels = by_residue.setdefault(contact.residue, [])
        if contact.label not in labels:
            labels.append(contact.label)
    residues = [ResidueInteractions(residue, sorted(labels))
                for residue, labels in sorted(by_residue.items())]
    return None, InteractionResult(residues, None, len(contacts), contacts,
                                   backend="distance", caveat=DISTANCE_CAVEAT)


def _end_atoms(metadata, end: str) -> tuple[int, ...]:
    """The atom indices behind one end of an interaction, or () when ProLIF omits them.

    ``parent_indices`` maps back to the whole molecule; ``indices`` is residue-local and would be
    wrong for a multi-residue ligand, so it is never used as a substitute.
    """
    indices = (metadata or {}).get("parent_indices", {}).get(end, ())
    return tuple(int(i) for i in indices)


def _mean_position(mol, indices: tuple[int, ...]) -> tuple[float, float, float] | None:
    """Where one end of an interaction sits: the mean position of its atoms."""
    if not indices or mol is None or not mol.GetNumConformers():
        return None
    conformer = mol.GetConformer()
    total = [0.0, 0.0, 0.0]
    for index in indices:
        point = conformer.GetAtomPosition(int(index))
        total[0] += point.x
        total[1] += point.y
        total[2] += point.z
    return tuple(value / len(indices) for value in total)


def _format_residue(prot_res) -> str:
    # ProLIF ResidueId string form is like "ASP25.A" -> normalise to "ASP25:A"
    text = str(prot_res)
    return text.replace(".", ":") if ":" not in text else text


def _build_network_html(fp, lig_mol, display_labels=None) -> str:
    from prolif.plotting.network import LigNetwork

    # prolif.molecule.Molecule IS an rdkit.Chem.Mol subclass; pass it directly.
    net = LigNetwork.from_fingerprint(fp, lig_mol, kind="frame", frame=0, display_all=False)
    html = net._get_html()
    for internal, original in (display_labels or {}).items():
        html = html.replace(json.dumps(internal), json.dumps(original))
    # ProLIF's template loads vis-network's JS and CSS from unpkg.com; replace both with the
    # vendored copies (mds/assets/viewer/vis-network.min.{js,css}) so the diagram renders with
    # no network access. The caller sets the QWebEngineView base URL to that same folder.
    html = re.sub(r'src="https://unpkg\.com/vis-network[^"]*\.js"', 'src="vis-network.min.js"', html)
    html = re.sub(r'href="https://unpkg\.com/vis-network[^"]*\.css"', 'href="vis-network.min.css"', html)
    return html
