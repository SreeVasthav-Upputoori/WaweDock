"""PLIP as an interaction-classification backend.

PLIP (the Protein-Ligand Interaction Profiler) takes a single PDB file holding the receptor
*and* the ligand, protonates it with Open Babel, and then applies its own distance/angle rules
to report hydrogen bonds, hydrophobic contacts, pi-stacking, cation-pi, salt bridges, halogen
bonds, metal coordination and water bridges. It is the backend to prefer when it is installed:
it adds the hydrogens its own hydrogen-bond geometry needs instead of trusting whatever came out
of receptor preparation, and it is the only backend here that reports water-mediated bonds.

What this module does is translate between WaweDock and PLIP:

Building the complex
    PLIP is given receptor atoms first, renumbered from 1, then the pose as ``HETATM``/``LIG``
    records in the pose molecule's own atom order. Nothing is written to disk: the complex is
    handed over as a string.

Residue names
    PLIP asks Open Babel whether a residue is an amino acid, and Open Babel decides by name. The
    protonation-variant names PDB2PQR writes (HID/HIE/HIP/CYX/ASH/...) are not on that list, so
    PLIP would treat each of those residues as a *separate ligand* and leave it out of the
    binding site altogether. On trypsin that silently drops the catalytic histidine. Every
    variant is therefore renamed to its standard parent for PLIP's benefit (see
    :data:`VARIANT_RESIDUES`) and the original name is put back on the way out, so the table
    still reads ``HIP57:A``. Renaming also restores PLIP's charge rules, which look for literal
    ``ASP``/``GLU``/``ARG``/``HIS``/``LYS``.

Atom indices
    PLIP numbers ligand atoms in their own space, starting at 1, and protein atoms in the
    complex's. ``Mapper.mapid`` converts either back to the serial written into the complex,
    which is this module's own index into the receptor or the pose.

Known gap
    PLIP's ligand charge perception covers quaternary ammonium, sp3 amines, sulfonium,
    guanidine, carboxylate, phosphate and sulfonate, but *not* amidines. A benzamidine amidinium
    is reported as two hydrogen bonds to Asp189 rather than a salt bridge. This is PLIP's own
    rule, not a translation error, and it is one reason the other backends are kept.

PLIP is GPL-2.0 licensed, as is the Open Babel it needs. Both are therefore optional
(``pip install wawedock[plip]``) and neither is bundled into the distributed executable (see
``wawedock.spec``'s ``excludes``).
"""

from __future__ import annotations

import contextlib
import logging
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from rdkit import Chem

from mds.chem.interactions import (InteractionContact, InteractionResult, ResidueInteractions,
                                   _format_residue)
from mds.chem.report import PreparationError

log = logging.getLogger(__name__)

PLIP_CAVEAT = (
    "Interaction types are calculated from a docked pose by PLIP, which protonates the complex "
    "and then applies distance and angle rules. They are classifications of a predicted pose, "
    "not experimentally verified interactions.")

#: Protonation-variant residue names mapped to the standard name PLIP and Open Babel know.
#: PDB2PQR (and CHARMM, whose HSD/HSE/HSP appear in imported structures) write these; left
#: alone, each one is pulled out of the protein and profiled as its own ligand.
VARIANT_RESIDUES = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS", "CYT": "CYS",
    "ASH": "ASP", "ASQ": "ASP", "GLH": "GLU", "GLQ": "GLU",
    "LYN": "LYS", "ARN": "ARG", "TYM": "TYR", "NEUTRAL-LYS": "LYS",
}

#: The residue name and chain the pose is written under. Chain ``Z`` and number 900 are chosen
#: to stay clear of anything in a real receptor, so the pose is always findable afterwards.
LIGAND_RESNAME = "LIG"
LIGAND_CHAIN = "Z"
LIGAND_RESNUM = 900


def plip_available() -> bool:
    """Whether the PLIP backend can run here: PLIP, lxml and Open Babel all importable."""
    try:
        import lxml  # noqa: F401
        from openbabel import pybel  # noqa: F401
        from plip.structure.preparation import PDBComplex  # noqa: F401
    except Exception:  # noqa: BLE001 - any import failure means the backend is absent
        return False
    return True


class _Receptor:
    """A prepared receptor rewritten the way PLIP needs it, with the labels to undo that.

    ``lines`` are ATOM/HETATM records renumbered from serial 1 with variant residue names
    replaced; ``labels`` holds, per line, the original ``(chain, resname, resnum, icode)`` so a
    PLIP result can be labelled with the name the rest of the application uses.
    """

    __slots__ = ("lines", "labels", "residue_names", "display_labels")

    def __init__(self, lines, labels, residue_names, display_labels):
        self.lines: tuple[str, ...] = lines
        self.labels: tuple[tuple[str, str, int, str], ...] = labels
        #: ``(chain, number as written for PLIP)`` to the original residue name.
        self.residue_names: dict[tuple[str, int], str] = residue_names
        #: Renumbered inserted residues back to their original ``124A`` form, for display.
        self.display_labels: dict[str, str] = display_labels


def build_receptor(pdb_path: Path) -> _Receptor:
    """Read a prepared receptor and rewrite it into the form PLIP can profile."""
    pdb_path = Path(pdb_path)
    try:
        text = pdb_path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise PreparationError(f"Could not read the prepared receptor {pdb_path.name}: {exc}") from exc

    lines: list[str] = []
    labels: list[tuple[str, str, int, str]] = []
    residue_names: dict[tuple[str, int], str] = {}
    display_labels: dict[str, str] = {}
    renumbered: dict[tuple[str, int, str], int] = {}
    highest = 0

    for raw in text.splitlines():
        if not raw.startswith(("ATOM", "HETATM")):
            continue
        raw = f"{raw:<80}"
        chain = raw[21]
        resname = raw[17:20].strip()
        icode = raw[26].strip()
        try:
            resnum = int(raw[22:26])
        except ValueError:
            raise PreparationError(
                f"Could not read a residue number in {pdb_path.name} (line: {raw.strip()[:40]!r})")
        highest = max(highest, resnum)
        labels.append((chain, resname, resnum, icode))
        lines.append(raw)

    if not lines:
        raise PreparationError(f"No protein atoms found in {pdb_path.name}")

    # PLIP identifies a residue by number and chain only, so two residues sharing a number
    # through an insertion code would merge. Give the inserted ones free numbers above the
    # highest in the file and keep a map to show the real label again.
    rewritten: list[str] = []
    final_labels: list[tuple[str, str, int, str]] = []
    for serial, (raw, (chain, resname, resnum, icode)) in enumerate(zip(lines, labels), start=1):
        number = resnum
        if icode:
            key = (chain, resnum, icode)
            if key not in renumbered:
                highest += 1
                renumbered[key] = highest
                suffix = f":{chain}" if chain.strip() else ""
                display_labels[f"{resname}{highest}{suffix}"] = f"{resname}{resnum}{icode}{suffix}"
            number = renumbered[key]
        standard = VARIANT_RESIDUES.get(resname, resname)
        # Padded to the full 80 columns, and never stripped. PLIP throws away any ATOM record
        # whose text *ends* with "H", as a guard against PDBQT files; a trimmed hydrogen record
        # ends with its element symbol and so is silently dropped, taking every protein hydrogen
        # (about half the file) and most of the hydrogen bonds with it.
        rewritten.append(
            f"{raw[:6]}{serial:5d}{raw[11:17]}{standard:>3s}{raw[20:22]}{number:4d} {raw[27:]}"[:80]
            .ljust(80))
        final_labels.append((chain, resname, number, icode))
        residue_names.setdefault((chain, number), resname)

    return _Receptor(tuple(rewritten), tuple(final_labels), residue_names, display_labels)


def cached_receptor(path: Path) -> _Receptor:
    """:func:`build_receptor`, remembered until the file on disk changes."""
    path = Path(path).resolve()
    stat = path.stat()
    return _cached_receptor(str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


@lru_cache(maxsize=2)
def _cached_receptor(path: str, size: int, modified: int, changed: int) -> _Receptor:
    return build_receptor(Path(path))


def _pose_records(pose: Chem.Mol, first_serial: int) -> list[str]:
    """The pose as HETATM records, one per atom, in the molecule's own atom order."""
    if not pose.GetNumConformers():
        raise PreparationError("The pose has no 3D coordinates, so its interactions cannot "
                               "be classified.")
    conformer = pose.GetConformer()
    records = []
    for index, atom in enumerate(pose.GetAtoms()):
        point = conformer.GetAtomPosition(index)
        element = atom.GetSymbol()
        # A PDB atom name must be unique within the residue and fit four columns; the element
        # plus the atom's own number satisfies both and is never read back by us.
        name = f"{element}{index + 1}"[:4]
        charge = atom.GetFormalCharge()
        suffix = "" if not charge else f"{abs(charge)}{'+' if charge > 0 else '-'}"
        records.append(
            (f"HETATM{first_serial + index:5d} {name:<4s} {LIGAND_RESNAME:>3s} {LIGAND_CHAIN}"
             f"{LIGAND_RESNUM:4d}    {point.x:8.3f}{point.y:8.3f}{point.z:8.3f}"
             f"  1.00  0.00          {element:>2s}{suffix:<2s}")[:80].ljust(80))
    return records


def _scratch_dir() -> Path:
    """Where PLIP may leave the protonated complex it insists on writing."""
    import tempfile

    path = Path(tempfile.gettempdir()) / "wawedock-plip"
    path.mkdir(parents=True, exist_ok=True)
    return path


@contextlib.contextmanager
def _tolerate_missing_inchi():
    """Let PLIP ask for an InChI key that this Open Babel build cannot produce.

    PLIP writes an InChI key for every ligand it profiles. Open Babel is commonly built (the
    ``openbabel-wheel`` distribution included) without InChI support, and then the call raises
    ``ValueError`` and takes the whole analysis with it. The key is recorded for reporting and
    nothing here reads it, so an empty string is a faithful answer. Patched only for the
    duration of the run, because the shim is a lie everywhere else.
    """
    from openbabel import pybel

    original = pybel.Molecule.write

    def write(self, format="smi", *args, **kwargs):  # noqa: A002 - pybel's own parameter name
        if format in ("inchi", "inchikey"):
            try:
                return original(self, format, *args, **kwargs)
            except (ValueError, OSError):
                return ""
        return original(self, format, *args, **kwargs)

    pybel.Molecule.write = write
    try:
        yield
    finally:
        pybel.Molecule.write = original


def classify_with_plip(receptor_pdb: Path, pose: Chem.Mol, *,
                       protonate: bool = True) -> InteractionResult:
    """Profile one docked pose against a prepared receptor with PLIP.

    With ``protonate`` left on, PLIP adds the polar hydrogens its hydrogen-bond and water-bridge
    geometry depends on, which is the main reason to choose this backend. Turn it off to profile
    exactly the hydrogens already in the two structures.
    """
    if not plip_available():
        raise PreparationError(
            "PLIP is not installed. It is GPL-licensed and kept optional/separate from this "
            "program; install it with 'pip install plip lxml' (or 'pip install wawedock[plip]') "
            "into this same Python environment, then try again. It is not available in the "
            "packaged .exe.")

    from plip.basic import config
    from plip.structure.preparation import PDBComplex

    receptor = cached_receptor(Path(receptor_pdb))
    first = len(receptor.lines) + 1
    complex_pdb = "\n".join([*receptor.lines, *_pose_records(pose, first)]) + "\nEND\n"

    # PLIP keeps its options in module-level state. NOFIXFILE stops it writing a repaired copy
    # of the complex next to the working directory; NOHYDRO is its protonation switch.
    previous = (config.NOFIXFILE, config.NOHYDRO)
    config.NOFIXFILE = True
    config.NOHYDRO = not protonate
    plip_log = logging.getLogger("plip")
    was_level = plip_log.level
    plip_log.setLevel(logging.ERROR)
    try:
        with _tolerate_missing_inchi():
            structure = PDBComplex()
            # Protonating writes the protonated complex out, with no option to suppress it.
            # Keep that in a folder of our own under the system temp directory rather than
            # wherever the program happens to be running; the name is fixed, so it is one file
            # that is overwritten, not one per pose.
            structure.output_path = str(_scratch_dir())
            structure.load_pdb(complex_pdb, as_string=True)
            ligands = [lig for lig in structure.ligands if lig.hetid == LIGAND_RESNAME]
            if not ligands:
                raise PreparationError(
                    "PLIP did not find the docked pose in the complex it was given, so no "
                    "interactions could be classified.")
            ligand = ligands[0]
            structure.characterize_complex(ligand)
    except PreparationError:
        raise
    except Exception as exc:  # noqa: BLE001 - PLIP raises bare exceptions from several layers
        raise PreparationError(f"PLIP could not profile this pose ({exc})") from exc
    finally:
        config.NOFIXFILE, config.NOHYDRO = previous
        plip_log.setLevel(was_level)

    key = ":".join([ligand.hetid, ligand.chain, str(ligand.position)])
    interactions = structure.interaction_sets.get(key)
    if interactions is None:
        raise PreparationError("PLIP produced no interaction set for the docked pose.")

    mapper = _IndexMapper(structure, key, len(receptor.lines), pose.GetNumAtoms())
    contacts = _collect(interactions, mapper, receptor)

    by_residue: dict[str, list[str]] = {}
    for contact in contacts:
        labels = by_residue.setdefault(contact.residue, [])
        if contact.label not in labels:
            labels.append(contact.label)
    residues = [ResidueInteractions(residue, sorted(labels))
                for residue, labels in sorted(by_residue.items())]
    return InteractionResult(residues, None, len(contacts), contacts,
                             backend="plip", caveat=PLIP_CAVEAT)


class _IndexMapper:
    """Turns PLIP's atom indices back into indices into the pose and the receptor.

    PLIP reports ligand atoms in a space of their own that starts at 1, and protein atoms in the
    complex's. ``Mapper.mapid`` takes either back to the serial that was written into the
    complex, from which the original index follows: serials 1..``n_protein`` are receptor atoms,
    and the ``n_pose`` after them are the pose's atoms in order. Hydrogens PLIP added during
    protonation have no serial of their own and map to ``None``; their position is still known,
    because every interaction also carries coordinates.
    """

    def __init__(self, structure, bsid: str, n_protein: int, n_pose: int) -> None:
        self._mapper = structure.Mapper
        self._bsid = bsid
        self._n_protein = n_protein
        self._n_pose = n_pose

    def protein(self, idx: int) -> int | None:
        serial = self._serial(idx, "protein")
        if serial is None or not 1 <= serial <= self._n_protein:
            return None
        return serial - 1

    def ligand(self, idx: int) -> int | None:
        serial = self._serial(idx, "ligand")
        if serial is None or not self._n_protein < serial <= self._n_protein + self._n_pose:
            return None
        return serial - self._n_protein - 1

    def _serial(self, idx: int, which: str) -> int | None:
        try:
            return int(self._mapper.mapid(int(idx), mtype=which, bsid=self._bsid))
        except Exception:  # noqa: BLE001 - an added hydrogen simply is not in the map
            return None


def _indices(mapper: _IndexMapper, atoms, which: str) -> tuple[int, ...]:
    """The pose or receptor indices behind one end of an interaction, added hydrogens dropped."""
    convert = mapper.ligand if which == "ligand" else mapper.protein
    out = []
    for atom in atoms:
        index = convert(getattr(atom, "idx", atom))
        if index is not None and index not in out:
            out.append(index)
    return tuple(out)


def _centre(atoms) -> tuple[float, float, float] | None:
    """Where one end of an interaction sits, from the coordinates PLIP already carries."""
    points = [tuple(float(v) for v in atom.coords) for atom in atoms
              if getattr(atom, "coords", None) is not None]
    if not points:
        return None
    return tuple(sum(axis) / len(points) for axis in zip(*points))


def _collect(interactions, mapper: _IndexMapper, receptor: _Receptor) -> list[InteractionContact]:
    """Every interaction PLIP reported, as this application's own contacts."""
    from mds.chem.interactions import _INTERACTION_LABELS

    contacts: list[InteractionContact] = []

    def add(entry, interaction: str, ligand_atoms, protein_atoms) -> None:
        residue = _residue_label(entry, receptor)
        contacts.append(InteractionContact(
            residue, interaction, _INTERACTION_LABELS.get(interaction, interaction),
            _indices(mapper, ligand_atoms, "ligand"),
            _indices(mapper, protein_atoms, "protein"),
            _centre(ligand_atoms), _centre(protein_atoms)))

    for bond in getattr(interactions, "hbonds_pdon", ()):
        # The protein donates, so the ligand is the acceptor: ProLIF's HBAcceptor.
        add(bond, "HBAcceptor", [bond.a], [bond.d])
    for bond in getattr(interactions, "hbonds_ldon", ()):
        add(bond, "HBDonor", [bond.d], [bond.a])
    for contact in getattr(interactions, "hydrophobic_contacts", ()):
        add(contact, "Hydrophobic", [contact.ligatom], [contact.bsatom])
    for bridge in getattr(interactions, "water_bridges", ()):
        # Both heavy ends are reported; which one is the ligand's depends on the direction.
        ligand_atom, protein_atom = ((bridge.a, bridge.d) if bridge.protisdon
                                     else (bridge.d, bridge.a))
        add(bridge, "WaterBridge", [ligand_atom], [protein_atom])
    for bridge in getattr(interactions, "saltbridge_lneg", ()):
        add(bridge, "Anionic", bridge.negative.atoms, bridge.positive.atoms)
    for bridge in getattr(interactions, "saltbridge_pneg", ()):
        add(bridge, "Cationic", bridge.positive.atoms, bridge.negative.atoms)
    for stack in getattr(interactions, "pistacking", ()):
        kind = {"P": "FaceToFace", "T": "EdgeToFace"}.get(getattr(stack, "type", ""), "PiStacking")
        add(stack, kind, stack.ligandring.atoms, stack.proteinring.atoms)
    for pication in getattr(interactions, "pication_laro", ()):
        # The ligand brings the ring, the protein the charge.
        add(pication, "PiCation", pication.ring.atoms, pication.charge.atoms)
    for pication in getattr(interactions, "pication_paro", ()):
        add(pication, "CationPi", pication.charge.atoms, pication.ring.atoms)
    for halogen in getattr(interactions, "halogen_bonds", ()):
        # PLIP only looks for a ligand halogen donating to a protein acceptor.
        add(halogen, "XBDonor", [halogen.don.x], [halogen.acc.o])
    for metal in getattr(interactions, "metal_complexes", ()):
        ligand_atoms, protein_atoms = _metal_ends(metal)
        add(metal, "MetalAcceptor" if protein_atoms else "MetalDonor",
            ligand_atoms, protein_atoms)
    return contacts


def _metal_ends(metal):
    """Which end of a metal complex belongs to the ligand and which to the receptor.

    PLIP names the metal and the atom coordinating it separately and says where each came from.
    When the metal is part of the receptor (an ion in the structure) the ligand is chelating it.
    """
    target = getattr(metal, "target", None)
    location = str(getattr(metal, "location", ""))
    if location.startswith("ligand"):
        return ([metal.metal] if getattr(metal, "metal", None) else [],
                [target] if target is not None else [])
    return ([target] if target is not None else [],
            [metal.metal] if getattr(metal, "metal", None) else [])


def _residue_label(entry, receptor: _Receptor) -> str:
    """``HIP57:A``: the residue as the rest of the application names it, not as PLIP saw it.

    PLIP reports the standard name this module substituted, so the original is read back from
    the receptor by chain and number, and a renumbered insertion is turned back into its code.
    """
    chain = str(getattr(entry, "reschain", "") or "")
    try:
        number = int(getattr(entry, "resnr", 0))
    except (TypeError, ValueError):
        number = 0
    name = receptor.residue_names.get((chain, number)) or str(getattr(entry, "restype", "UNK"))
    label = _format_residue(f"{name}{number}:{chain}" if chain.strip() else f"{name}{number}")
    return receptor.display_labels.get(label, label)
