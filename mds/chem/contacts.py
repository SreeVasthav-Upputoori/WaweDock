"""Distance-based protein-ligand contact analysis (deliberately conservative).

Everything reported here is a *geometric candidate* derived from distances only.  Angles,
protonation, water mediation and energetics are not evaluated, so none of these entries
is a verified interaction.  Use a dedicated tool (ProLIF/PLIP) and experimental evidence
before interpreting them chemically.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import gemmi
import numpy as np
from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from rdkit import Chem

CONTACT_CUTOFF = 4.5
HBOND_MAX = 3.5          # heavy-atom N/O ... N/O distance
SALT_BRIDGE_MAX = 4.0    # charged group centres
HYDROPHOBIC_MAX = 4.0    # C...C between non-polar carbons

_POS = {("ARG", "NH1"), ("ARG", "NH2"), ("ARG", "NE"), ("LYS", "NZ")}
_NEG = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
CAVEAT = ("Distance-based candidates only; angles, protonation and water-mediation were not "
          "evaluated. These are calculated geometric features, not verified interactions.")


@dataclass
class Contact:
    residue: str
    min_distance: float
    candidates: list[str] = field(default_factory=list)


#: Ring atoms of the aromatic side chains, by residue name. Tryptophan has two
#: fused rings and both stack, so both are listed.
AROMATIC_RINGS = {
    "PHE": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "TYR": (("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),),
    "HIS": (("CG", "ND1", "CD2", "CE1", "NE2"),),
    "HID": (("CG", "ND1", "CD2", "CE1", "NE2"),),
    "HIE": (("CG", "ND1", "CD2", "CE1", "NE2"),),
    "HIP": (("CG", "ND1", "CD2", "CE1", "NE2"),),
    "TRP": (("CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
            ("CG", "CD1", "NE1", "CE2", "CD2")),
}

#: Centroid separation at which two aromatic rings are taken to be stacking.
#: Generous on purpose: without ring normals the geometry cannot be checked, so
#: this is a candidate and is labelled as one.
PI_STACK_MAX = 5.5


@dataclass
class _ProteinAtoms:
    xyz: np.ndarray
    residue: list[str]
    resname: list[str]
    name: list[str]
    element: list[str]
    polar_carbon: np.ndarray
    #: (residue label, ring centroid, atom indices) for every aromatic side-chain ring.
    rings: list[tuple[str, np.ndarray, tuple[int, ...]]] = field(default_factory=list)


def load_protein_atoms(pdb: Path) -> _ProteinAtoms:
    st = gemmi.read_structure(str(pdb))
    xyz, residue, resname, name, element = [], [], [], [], []
    for ch in st[0]:
        for res in ch:
            for a in res:
                if a.is_hydrogen():
                    continue
                xyz.append([a.pos.x, a.pos.y, a.pos.z])
                residue.append(f"{res.name}{res.seqid.num}:{ch.name}")
                resname.append(res.name)
                name.append(a.name)
                element.append(a.element.name)
    # carbons bonded to N/O/S within 1.7 A are treated as polar (not hydrophobic)
    arr = np.asarray(xyz,dtype=float).reshape(-1,3)
    polar_c = _polar_carbon_flags(arr,element)
    return _ProteinAtoms(arr, residue, resname, name, element, polar_c,
                         _aromatic_rings(arr, residue, resname, name))


def _aromatic_rings(xyz: np.ndarray, residue: list[str], resname: list[str],
                    name: list[str]) -> list[tuple[str, np.ndarray, tuple[int, ...]]]:
    """Centroid of every aromatic side-chain ring, which is what a ring stacks against."""
    by_residue: dict[str, dict[str, int]] = {}
    kinds: dict[str, str] = {}
    for index, label in enumerate(residue):
        if resname[index] in AROMATIC_RINGS:
            by_residue.setdefault(label, {})[name[index]] = index
            kinds[label] = resname[index]
    rings = []
    for label, atoms in by_residue.items():
        for members in AROMATIC_RINGS[kinds[label]]:
            indices = tuple(atoms[a] for a in members if a in atoms)
            if len(indices) == len(members):
                rings.append((label, xyz[list(indices)].mean(axis=0), indices))
    return rings


def _polar_carbon_flags(arr:np.ndarray,element:list[str]) -> np.ndarray:
    polar_c = np.zeros(len(arr), dtype=bool)
    # Spatial buckets avoid a full protein-wide distance scan for every carbon.
    width=1.7
    grid={}
    for i,e in enumerate(element):
        if e in ("N","O","S"):
            key=tuple(np.floor(arr[i]/width).astype(int))
            grid.setdefault(key,[]).append(arr[i])
    for i,e in enumerate(element):
        if e!="C": continue
        cell=np.floor(arr[i]/width).astype(int)
        hit=False
        for x in (-1,0,1):
            for y in (-1,0,1):
                for z in (-1,0,1):
                    for near in grid.get((cell[0]+x,cell[1]+y,cell[2]+z),()):
                        if np.dot(near-arr[i],near-arr[i]) < width*width:
                            hit=True; break
                    if hit: break
                if hit: break
            if hit: break
        polar_c[i]=hit
    return polar_c



def cached_protein_atoms(path:Path) -> _ProteinAtoms:
    path=Path(path).resolve()
    stat=path.stat()
    return _cached_protein_atoms(str(path),stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)


@lru_cache(maxsize=2)
def _cached_protein_atoms(path:str,size:int,modified:int,changed:int) -> _ProteinAtoms:
    return load_protein_atoms(Path(path))


def pose_contacts(pose: Chem.Mol, protein: _ProteinAtoms, cutoff: float = CONTACT_CUTOFF) -> list[Contact]:
    from rdkit import Chem
    lig = Chem.RemoveHs(pose, sanitize=False)
    lxyz = np.array(lig.GetConformer().GetPositions())
    latoms = list(lig.GetAtoms())
    l_el = [a.GetSymbol() for a in latoms]
    l_charge = np.array([a.GetFormalCharge() for a in latoms])
    l_polar_c = np.array([a.GetSymbol() == "C" and any(n.GetSymbol() in ("N", "O", "S")
                                                      for n in a.GetNeighbors()) for a in latoms])

    contacts: dict[str, Contact] = {}
    for start,distances in contact_distance_blocks(protein.xyz,lxyz):
        for local in np.where(distances.min(axis=1) <= cutoff)[0]:
            pi=start+local
            res = protein.residue[pi]
            c = contacts.setdefault(res, Contact(res, float("inf")))
            c.min_distance = min(c.min_distance, float(distances[local].min()))
            for li in np.where(distances[local] <= cutoff)[0]:
                dist = float(distances[local, li])
                pe, le = protein.element[pi], l_el[li]
                if pe in ("N", "O") and le in ("N", "O") and dist <= HBOND_MAX:
                    _add(c, f"H-bond candidate: {protein.name[pi]}...{le}{li + 1} {dist:.2f} A")
                if pe == "C" and le == "C" and dist <= HYDROPHOBIC_MAX and \
                        not protein.polar_carbon[pi] and not l_polar_c[li]:
                    _add(c, "hydrophobic contact candidate")
                key = (protein.resname[pi], protein.name[pi])
                if dist <= SALT_BRIDGE_MAX and ((key in _POS and l_charge[li] < 0) or
                                                (key in _NEG and l_charge[li] > 0)):
                    _add(c, f"salt-bridge candidate ({protein.name[pi]}...{le}{li + 1} {dist:.2f} A)")
    return sorted(contacts.values(), key=lambda x: x.min_distance)


def contact_distance_blocks(protein_xyz:np.ndarray,ligand_xyz:np.ndarray,block_size:int=256):
    """Same Euclidean distances as the full matrix, with bounded protein rows."""
    for start in range(0,len(protein_xyz),block_size):
        delta=protein_xyz[start:start+block_size,None,:]-ligand_xyz[None,:,:]
        yield start,np.linalg.norm(delta,axis=-1)


def _add(contact: Contact, text: str) -> None:
    if text not in contact.candidates:
        contact.candidates.append(text)


# ---------------------------------------------------------------------------
# A bundled stand-in for the ProLIF classification
#
# ProLIF needs Open Babel, which is GPL-2.0 and is therefore not shipped inside
# the packaged application. Without a second backend, every feature built on
# classified interactions goes dark in the build most people download: the
# interaction fingerprint axis, the pharmacophore, and the sticks drawn in 3D.
#
# What follows classifies the same contacts from distances alone, using gemmi
# and numpy, both of which are bundled. It is a weaker instrument and says so:
# no angle is evaluated and no ring normal is checked, so everything it returns
# is a candidate. It is reported under the same record type as ProLIF's output
# so that everything downstream works unchanged, and :data:`DISTANCE_CAVEAT`
# travels with it so the difference is never silently lost.
# ---------------------------------------------------------------------------

DISTANCE_CAVEAT = ("Classified from distances alone, with no angle or ring-geometry test, "
                   "because the ProLIF backend (Open Babel) is not installed. These are "
                   "geometric candidates and will over-report compared with ProLIF.")

#: ProLIF's own interaction names, so results from either backend are interchangeable.
_HBOND_DONOR, _HBOND_ACCEPTOR = "HBDonor", "HBAcceptor"
_HYDROPHOBIC, _PI_STACKING = "Hydrophobic", "PiStacking"
_CATIONIC, _ANIONIC = "Cationic", "Anionic"

_DISTANCE_LABELS = {
    _HBOND_DONOR: "H-bond candidate (ligand donor)",
    _HBOND_ACCEPTOR: "H-bond candidate (ligand acceptor)",
    _HYDROPHOBIC: "Hydrophobic contact candidate",
    _PI_STACKING: "Pi-stacking candidate",
    _CATIONIC: "Salt-bridge candidate (ligand cation)",
    _ANIONIC: "Salt-bridge candidate (ligand anion)",
}


def classify_contacts(pose, protein: _ProteinAtoms, cutoff: float = CONTACT_CUTOFF) -> list:
    """Classify one pose's contacts from distances, as :class:`InteractionContact` records.

    The hydrogen-bond direction is decided by the ligand atom's own chemistry:
    an atom carrying a hydrogen can donate, so the ligand needs a donor there;
    one without is treated as an acceptor. That is the direction a pharmacophore
    has to get right, and it is the one thing distances alone cannot say.
    """
    from rdkit import Chem

    from mds.chem.interactions import InteractionContact

    heavy = Chem.RemoveHs(Chem.Mol(pose), sanitize=False)
    lig_xyz = np.array(heavy.GetConformer().GetPositions())
    atoms = list(heavy.GetAtoms())
    elements = [a.GetSymbol() for a in atoms]
    charges = np.array([a.GetFormalCharge() for a in atoms])
    # Counted on the molecule as given, not on the stripped copy. Removing
    # explicit hydrogens without sanitising leaves the count at zero, which
    # would call every donor an acceptor and invert the pharmacophore built
    # from these contacts. Heavy atoms keep their relative order, so the i-th
    # heavy atom of the original is the i-th atom here.
    has_hydrogen = np.array(_hydrogen_flags(pose), dtype=bool)[:len(atoms)]
    polar_carbon = np.array([a.GetSymbol() == "C" and any(n.GetSymbol() in ("N", "O", "S")
                                                          for n in a.GetNeighbors())
                             for a in atoms])

    found: dict[tuple[str, str, tuple[int, ...]], tuple] = {}

    def record(residue: str, kind: str, lig_atoms: tuple[int, ...],
               prot_atoms: tuple[int, ...]) -> None:
        key = (residue, kind, lig_atoms)
        if key not in found:
            found[key] = (prot_atoms,)

    for start, distances in contact_distance_blocks(protein.xyz, lig_xyz):
        for local in np.where(distances.min(axis=1) <= cutoff)[0]:
            pi = start + local
            residue = protein.residue[pi]
            prot_element, prot_name = protein.element[pi], protein.name[pi]
            for li in np.where(distances[local] <= cutoff)[0]:
                distance = float(distances[local, li])
                element = elements[li]
                if prot_element in ("N", "O") and element in ("N", "O") and distance <= HBOND_MAX:
                    kind = _HBOND_DONOR if has_hydrogen[li] else _HBOND_ACCEPTOR
                    record(residue, kind, (int(li),), (int(pi),))
                if (prot_element == "C" and element == "C" and distance <= HYDROPHOBIC_MAX
                        and not protein.polar_carbon[pi] and not polar_carbon[li]):
                    record(residue, _HYDROPHOBIC, (int(li),), (int(pi),))
                if distance <= SALT_BRIDGE_MAX:
                    key = (protein.resname[pi], prot_name)
                    if key in _POS and charges[li] < 0:
                        record(residue, _ANIONIC, (int(li),), (int(pi),))
                    elif key in _NEG and charges[li] > 0:
                        record(residue, _CATIONIC, (int(li),), (int(pi),))

    for residue, centroid, indices in protein.rings:
        for ring in heavy.GetRingInfo().AtomRings():
            if not all(heavy.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                continue
            ring_centre = lig_xyz[list(ring)].mean(axis=0)
            if float(np.linalg.norm(ring_centre - centroid)) <= PI_STACK_MAX:
                record(residue, _PI_STACKING, tuple(int(i) for i in ring), indices)

    contacts = []
    for (residue, kind, lig_atoms), (prot_atoms,) in found.items():
        contacts.append(InteractionContact(
            residue, kind, _DISTANCE_LABELS.get(kind, kind), lig_atoms, prot_atoms,
            tuple(lig_xyz[list(lig_atoms)].mean(axis=0)),
            tuple(protein.xyz[list(prot_atoms)].mean(axis=0))))
    contacts.sort(key=lambda c: (c.residue, c.interaction))
    return contacts


def _hydrogen_flags(pose) -> list[bool]:
    """For each heavy atom of ``pose``, in order, whether it carries a hydrogen."""
    flags = []
    for atom in pose.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        explicit = sum(1 for n in atom.GetNeighbors() if n.GetAtomicNum() == 1)
        flags.append(explicit > 0 or atom.GetNumImplicitHs() > 0 or atom.GetNumExplicitHs() > 0)
    return flags
