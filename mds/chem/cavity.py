"""Grid-based cavity and surface analysis.

The implementation is a transparent geometric approximation. It does not predict druggability,
binding affinity or a crystallographically exact solvent-excluded surface.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

VDW_RADII = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
}


@dataclass(frozen=True)
class Cavity:
    id: int
    center: tuple[float, float, float]
    volume_a3: float
    surface_area_a2: float
    residue_count: int
    residues: tuple[str, ...] = field(default_factory=tuple)


@dataclass(frozen=True)
class CavityResult:
    source: str
    probe_radius_a: float
    grid_spacing_a: float
    region_center: tuple[float, float, float]
    region_size: tuple[float, float, float]
    cavities: list[Cavity]
    caveat: str


def residue_label(chain: str, resname: str, seqid: int, icode: str = "") -> str:
    chain_text = chain or "(blank)"
    return f"{resname}{seqid}{icode}:{chain_text}"


def _protein_atoms(structure):
    atoms = []
    if not len(structure):
        raise ValueError("The structure contains no models")
    excluded = {"HOH", "WAT", "DOD", "H2O"}
    for chain in structure[0]:
        for residue in chain:
            resname = residue.name.strip().upper()
            if resname in excluded:
                continue
            for atom in residue:
                if atom.element.atomic_number == 1:
                    continue
                atoms.append((
                    np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float),
                    atom.element.name.upper(),
                    residue_label(chain.name, residue.name.strip().upper(),
                                  residue.seqid.num, residue.seqid.icode.strip()),
                ))
    if not atoms:
        raise ValueError("The structure contains no non-hydrogen protein or polymer atoms")
    return atoms


def analyze_cavity(
    source: Path,
    *,
    probe_radius: float = 1.4,
    grid_spacing: float = 0.8,
    center: tuple[float, float, float] | None = None,
    size: tuple[float, float, float] | None = None,
    progress=None,
) -> CavityResult:
    """Detect enclosed cavities using a probe-expanded VDW grid."""
    import gemmi
    from scipy import ndimage
    from scipy.spatial import cKDTree

    source = Path(source)
    if not source.is_file():
        raise ValueError(f"Structure not found: {source}")
    if probe_radius <= 0:
        raise ValueError("Probe radius must be positive")
    if not 0.4 <= grid_spacing <= 2.0:
        raise ValueError("Grid spacing must be between 0.4 and 2.0 Angstrom")

    structure = gemmi.read_structure(str(source))
    atoms = _protein_atoms(structure)
    coords = np.array([a[0] for a in atoms], dtype=float)
    residual = np.array([a[1] for a in atoms])
    residue_names = [a[2] for a in atoms]

    if center is None:
        center_coords = (coords.min(axis=0) + coords.max(axis=0)) / 2.0
    else:
        center_coords = np.array(center, dtype=float)
    if size is None:
        span = coords.max(axis=0) - coords.min(axis=0)
        region_size = span + np.array([12.0, 12.0, 12.0])
    else:
        region_size = np.array(size, dtype=float)
    if np.any(region_size <= 0):
        raise ValueError("Region dimensions must be positive")

    region_min = center_coords - region_size / 2.0
    region_max = center_coords + region_size / 2.0
    shape = np.ceil((region_max - region_min) / grid_spacing).astype(int) + 1
    shape = np.maximum(shape, 2)
    x = region_min[0] + np.arange(shape[0]) * grid_spacing
    y = region_min[1] + np.arange(shape[1]) * grid_spacing
    z = region_min[2] + np.arange(shape[2]) * grid_spacing
    gx, gy, gz = np.meshgrid(x, y, z, indexing="ij")
    points = np.column_stack((gx.ravel(), gy.ravel(), gz.ravel()))

    if progress:
        progress(10, "Building grid")
    radii = np.array([VDW_RADII.get(symbol, 1.70) + probe_radius for symbol in residual])
    tree = cKDTree(coords)

    blocked = np.zeros(len(points), dtype=bool)
    chunk = 250_000
    for start in range(0, len(points), chunk):
        stop = min(start + chunk, len(points))
        block = points[start:stop]
        distances, indices = tree.query(block, k=1)
        blocked[start:stop] = distances <= radii[indices]
    blocked = blocked.reshape(shape)

    if progress:
        progress(55, "Separating cavities from exterior")
    exterior = np.zeros(shape, dtype=bool)
    exterior[(0, slice(None), slice(None))] = ~blocked[(0, slice(None), slice(None))]
    exterior[( -1, slice(None), slice(None))] = ~blocked[( -1, slice(None), slice(None))]
    exterior[(slice(None), 0, slice(None))] |= ~blocked[(slice(None), 0, slice(None))]
    exterior[(slice(None), -1, slice(None))] |= ~blocked[(slice(None), -1, slice(None))]
    exterior[(slice(None), slice(None), 0)] |= ~blocked[(slice(None), slice(None), 0)]
    exterior[(slice(None), slice(None), -1)] |= ~blocked[(slice(None), slice(None), -1)]
    exterior = _flood_empty(exterior, blocked)

    cavity_mask = (~blocked) & (~exterior)
    labels, count = ndimage.label(cavity_mask)
    if progress:
        progress(80, "Measuring cavities")

    voxel_volume = grid_spacing ** 3
    cavities: list[Cavity] = []
    for label in range(1, count + 1):
        component = labels == label
        n_voxels = int(component.sum())
        volume = n_voxels * voxel_volume
        if volume < 5.0:
            continue
        indices = np.argwhere(component)
        centers = region_min + indices * grid_spacing
        center_point = tuple(float(v) for v in centers.mean(axis=0))

        surface_area = _marching_surface_area(component, grid_spacing)
        nearby_residue_indices = set()
        residue_tree = cKDTree(coords)
        for point in centers:
            nearby_residue_indices.update(residue_tree.query_ball_point(point, 5.0))
        residues = sorted({residue_names[i] for i in nearby_residue_indices})
        cavities.append(Cavity(
            id=len(cavities) + 1,
            center=center_point,
            volume_a3=round(volume, 3),
            surface_area_a2=round(surface_area, 3),
            residue_count=len(residues),
            residues=tuple(residues),
        ))

    if progress:
        progress(100, "Cavity analysis complete")
    caveat = (
        "This is a grid-based geometric estimate of enclosed probe-accessible space. "
        "It is not an exact SES calculation, does not include solvent or dynamics, "
        "and does not identify druggability or binding affinity."
    )
    return CavityResult(
        source=str(source),
        probe_radius_a=float(probe_radius),
        grid_spacing_a=float(grid_spacing),
        region_center=tuple(float(v) for v in center_coords),
        region_size=tuple(float(v) for v in region_size),
        cavities=sorted(cavities, key=lambda c: c.volume_a3, reverse=True),
        caveat=caveat,
    )


def _flood_empty(seeds: np.ndarray, blocked: np.ndarray) -> np.ndarray:
    """Flood-fill unblocked grid points reachable from exterior seeds."""
    from scipy import ndimage
    reachable = ndimage.binary_propagation(
        seeds,
        structure=np.ones((3, 3, 3)),
        mask=~blocked,
    )
    return reachable


def _marching_surface_area(component: np.ndarray, spacing: float) -> float:
    """Estimate surface area from exposed faces of the grid voxels."""
    area = 0.0
    face = spacing * spacing
    for axis in range(3):
        shifted = np.pad(component, 1, mode="constant", constant_values=False)
        if axis == 0:
            lower = shifted[:-2, :, :]
            upper = shifted[2:, :, :]
            self_mask = shifted[1:-1, :, :]
        elif axis == 1:
            lower = shifted[:, :-2, :]
            upper = shifted[:, 2:, :]
            self_mask = shifted[:, 1:-1, :]
        else:
            lower = shifted[:, :, :-2]
            upper = shifted[:, :, 2:]
            self_mask = shifted[:, :, 1:-1]
        area += face * np.count_nonzero(self_mask & ~lower)
        area += face * np.count_nonzero(self_mask & ~upper)
    return float(area)


def write_cavity_csv(result: CavityResult, path: Path) -> Path:
    path = Path(path)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["Cavity", "Center X", "Center Y", "Center Z",
                         "Volume (A3)", "Surface area (A2)", "Residue count", "Residues"])
        for cavity in result.cavities:
            writer.writerow([
                cavity.id,
                f"{cavity.center[0]:.3f}",
                f"{cavity.center[1]:.3f}",
                f"{cavity.center[2]:.3f}",
                f"{cavity.volume_a3:.3f}",
                f"{cavity.surface_area_a2:.3f}",
                cavity.residue_count,
                "; ".join(cavity.residues),
            ])
    return path


def write_cavity_json(result: CavityResult, path: Path) -> Path:
    path = Path(path)
    path.write_text(json.dumps(asdict(result), indent=2), encoding="utf-8")
    return path
