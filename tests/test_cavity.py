from pathlib import Path

import pytest


gemmi = pytest.importorskip("gemmi", reason="Requires Gemmi")


def _write_shell_pdb(path: Path) -> None:
    lines = []
    serial = 1
    for x in (-4.0, 0.0, 4.0):
        for y in (-4.0, 0.0, 4.0):
            for z in (-4.0, 0.0, 4.0):
                if (0.0, 0.0, 0.0) == (x, y, z):
                    continue
                lines.append(
                    f"ATOM  {serial:5d}  CA  ALA A{1:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C\n"
                )
                serial += 1
    path.write_text("".join(lines) + "END\n", encoding="utf-8")


def test_cavity_detects_enclosed_grid_space(tmp_path):
    from mds.chem.cavity import analyze_cavity

    pdb = tmp_path / "shell.pdb"
    _write_shell_pdb(pdb)
    result = analyze_cavity(
        pdb,
        probe_radius=1.0,
        grid_spacing=0.8,
        center=(0.0, 0.0, 0.0),
        size=(10.0, 10.0, 10.0),
    )
    assert result.cavities
    cavity = result.cavities[0]
    assert cavity.volume_a3 > 5.0
    assert cavity.surface_area_a2 > 0.0
    assert cavity.residue_count >= 1
    assert "exact SES" in result.caveat


def test_cavity_exports_csv_and_json(tmp_path):
    from mds.chem.cavity import (
        Cavity,
        CavityResult,
        write_cavity_csv,
        write_cavity_json,
    )

    result = CavityResult(
        source="shell.pdb",
        probe_radius_a=1.4,
        grid_spacing_a=0.8,
        region_center=(0.0, 0.0, 0.0),
        region_size=(10.0, 10.0, 10.0),
        cavities=[Cavity(1, (0.0, 0.0, 0.0), 64.0, 96.0, 2, ("ALA1:A", "GLY2:A"))],
        caveat="Test caveat",
    )
    csv_path = write_cavity_csv(result, tmp_path / "cavities.csv")
    json_path = write_cavity_json(result, tmp_path / "cavities.json")
    assert "Volume (A3)" in csv_path.read_text(encoding="utf-8")
    assert '"cavities"' in json_path.read_text(encoding="utf-8")


def test_cavity_rejects_invalid_geometry(tmp_path):
    from mds.chem.cavity import analyze_cavity

    pdb = tmp_path / "shell.pdb"
    _write_shell_pdb(pdb)
    with pytest.raises(ValueError, match="Probe radius"):
        analyze_cavity(pdb, probe_radius=0)
