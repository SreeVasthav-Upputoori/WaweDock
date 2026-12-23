"""Pairwise comparison of docking runs from the same WaweDock project."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass(frozen=True)
class LigandRunComparison:
    ligand: str
    smiles_match: bool
    baseline_status: str
    comparison_status: str
    baseline_pose_count: int
    comparison_pose_count: int
    baseline_best_score: float | None
    comparison_best_score: float | None
    score_delta: float | None
    top_pose_rmsd_a: float | None
    note: str = ""


@dataclass(frozen=True)
class RunComparison:
    baseline_run: str
    comparison_run: str
    scores_comparable: bool
    pose_coordinates_comparable: bool
    comparability_reasons: tuple[str, ...]
    ligands: tuple[LigandRunComparison, ...]
    caveat: str


def _read_run(run_dir: Path) -> tuple[dict, list[dict], dict[str, list]]:
    run_dir = Path(run_dir)
    metadata_path = run_dir / "run.json"
    results_path = run_dir / "results.csv"
    if not metadata_path.is_file() or not results_path.is_file():
        raise ValueError(f"{run_dir} is not a complete WaweDock docking run")
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"Could not read run metadata in {run_dir}: {exc}") from exc
    if not isinstance(metadata, dict):
        raise ValueError(f"Run metadata in {run_dir} must be a JSON object")

    with results_path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    ligand_metadata = metadata.get("ligands", [])
    if not isinstance(ligand_metadata, list):
        raise ValueError(f"Run metadata in {run_dir} has an invalid ligand list")
    smiles = {
        str(item.get("name", "")): str(item.get("smiles", ""))
        for item in ligand_metadata if isinstance(item, dict)
    }
    by_ligand: dict[str, list[dict]] = {}
    for row in rows:
        by_ligand.setdefault(row.get("Ligand", ""), []).append(row)

    pose_molecules: dict[str, list] = {}
    try:
        from rdkit import Chem
    except ImportError:
        Chem = None

    for ligand, ligand_rows in by_ligand.items():
        if Chem is None:
            break
        folder = run_dir / _safe_name(ligand)
        sdf_path = folder / "poses.sdf"
        if sdf_path.is_file():
            pose_molecules[ligand] = [
                mol for mol in Chem.SDMolSupplier(str(sdf_path), removeHs=False)
                if mol is not None
            ]

    return metadata, rows, {
        "smiles": smiles,
        "rows": by_ligand,
        "molecules": pose_molecules,
    }


def _safe_name(name: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in name) or "ligand"


def _comparability(metadata_a: dict, metadata_b: dict) -> tuple[bool, bool, tuple[str, ...]]:
    reasons = []
    coordinate_reasons = []
    if not metadata_a.get("receptor_sha256") or not metadata_b.get("receptor_sha256"):
        coordinate_reasons.append("Prepared-receptor hashes are missing from one or both runs.")
    elif metadata_a.get("receptor_sha256") != metadata_b.get("receptor_sha256"):
        coordinate_reasons.append("Prepared receptor files differ.")
    if metadata_a.get("box") != metadata_b.get("box"):
        coordinate_reasons.append("Docking boxes differ.")

    if metadata_a.get("engine") != metadata_b.get("engine"):
        reasons.append("Docking engines differ.")
    if metadata_a.get("engine_version") != metadata_b.get("engine_version"):
        reasons.append("Docking engine versions differ.")
    params_a = metadata_a.get("parameters") or {}
    params_b = metadata_b.get("parameters") or {}
    if params_a.get("scoring") != params_b.get("scoring"):
        reasons.append("Scoring functions differ.")
    reasons.extend(coordinate_reasons)
    return not reasons, not coordinate_reasons, tuple(reasons)


def compare_runs(baseline_dir: Path, comparison_dir: Path, *, check_cancelled=None,
                 progress=None) -> RunComparison:
    """Compare per-ligand best poses and scores without combining incompatible scores."""
    baseline_dir, comparison_dir = Path(baseline_dir), Path(comparison_dir)
    if baseline_dir.resolve() == comparison_dir.resolve():
        raise ValueError("Choose two different docking runs")
    metadata_a, _rows_a, data_a = _read_run(baseline_dir)
    metadata_b, _rows_b, data_b = _read_run(comparison_dir)
    scores_comparable, pose_coordinates_comparable, reasons = _comparability(
        metadata_a, metadata_b
    )

    names = sorted(set(data_a["rows"]) | set(data_b["rows"]))
    results: list[LigandRunComparison] = []
    total = max(1, len(names))
    for index, name in enumerate(names):
        if check_cancelled:
            check_cancelled()
        if progress:
            progress(100 * index / total, f"Comparing {name or 'ligand'}")

        rows_a = data_a["rows"].get(name, [])
        rows_b = data_b["rows"].get(name, [])
        status_a = _status(rows_a)
        status_b = _status(rows_b)
        valid_a = [row for row in rows_a if row.get("Pose")]
        valid_b = [row for row in rows_b if row.get("Pose")]
        best_a = min(valid_a, key=lambda row: float(row["Score (kcal/mol)"])) if valid_a else None
        best_b = min(valid_b, key=lambda row: float(row["Score (kcal/mol)"])) if valid_b else None
        score_a = float(best_a["Score (kcal/mol)"]) if best_a else None
        score_b = float(best_b["Score (kcal/mol)"]) if best_b else None

        smiles_a = data_a["smiles"].get(name, "")
        smiles_b = data_b["smiles"].get(name, "")
        same_smiles = bool(smiles_a and smiles_b and smiles_a == smiles_b)
        score_delta = (round(score_b - score_a, 3)
                       if scores_comparable and same_smiles and score_a is not None
                       and score_b is not None else None)

        pose_rmsd = None
        note_parts = []
        if not same_smiles and (rows_a or rows_b):
            note_parts.append("Ligand chemistry differs or is unavailable.")
        if same_smiles and pose_coordinates_comparable and best_a and best_b:
            pose_a = _molecule_for_rank(data_a["molecules"].get(name, []), int(best_a["Pose"]))
            pose_b = _molecule_for_rank(data_b["molecules"].get(name, []), int(best_b["Pose"]))
            if pose_a is not None and pose_b is not None:
                from mds.chem.poses import symmetric_rmsd
                try:
                    pose_rmsd = round(symmetric_rmsd(pose_b, pose_a), 3)
                except ValueError as exc:
                    note_parts.append(f"Top-pose RMSD unavailable: {exc}")

        if same_smiles and not scores_comparable:
            note_parts.append("Score delta omitted: run conditions are not directly comparable.")
        results.append(LigandRunComparison(
            ligand=name,
            smiles_match=same_smiles,
            baseline_status=status_a,
            comparison_status=status_b,
            baseline_pose_count=len(valid_a),
            comparison_pose_count=len(valid_b),
            baseline_best_score=score_a,
            comparison_best_score=score_b,
            score_delta=score_delta,
            top_pose_rmsd_a=pose_rmsd,
            note=" ".join(note_parts),
        ))

    if progress:
        progress(100, "Run comparison complete")
    caveat = (
        "Score differences are shown only when engine, engine version, scoring function, "
        "prepared receptor hash and docking box match exactly, and the ligand SMILES match. "
        "Top-pose RMSD is in-place and is only computed under those same receptor/box conditions; "
        "it is not re-aligned. Docking scores are predictions, not measured affinities."
    )
    return RunComparison(
        baseline_run=baseline_dir.name,
        comparison_run=comparison_dir.name,
        scores_comparable=scores_comparable,
        pose_coordinates_comparable=pose_coordinates_comparable,
        comparability_reasons=reasons,
        ligands=tuple(results),
        caveat=caveat,
    )


def _status(rows: list[dict]) -> str:
    if not rows:
        return "missing"
    statuses = sorted({row.get("Status", "unknown") for row in rows})
    return ", ".join(statuses)


def _molecule_for_rank(molecules: list, rank: int):
    for molecule in molecules:
        if molecule.HasProp("Rank") and molecule.GetProp("Rank").isdigit():
            if int(molecule.GetProp("Rank")) == rank:
                return molecule
    return molecules[rank - 1] if 0 < rank <= len(molecules) else None


CSV_COLUMNS = [
    "Ligand", "SMILES match", "Baseline status", "Comparison status",
    "Baseline poses", "Comparison poses", "Baseline best score (kcal/mol)",
    "Comparison best score (kcal/mol)", "Score delta (comparison - baseline)",
    "Top-pose RMSD (A)", "Note",
]


def write_comparison_csv(result: RunComparison, path: Path) -> Path:
    path = Path(path)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        for item in result.ligands:
            writer.writerow({
                "Ligand": item.ligand,
                "SMILES match": item.smiles_match,
                "Baseline status": item.baseline_status,
                "Comparison status": item.comparison_status,
                "Baseline poses": item.baseline_pose_count,
                "Comparison poses": item.comparison_pose_count,
                "Baseline best score (kcal/mol)": format_metric(item.baseline_best_score),
                "Comparison best score (kcal/mol)": format_metric(item.comparison_best_score),
                "Score delta (comparison - baseline)": format_metric(item.score_delta),
                "Top-pose RMSD (A)": format_metric(item.top_pose_rmsd_a),
                "Note": item.note,
            })
    return path


def write_comparison_json(result: RunComparison, path: Path) -> Path:
    path = Path(path)
    path.write_text(json.dumps(asdict(result), indent=2), encoding="utf-8")
    return path


def format_metric(value: float | None) -> str:
    return "" if value is None else f"{value:.3f}"
