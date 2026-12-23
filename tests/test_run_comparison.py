import csv
import json

import pytest


Chem = pytest.importorskip("rdkit.Chem", reason="Requires optional RDKit backend",
                           exc_type=ImportError)


def _write_run(path, *, engine_version="Vina 1", receptor_hash="same", score=-7.0,
               displacement=0.0, smiles="CCO"):
    from rdkit.Chem import AllChem
    from rdkit import Chem as RDKChem

    ligand_dir = path / "ethanol"
    ligand_dir.mkdir(parents=True)
    molecule = RDKChem.AddHs(RDKChem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    conformer = molecule.GetConformer()
    for index in range(molecule.GetNumAtoms()):
        point = conformer.GetAtomPosition(index)
        conformer.SetAtomPosition(index, (point.x + displacement, point.y, point.z))
    molecule.SetProp("Name", "ethanol")
    molecule.SetProp("Rank", "1")
    molecule.SetProp("Score_kcal_per_mol", str(score))
    writer = RDKChem.SDWriter(str(ligand_dir / "poses.sdf"))
    writer.write(molecule)
    writer.close()

    metadata = {
        "started": path.name,
        "engine": "AutoDock Vina",
        "engine_version": engine_version,
        "receptor_sha256": receptor_hash,
        "box": {"center_x": 1.0, "center_y": 2.0, "center_z": 3.0,
                "size_x": 20.0, "size_y": 20.0, "size_z": 20.0},
        "parameters": {"scoring": "vina"},
        "ligands": [{"name": "ethanol", "smiles": smiles}],
    }
    (path / "run.json").write_text(json.dumps(metadata), encoding="utf-8")
    with (path / "results.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=[
            "Ligand", "Pose", "Score (kcal/mol)", "Status", "SMILES",
        ])
        writer.writeheader()
        writer.writerow({
            "Ligand": "ethanol", "Pose": 1, "Score (kcal/mol)": score,
            "Status": "ok", "SMILES": smiles,
        })


def test_comparable_runs_report_best_score_delta_and_pose_rmsd(tmp_path):
    from mds.chem.run_comparison import compare_runs

    baseline, comparison = tmp_path / "run-a", tmp_path / "run-b"
    baseline.mkdir()
    comparison.mkdir()
    _write_run(baseline, score=-7.0)
    _write_run(comparison, score=-8.0, displacement=1.0)

    result = compare_runs(baseline, comparison)
    assert result.scores_comparable
    assert result.pose_coordinates_comparable
    ligand = result.ligands[0]
    assert ligand.score_delta == pytest.approx(-1.0)
    assert ligand.top_pose_rmsd_a == pytest.approx(1.0, abs=0.01)


def test_engine_version_mismatch_hides_score_delta_but_keeps_pose_rmsd(tmp_path):
    from mds.chem.run_comparison import compare_runs

    baseline, comparison = tmp_path / "run-a", tmp_path / "run-b"
    baseline.mkdir()
    comparison.mkdir()
    _write_run(baseline, engine_version="Vina 1", score=-7.0)
    _write_run(comparison, engine_version="Vina 2", score=-8.0, displacement=0.5)

    result = compare_runs(baseline, comparison)
    assert not result.scores_comparable
    assert result.pose_coordinates_comparable
    assert result.ligands[0].score_delta is None
    assert result.ligands[0].top_pose_rmsd_a == pytest.approx(0.5, abs=0.01)


def test_different_receptors_hide_score_delta_and_pose_rmsd(tmp_path):
    from mds.chem.run_comparison import compare_runs

    baseline, comparison = tmp_path / "run-a", tmp_path / "run-b"
    baseline.mkdir()
    comparison.mkdir()
    _write_run(baseline, receptor_hash="rec-a")
    _write_run(comparison, receptor_hash="rec-b", displacement=2.0)

    result = compare_runs(baseline, comparison)
    assert not result.scores_comparable
    assert not result.pose_coordinates_comparable
    assert result.ligands[0].score_delta is None
    assert result.ligands[0].top_pose_rmsd_a is None


def test_same_run_is_rejected(tmp_path):
    from mds.chem.run_comparison import compare_runs

    run = tmp_path / "run-a"
    run.mkdir()
    with pytest.raises(ValueError, match="different docking runs"):
        compare_runs(run, run)


def test_new_run_metadata_records_prepared_receptor_hash(tmp_path, monkeypatch):
    import hashlib
    import sys
    from types import SimpleNamespace

    from mds.chem.box import DockingBox
    from mds.chem.workflow import DockingParameters, _write_run_files

    monkeypatch.setitem(sys.modules, "meeko", SimpleNamespace(__version__="test"))
    run = tmp_path / "run"
    receptor = run / "receptor" / "receptor.pdbqt"
    receptor.parent.mkdir(parents=True)
    receptor.write_text("prepared receptor\n", encoding="utf-8")

    class Engine:
        name = "Test engine"

        def version(self):
            return "1"

    _write_run_files(
        run, Engine(), "test", DockingBox((0, 0, 0), (20, 20, 20)),
        DockingParameters(), [], [], {}, "started",
    )
    metadata = json.loads((run / "run.json").read_text(encoding="utf-8"))
    assert metadata["receptor_sha256"] == hashlib.sha256(
        receptor.read_bytes()
    ).hexdigest()


def test_run_comparison_dialog_lists_project_runs(qapp, tmp_path):
    from mds.gui.controller import Controller
    from mds.gui.panels.run_comparison_dialog import RunComparisonDialog
    from mds.jobs import JobRunner
    from mds.project import Project

    controller = Controller(JobRunner())
    project = Project.create(tmp_path / "project")
    runs = []
    for name in ("run-a", "run-b"):
        run = project.root / "runs" / name
        run.mkdir()
        (run / "run.json").write_text(json.dumps({
            "started": name,
            "engine": "AutoDock Vina",
        }), encoding="utf-8")
        (run / "results.csv").write_text("Ligand,Pose\n", encoding="utf-8")
        runs.append(project.rel(run))
    project.state["runs"] = [*runs, "runs/incomplete"]
    controller.set_project(project)

    dialog = RunComparisonDialog(controller)
    assert dialog.baseline.count() == 2
    assert dialog.comparison.count() == 2
    assert dialog.baseline.currentData() == str(project.abs(runs[0]))
    assert dialog.comparison.currentData() == str(project.abs(runs[1]))
    assert "Skipped 1" in dialog.status.text()
    dialog.close()


def test_controller_compares_saved_project_runs_in_background(qapp, tmp_path):
    from conftest import wait_until
    from mds.gui.controller import Controller
    from mds.jobs import JobRunner
    from mds.project import Project

    project = Project.create(tmp_path / "project")
    baseline = project.root / "runs" / "baseline"
    comparison = project.root / "runs" / "comparison"
    baseline.mkdir()
    comparison.mkdir()
    _write_run(baseline, score=-7.0)
    _write_run(comparison, score=-8.0, displacement=0.25)
    project.state["runs"] = [project.rel(baseline), project.rel(comparison)]
    controller = Controller(JobRunner())
    controller.set_project(project)
    results = []
    controller.run_comparison_ready.connect(results.append)

    controller.compare_docking_runs(baseline, comparison)
    assert wait_until(lambda: bool(results), timeout=10)
    assert results[0].ligands[0].score_delta == pytest.approx(-1.0)
    assert not controller.run_comparison_running


def test_run_comparison_dialog_renders_result_rows(qapp, tmp_path):
    """The results table must render; it formats scores with the same helper as the CSV."""
    from mds.chem.run_comparison import LigandRunComparison, RunComparison
    from mds.gui.controller import Controller
    from mds.gui.panels.run_comparison_dialog import RunComparisonDialog
    from mds.jobs import JobRunner
    from mds.project import Project

    controller = Controller(JobRunner())
    controller.set_project(Project.create(tmp_path / "project"))
    dialog = RunComparisonDialog(controller)

    result = RunComparison(
        baseline_run="run-a",
        comparison_run="run-b",
        scores_comparable=True,
        pose_coordinates_comparable=True,
        comparability_reasons=(),
        ligands=(
            LigandRunComparison(
                ligand="LIG1", smiles_match=True,
                baseline_status="ok", comparison_status="ok",
                baseline_pose_count=9, comparison_pose_count=9,
                baseline_best_score=-7.5, comparison_best_score=-8.25,
                score_delta=-0.75, top_pose_rmsd_a=1.5,
            ),
            # A failed ligand carries None throughout and must render as blanks, not crash.
            LigandRunComparison(
                ligand="LIG2", smiles_match=False,
                baseline_status="failed", comparison_status="ok",
                baseline_pose_count=0, comparison_pose_count=9,
                baseline_best_score=None, comparison_best_score=None,
                score_delta=None, top_pose_rmsd_a=None, note="SMILES differ",
            ),
        ),
        caveat="heuristic",
    )

    dialog._ready(result)

    assert dialog.table.rowCount() == 2
    assert dialog.table.item(0, 0).text() == "LIG1"
    assert dialog.table.item(0, 3).text() == "-7.500"
    assert dialog.table.item(0, 6).text() == "1.500"
    # None must become an empty cell, matching the CSV writer's behaviour.
    assert dialog.table.item(1, 3).text() == ""
    assert dialog.table.item(1, 6).text() == ""
    assert dialog.table.item(1, 0).toolTip() == "SMILES differ"
    assert dialog.export_btn.isEnabled()
    dialog.close()
