"""Compare saved docking runs from the active WaweDock project."""

from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtWidgets import (QAbstractItemView, QComboBox, QDialog, QFileDialog, QFormLayout,
                               QHBoxLayout, QHeaderView, QLabel, QMessageBox, QPushButton,
                               QTableWidget, QTableWidgetItem, QVBoxLayout)

from mds.chem.run_comparison import RunComparison, format_metric, write_comparison_csv
from mds.gui.controller import Controller

CAVEAT = (
    "Score deltas are available only when engine, version, scoring function, prepared-receptor "
    "hash, docking box and ligand chemistry match. Pose RMSD is in-place and is not realigned. "
    "Scores are predictions, not measured affinities."
)

COLUMNS = [
    "Ligand", "Baseline poses", "Comparison poses", "Baseline best score",
    "Comparison best score", "Score delta", "Top-pose RMSD (A)",
]


class RunComparisonDialog(QDialog):
    def __init__(self, controller: Controller, parent=None) -> None:
        super().__init__(parent)
        self.c = controller
        self._awaiting = False
        self._result: RunComparison | None = None
        self.setWindowTitle("Compare Docking Runs")
        self.resize(900, 520)

        self.baseline = QComboBox()
        self.comparison = QComboBox()
        self.compare_btn = QPushButton("Compare")
        self.compare_btn.clicked.connect(self._compare)
        self.export_btn = QPushButton("Export CSV")
        self.export_btn.setEnabled(False)
        self.export_btn.clicked.connect(self._export)

        form = QFormLayout()
        form.addRow("Baseline run", self.baseline)
        form.addRow("Comparison run", self.comparison)
        controls = QHBoxLayout()
        controls.addLayout(form, 1)
        controls.addWidget(self.compare_btn)
        controls.addWidget(self.export_btn)

        self.status = QLabel("Choose two saved runs from this project.")
        self.status.setWordWrap(True)
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)

        caveat = QLabel(f"<small>{CAVEAT}</small>")
        caveat.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.addLayout(controls)
        layout.addWidget(self.status)
        layout.addWidget(self.table, 1)
        layout.addWidget(caveat)

        self._populate_runs()
        controller.run_comparison_busy.connect(self._busy)
        controller.run_comparison_ready.connect(self._ready)
        if controller.run_comparison_running:
            self._busy(True)

    def _populate_runs(self) -> None:
        self.baseline.clear()
        self.comparison.clear()
        project = self.c.project
        candidates = []
        skipped = 0
        if project is not None:
            for relative in project.state.get("runs", []):
                run_dir = project.abs(relative)
                metadata_path = run_dir / "run.json"
                if not (metadata_path.is_file() and (run_dir / "results.csv").is_file()):
                    skipped += 1
                    continue
                try:
                    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
                except (OSError, json.JSONDecodeError):
                    skipped += 1
                    continue
                label = " · ".join(filter(None, (
                    run_dir.name,
                    str(metadata.get("engine", "")),
                    str(metadata.get("started", "")),
                )))
                candidates.append((label, str(run_dir)))

        for label, path in candidates:
            self.baseline.addItem(label, path)
            self.comparison.addItem(label, path)

        if len(candidates) >= 2:
            self.baseline.setCurrentIndex(len(candidates) - 2)
            self.comparison.setCurrentIndex(len(candidates) - 1)
        ready = len(candidates) >= 2
        self.baseline.setEnabled(ready)
        self.comparison.setEnabled(ready)
        self.compare_btn.setEnabled(ready)
        if not ready:
            message = "This project needs at least two completed docking runs to compare."
            if skipped:
                message += f" Skipped {skipped} missing or invalid run record(s)."
            self.status.setText(message)
        elif skipped:
            self.status.setText(f"Skipped {skipped} missing or invalid run record(s).")

    def _compare(self) -> None:
        baseline = self.baseline.currentData()
        comparison = self.comparison.currentData()
        if not baseline or not comparison:
            return
        if baseline == comparison:
            self.status.setText("Choose two different docking runs.")
            return
        self._awaiting = True
        self._result = None
        self.table.setRowCount(0)
        self.export_btn.setEnabled(False)
        self.status.setText("Comparing saved docking runs…")
        self.c.compare_docking_runs(Path(baseline), Path(comparison))

    def _busy(self, running: bool) -> None:
        self.compare_btn.setEnabled(not running and self.baseline.count() >= 2)
        if not running and self._awaiting:
            self._awaiting = False
            if self._result is None:
                self.status.setText("Comparison stopped without results; check the Log and try again.")

    def _ready(self, result: RunComparison) -> None:
        self._result = result
        self._awaiting = False
        self.table.setRowCount(len(result.ligands))
        for row, item in enumerate(result.ligands):
            values = [
                item.ligand,
                str(item.baseline_pose_count),
                str(item.comparison_pose_count),
                format_metric(item.baseline_best_score),
                format_metric(item.comparison_best_score),
                format_metric(item.score_delta),
                format_metric(item.top_pose_rmsd_a),
            ]
            for column, value in enumerate(values):
                cell = QTableWidgetItem(value)
                if item.note:
                    cell.setToolTip(item.note)
                self.table.setItem(row, column, cell)

        if result.scores_comparable:
            comparability = "Score deltas are comparable under matching run conditions."
        else:
            comparability = "Score deltas omitted: " + " ".join(result.comparability_reasons)
        self.status.setText(
            f"{len(result.ligands)} ligand(s): {result.baseline_run} → "
            f"{result.comparison_run}. {comparability}"
        )
        self.export_btn.setEnabled(True)

    def _export(self) -> None:
        if self._result is None:
            return
        target, _ = QFileDialog.getSaveFileName(
            self, "Export run comparison", "run-comparison.csv", "CSV files (*.csv)"
        )
        if not target:
            return
        destination = Path(target)
        try:
            destination.parent.mkdir(parents=True, exist_ok=True)
            write_comparison_csv(self._result, destination)
        except OSError as exc:
            QMessageBox.critical(self, "Export failed", f"Could not write comparison CSV:\n{exc}")
            return
        self.status.setText(f"Exported run comparison to {destination.name}.")
