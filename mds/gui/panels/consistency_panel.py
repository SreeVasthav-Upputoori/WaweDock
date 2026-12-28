"""Pose consistency tab: compare every docked pose with one reference binding mode."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (QAbstractItemView, QComboBox, QFileDialog, QFrame, QHBoxLayout,
                               QHeaderView, QLabel, QMenu, QPushButton, QSplitter, QTableWidget,
                               QTableWidgetItem, QTextEdit, QToolButton, QVBoxLayout, QWidget)

from mds.chem.interactions import BACKEND_NAMES, resolve_backend
from mds.chem.pose_consistency import (CAVEAT, CONSERVED, DIFFERENT, FLIPPED, METHOD_WEIGHTS,
                                       OUTLIER, PARTIAL, VERDICT_THRESHOLDS, ConsistencyOptions,
                                       rows)
from mds.chem.pose_import import CAVEAT as IMPORT_CAVEAT
from mds.chem.pose_import import (SUPPORTED_SUFFIXES, ImportedPoses, PoseImportError,
                                  example_files, read_poses, read_reference, scores_comparable)
from mds.gui.panels.axis_radar import AxisRadar
from mds.gui.panels.common import CaveatBar

COLUMNS = [
    ("Pose", "The docked pose being compared. Select a row to view it."),
    ("Verdict", "Conserved / Partially conserved / Different / Flipped / Outlier, from the "
                "consensus score and the flip test."),
    ("Consensus", "Weighted mean of the axes that could be computed: "
                  + ", ".join(f"{name} {weight:.0%}" for name, weight in METHOD_WEIGHTS.items())
                  + f". Conserved at ≥ {VERDICT_THRESHOLDS['conserved']:.2f}, partial at "
                    f"≥ {VERDICT_THRESHOLDS['partial']:.2f}. These weights and cut-offs are "
                    "conventions for ordering the list, not a fitted model."),
    ("RMSD (Å)", "Heavy-atom RMSD to the reference, symmetry-aware and measured where the "
                      "poses sit; nothing is re-superposed. Blank when the ligand differs "
                      "from the reference."),
    ("MCS RMSD (Å)", "RMSD over the largest substructure the pose and the reference share, "
                          "so a different ligand can still be compared on the common scaffold."),
    ("MCS", "How much of the reference the shared substructure covers."),
    ("Interaction Tc", "Tanimoto over the (residue, interaction type) pairs the interaction "
                       "backend classifies, van der Waals contacts excluded."),
    ("Features", "Reference pharmacophore features the pose reproduces within tolerance, "
                 "matched only within their own kind."),
    ("Centroid Δ (Å)", "Distance between the two poses' heavy-atom centroids."),
    ("Axis °", "Angle between the two long axes, folded into 0 to 90°. Blank when a "
                    "ligand is too isotropic for its long axis to mean anything."),
    ("Volume (%)", "Overlap of the two poses' van der Waals volumes where they actually sit."),
    ("USR", "Shape similarity of the conformers. Position-independent by construction, so it is "
            "reported but deliberately kept out of the consensus."),
]

_VERDICT_COLORS = {
    CONSERVED: "#1e7a3c", PARTIAL: "#8a6d00", FLIPPED: "#8a3fb0",
    DIFFERENT: "#8a4b00", OUTLIER: "#7a2222",
}


def _separator() -> QFrame:
    line = QFrame()
    line.setFrameShape(QFrame.Shape.VLine)
    line.setFrameShadow(QFrame.Shadow.Sunken)
    return line


class _NumItem(QTableWidgetItem):
    """Sorts numerically while displaying formatted text; blanks sort last."""

    def __init__(self, value: float | None, text: str) -> None:
        super().__init__(text)
        self._v = float("-inf") if value is None else float(value)

    def __lt__(self, other: QTableWidgetItem) -> bool:  # noqa: D105
        return self._v < getattr(other, "_v", float("-inf"))


class ConsistencyPanel(QWidget):
    """Ranks docked poses by how much of a reference binding mode they reproduce.

    The reference is chosen explicitly — the co-crystal ligand, or whichever docked pose the
    user decides to trust — because the comparison is only as meaningful as that choice, and
    guessing it would hide the most important assumption in the analysis.
    """

    pose_requested = Signal(object, int)         # LigandOutcome, pose index
    #: an imported pose to show in the viewer: display name and MDL mol block
    imported_pose_requested = Signal(str, str)

    def __init__(self, controller, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.c = controller
        self._current: tuple[object, int] | None = None
        self._pose_reference: tuple[object, int] | None = None
        self._rows: list = []                    # (outcome, index) or ImportedPose
        self._results: list = []
        self._awaiting = False
        self._imported: ImportedPoses | None = None
        self._file_reference = None              # (molecule, label) loaded from a file

        # Where the poses come from. PoseLab is worth having to someone who
        # docked elsewhere, so the run that happens to be open is one source
        # among two, not the only one.
        self.source = QComboBox()
        self.source.addItem("Poses from this run", "run")
        self.source.addItem("Poses from files", "files")
        self.source.setToolTip("Measure the poses this project just produced, or poses from "
                               "files written by another docking program.")
        self.source.currentIndexChanged.connect(lambda _i: self._source_changed())
        self.load_poses_btn = QPushButton("Load poses\u2026")
        self.load_poses_btn.setToolTip("Read docked poses from SDF, MOL or MOL2 files. "
                                       "Several files can be chosen at once.")
        self.load_poses_btn.clicked.connect(self._ask_for_poses)
        self.load_reference_btn = QPushButton("Load reference\u2026")
        self.load_reference_btn.setToolTip("Read the reference binding mode from a file: "
                                           "a co-crystal ligand, or a pose you trust.")
        self.load_reference_btn.clicked.connect(self._ask_for_reference)
        self.example_btn = QPushButton("Load example")
        self.example_btn.setToolTip("Four compounds docked against trypsin, measured against "
                                    "benzamidine's crystal pose. Real data from a real run, so "
                                    "the screen can be tried without having any of your own.")
        self.example_btn.clicked.connect(self.load_example)

        self.reference = QComboBox()
        self.reference.setToolTip("The trusted pose every other pose is measured against.")
        self.reference.currentIndexChanged.connect(lambda _i: self._reference_changed())
        self.use_pose_btn = QPushButton("Use selected pose")
        self.use_pose_btn.setToolTip("Make the pose selected in the results table the reference.")
        self.use_pose_btn.clicked.connect(self._use_selected_pose)
        self.use_pose_btn.setEnabled(False)

        # The three axis switches are set once for a run and then left alone, so they sit behind
        # a button rather than taking a standing row above the results they produce.
        self.axes_btn = QToolButton()
        self.axes_btn.setText("Axes")
        self.axes_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        axes_menu = QMenu(self.axes_btn)
        backend = BACKEND_NAMES[resolve_backend()]
        self.interactions = QAction(f"Interaction fingerprint ({backend})", axes_menu,
                                    checkable=True, checked=True)
        self.interactions.setToolTip("Classify each pose's contacts and compare the sets. The "
                                     "slowest axis. Uses the backend chosen in Analyse > "
                                     "Interaction Backend, the same one for every pose.")
        self.shape = QAction("Shape and volume overlap", axes_menu, checkable=True, checked=True)
        self.features = QAction("Pharmacophore features", axes_menu, checkable=True, checked=True)
        for action in (self.interactions, self.shape, self.features):
            axes_menu.addAction(action)
            action.toggled.connect(lambda _on: self._axes_changed())
        self.axes_btn.setMenu(axes_menu)
        self._axes_changed()

        self.compare_btn = QPushButton("Compare all poses")
        self.compare_btn.clicked.connect(self._compare)
        self.compare_btn.setEnabled(False)
        self.export_btn = QPushButton("Export CSV")
        self.export_btn.setEnabled(False)
        self.export_btn.clicked.connect(self._export)

        #: The one sentence worth taking away, in plain words, above the table.
        self.headline = QLabel("")
        self.headline.setObjectName("poseLabHeadline")
        self.headline.setTextFormat(Qt.TextFormat.PlainText)
        self.headline.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)

        self.status = QLabel("Choose a reference pose, then compare.")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)

        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels([name for name, _tip in COLUMNS])
        for column, (_name, tip) in enumerate(COLUMNS):
            self.table.horizontalHeaderItem(column).setToolTip(tip)
        self.table.verticalHeader().hide()
        self.table.setSortingEnabled(True)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setToolTip("Select a row to view that pose and read its per-pose notes.")
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._row_selected)

        # The consensus is one number standing in for five claims; this says
        # which claims it is making, beside the words that spell them out.
        self.radar = AxisRadar()
        self.radar.setVisible(False)

        self.detail = QTextEdit()
        self.detail.setReadOnly(True)
        self.detail.setPlaceholderText("Select a pose to see which reference contacts it keeps, "
                                       "loses and gains.")
        # Hidden until there is something in it: an empty pane is 75px taken from the table.
        self.detail.setVisible(False)

        label = QLabel("Reference:")
        label.setBuddy(self.reference)
        sources = QHBoxLayout()
        sources.setSpacing(4)
        for widget in (self.source, self.load_poses_btn, _separator(),
                       label, self.reference, self.use_pose_btn, self.load_reference_btn,
                       _separator(), self.example_btn):
            sources.addWidget(widget)
        sources.setStretchFactor(self.reference, 1)
        sources.addStretch(0)
        controls = QHBoxLayout()
        controls.setSpacing(4)
        for widget in (self.axes_btn, self.compare_btn, self.export_btn):
            controls.addWidget(widget)
        controls.addStretch(1)
        controls.addWidget(self.headline, 1)

        bottom = QWidget()
        bottom_row = QHBoxLayout(bottom)
        bottom_row.setContentsMargins(0, 0, 0, 0)
        bottom_row.setSpacing(6)
        bottom_row.addWidget(self.radar)
        bottom_row.addWidget(self.detail, 1)

        split = QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.table)
        split.addWidget(bottom)
        split.setStretchFactor(0, 4)
        split.setStretchFactor(1, 1)
        self.detail.setMaximumHeight(160)
        self.radar.setMaximumHeight(160)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 2, 0, 0)
        layout.setSpacing(3)
        layout.addLayout(sources)
        layout.addLayout(controls)
        layout.addWidget(self.status)
        layout.addWidget(split, 1)
        layout.addWidget(CaveatBar(CAVEAT))
        self.import_caveat = CaveatBar(IMPORT_CAVEAT)
        self.import_caveat.setVisible(False)
        layout.addWidget(self.import_caveat)

        controller.consistency_busy.connect(self._busy)
        controller.consistency_ready.connect(self._ready)
        controller.reference_changed.connect(lambda _name: self.refresh_references())
        controller.docking_finished.connect(lambda _outcomes: self.refresh_references())
        self._source_changed()
        self.refresh_references()

    def _axes_changed(self) -> None:
        """Name the optional axes on the button, so a switched-off axis is never a hidden one."""
        off = [action.text().split(" (")[0] for action in
               (self.interactions, self.shape, self.features) if not action.isChecked()]
        self.axes_btn.setText("All axes" if not off else f"Axes ({3 - len(off)}/3)")
        self.axes_btn.setToolTip("Every axis is included."
                                 if not off else "Switched off: " + ", ".join(off))

    # ------------------------------------------------------------ reference choice
    def refresh_references(self) -> None:
        """Offer every reference there is: the co-crystal ligand, a trusted docked pose, a file."""
        previous = self.reference.currentData()
        self.reference.blockSignals(True)
        self.reference.clear()
        if self.c.reference is not None:
            self.reference.addItem(f"Co-crystal ligand: {self.c.reference_name}", "crystal")
        if self._pose_reference is not None:
            outcome, index = self._pose_reference
            self.reference.addItem(
                f"Docked pose: {outcome.name} #{outcome.poses[index].rank}", "pose")
        if self._file_reference is not None:
            self.reference.addItem(f"Loaded file: {self._file_reference[1]}", "file")
        if previous is not None:
            position = self.reference.findData(previous)
            if position >= 0:
                self.reference.setCurrentIndex(position)
        self.reference.blockSignals(False)
        self._reference_changed()

    def _reference_changed(self) -> None:
        has_reference = self.reference.count() > 0
        self.reference.setEnabled(has_reference)
        self.compare_btn.setEnabled(has_reference and self._have_poses())
        self._update_hint()

    def _update_hint(self) -> None:
        """Say the one thing that is missing, newest decision first.

        Both the pose source and the reference can be missing at once. Having
        each set its own message meant whichever ran last won, and the screen
        asked for a reference while no poses were loaded.
        """
        if not self._have_poses():
            self.status.setText(
                "Load the docked poses to measure, then choose a reference."
                if self._from_files() else
                "No docked poses yet. Run a docking calculation, or switch to "
                "“Poses from files” and load poses from another program.")
        elif self.reference.count() == 0:
            self.status.setText(
                "No reference pose yet. Prepare a receptor that has a co-crystal ligand, "
                "select a docked pose you trust and press “Use selected pose”, or "
                "load one from a file.")

    # -------------------------------------------------------------- pose source
    def _from_files(self) -> bool:
        return self.source.currentData() == "files"

    def _have_poses(self) -> bool:
        if self._from_files():
            return bool(self._imported and self._imported.poses)
        return bool(self.c.outcomes)

    def _source_changed(self) -> None:
        self.load_poses_btn.setEnabled(self._from_files())
        self.import_caveat.setVisible(self._from_files())
        self.use_pose_btn.setVisible(not self._from_files())
        self._reference_changed()

    def _ask_for_poses(self) -> None:
        pattern = " ".join(f"*{suffix}" for suffix in SUPPORTED_SUFFIXES)
        paths, _filter = QFileDialog.getOpenFileNames(
            self, "Load docked poses", str(self._start_folder()),
            f"Docked poses ({pattern})")
        if paths:
            self.load_poses([Path(p) for p in paths])

    def load_poses(self, paths: list[Path]) -> bool:
        """Read docked poses from files. Separate from the dialog that chose them."""
        try:
            imported = read_poses([Path(p) for p in paths])
        except PoseImportError as exc:
            self.status.setText(str(exc))
            return False
        self._imported = imported
        note = (f"Loaded {len(imported.poses)} pose(s) for {len(imported.compounds)} "
                f"compound(s) from {len(imported.sources)} file(s).")
        if imported.skipped:
            note += " Skipped: " + " ".join(imported.skipped)
        if not scores_comparable(imported):
            note += (" The files record scores from more than one program, so those scores "
                     "are not comparable and are not used to rank anything.")
        self._reference_changed()
        # After the hint, so what was just read is what the user reads.
        self.status.setText(note)
        return True

    def _ask_for_reference(self) -> None:
        pattern = " ".join(f"*{suffix}" for suffix in SUPPORTED_SUFFIXES)
        path, _filter = QFileDialog.getOpenFileName(
            self, "Load the reference binding mode", str(self._start_folder()),
            f"Reference pose ({pattern})")
        if path:
            self.load_reference(Path(path))

    def load_reference(self, path: Path) -> bool:
        """Read the reference binding mode from a file and select it."""
        try:
            molecule = read_reference(Path(path))
        except PoseImportError as exc:
            self.status.setText(str(exc))
            return False
        self._file_reference = (molecule, Path(path).stem)
        self.refresh_references()
        position = self.reference.findData("file")
        if position >= 0:
            self.reference.setCurrentIndex(position)
        return True

    def load_example(self) -> bool:
        """Load the worked example, so the screen can be seen working in one press."""
        reference, docked = example_files()
        missing = [path.name for path in (reference, docked) if not path.is_file()]
        if missing:
            self.status.setText(f"The example data is not installed: {', '.join(missing)}.")
            return False
        self.source.setCurrentIndex(self.source.findData("files"))
        if not self.load_poses([docked]) or not self.load_reference(reference):
            return False
        self.status.setText(
            "Example loaded: four compounds docked against trypsin, to be measured against "
            "benzamidine's crystal pose. Press \u201cCompare all poses\u201d.")
        return True

    def _start_folder(self) -> Path:
        project = getattr(self.c, "project", None)
        return Path(project.root) if project is not None else Path.home()

    def _use_selected_pose(self) -> None:
        if self._current is None:
            return
        self._pose_reference = self._current
        self.refresh_references()
        position = self.reference.findData("pose")
        if position >= 0:
            self.reference.setCurrentIndex(position)

    def _reference_molecule(self) -> tuple[object, str] | tuple[None, str]:
        kind = self.reference.currentData()
        if kind == "crystal":
            return self.c.reference, self.c.reference_name or "co-crystal ligand"
        if kind == "pose" and self._pose_reference is not None:
            outcome, index = self._pose_reference
            return outcome.mols[index], f"{outcome.name} #{outcome.poses[index].rank}"
        if kind == "file" and self._file_reference is not None:
            return self._file_reference
        return None, ""

    # -------------------------------------------------------------------- pose state
    def set_pose(self, outcome, pose_index: int) -> None:
        self._current = (outcome, pose_index)
        self.use_pose_btn.setEnabled(True)

    def clear_pose(self) -> None:
        self._current = None
        self.use_pose_btn.setEnabled(False)

    def clear(self) -> None:
        """Forget the results as well as the reference pose — used when results are replaced."""
        self.clear_pose()
        self._pose_reference = None
        self._rows, self._results = [], []
        self._awaiting = False
        self.headline.setText("")
        self.table.setRowCount(0)
        self.detail.clear()
        self.detail.setVisible(False)
        self.radar.clear()
        self.radar.setVisible(False)
        self.export_btn.setEnabled(False)
        self.status.setText("Choose a reference pose, then compare.")
        self.refresh_references()       # last, so it can replace that with the no-reference hint

    # --------------------------------------------------------------------- comparing
    def _compare(self) -> None:
        reference, label = self._reference_molecule()
        if reference is None:
            self.status.setText("Choose a reference pose first.")
            return
        poses, self._rows = [], []
        if self._from_files():
            for pose in (self._imported.poses if self._imported else []):
                poses.append((pose.key, pose.label, pose.mol))
                self._rows.append(pose)
        else:
            for outcome in self.c.outcomes:
                if outcome.status != "ok":
                    continue
                for index, mol in enumerate(outcome.mols):
                    if (self._pose_reference is not None and self._pose_reference[0] is outcome
                            and self._pose_reference[1] == index):
                        continue    # the reference would trivially score 100% against itself
                    poses.append(((outcome.name, outcome.poses[index].rank),
                                  f"{outcome.name} #{outcome.poses[index].rank}", mol))
                    self._rows.append((outcome, index))
        if not poses:
            self.status.setText("No other poses to compare against this reference.")
            return
        options = ConsistencyOptions(interactions=self.interactions.isChecked(),
                                     shape=self.shape.isChecked(),
                                     features=self.features.isChecked())
        self.status.setText(f"Comparing {len(poses)} pose(s) with {label}…")
        self.c.analyze_pose_consistency(reference, label, poses, options)

    def _busy(self, running: bool) -> None:
        # The controller emits this exactly when a job is submitted, so it -- not the button
        # press -- is what marks a comparison as genuinely pending.
        self._awaiting = self._awaiting or running
        self.compare_btn.setEnabled(not running and self.reference.count() > 0)
        if not running and self._awaiting:
            # _ready clears the flag, so reaching here means the job failed or was cancelled.
            self._awaiting = False
            self.status.setText("Comparison stopped before any result arrived. See the Log, "
                                "then try again.")

    def _ready(self, reference_label: str, results: list) -> None:
        if len(results) != len(self._rows):
            return      # the results changed underneath a running comparison
        self._awaiting = False
        self._results = [result for _key, result in results]
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(results))
        for row, (_key, r) in enumerate(results):
            cells = [
                QTableWidgetItem(r.label),
                QTableWidgetItem(r.verdict),
                _NumItem(r.consensus, f"{r.consensus:.2f}"),
                _NumItem(r.rmsd, "" if r.rmsd is None else f"{r.rmsd:.2f}"),
                _NumItem(r.mcs_rmsd, "" if r.mcs_rmsd is None else f"{r.mcs_rmsd:.2f}"),
                _NumItem(r.mcs_fraction, f"{r.mcs_atoms} atoms ({r.mcs_fraction:.0%})"),
                _NumItem(r.ifp_tanimoto,
                         "-" if r.ifp_tanimoto is None else f"{r.ifp_tanimoto:.2f}"),
                _NumItem(r.feature_recovery,
                         "-" if r.feature_recovery is None
                         else f"{r.matched_features} / {r.reference_features}"),
                _NumItem(r.centroid_shift,
                         "" if r.centroid_shift is None else f"{r.centroid_shift:.2f}"),
                _NumItem(r.axis_angle, "-" if r.axis_angle is None else f"{r.axis_angle:.0f}"),
                _NumItem(r.volume_overlap,
                         "-" if r.volume_overlap is None else f"{r.volume_overlap:.0f}"),
                _NumItem(r.usr, "-" if r.usr is None else f"{r.usr:.2f}"),
            ]
            cells[0].setData(Qt.ItemDataRole.UserRole, row)
            colour = _VERDICT_COLORS.get(r.verdict)
            if colour:
                cells[1].setForeground(QColor(colour))
            if r.notes:
                for item in cells:
                    item.setToolTip(" ".join(r.notes))
            for column, item in enumerate(cells):
                self.table.setItem(row, column, item)
        self.table.setSortingEnabled(True)
        self.table.sortItems(2, Qt.SortOrder.DescendingOrder)
        counts: dict[str, int] = {}
        for r in self._results:
            counts[r.verdict] = counts.get(r.verdict, 0) + 1
        summary = ", ".join(f"{n} {verdict.lower()}" for verdict, n in sorted(counts.items()))
        self.status.setText(f"{len(results)} pose(s) compared with {reference_label}: {summary}. "
                            f"The consensus column orders the list; read the individual axes "
                            f"before drawing a conclusion.")
        self.headline.setText(self._headline())
        self.export_btn.setEnabled(True)

    def _headline(self) -> str:
        """The sentence worth taking away: how many compounds, not how many poses.

        A screen is judged a compound at a time. Counting poses would say "40 of
        400" where the reader wants "9 of 40 compounds", and a compound counts
        as reproducing the reference if any one of its poses does.
        """
        order = {CONSERVED: 2, PARTIAL: 1}
        best: dict[str, int] = {}
        for row, result in zip(self._rows, self._results):
            compound = row.compound if hasattr(row, "compound") else row[0].name
            best[compound] = max(best.get(compound, 0), order.get(result.verdict, 0))
        if not best:
            return ""
        kept = sum(1 for rank in best.values() if rank > 0)
        return f"{kept} of {len(best)} compound(s) reproduce the reference binding mode"

    def _row_selected(self) -> None:
        selected = self.table.selectionModel().selectedRows()
        if not selected:
            return
        index = self.table.item(selected[0].row(), 0).data(Qt.ItemDataRole.UserRole)
        if index is None or index >= len(self._results):
            return
        self._show_detail(self._results[index])
        row = self._rows[index]
        if isinstance(row, tuple):
            self.pose_requested.emit(*row)
            return
        # An imported pose belongs to no run, so it is handed to the viewer as
        # coordinates rather than looked up in a results table it is not in.
        from rdkit import Chem
        self.imported_pose_requested.emit(row.label, Chem.MolToMolBlock(row.mol))

    def _show_detail(self, result) -> None:
        def block(title: str, items) -> str:
            body = "<br>".join(items) if items else "<i>none</i>"
            return f"<p><b>{title}</b><br>{body}</p>"

        parts = [f"<p><b>{result.label}</b>: {result.verdict} "
                 f"(consensus {result.consensus:.2f})</p>"]
        if result.ifp_tanimoto is not None:
            parts += [block("Reference contacts kept", result.conserved),
                      block("Reference contacts lost", result.missing),
                      block("Contacts not in the reference", result.gained)]
        if result.missed_features:
            parts.append(block("Reference feature kinds not fully reproduced",
                               result.missed_features))
        if result.notes:
            parts.append(block("Notes", result.notes))
        self.detail.setHtml("".join(parts))
        self.detail.setVisible(True)
        self.radar.set_result(result)
        self.radar.setVisible(self.radar.has_data())

    # ------------------------------------------------------------------------ export
    def _export(self) -> None:
        if not self._results:
            return
        project = self.c.ensure_project()
        default = str(project.root / "exports" / "pose_consistency.csv")
        path, _filter = QFileDialog.getSaveFileName(self, "Export pose consistency", default,
                                                    "CSV (*.csv)")
        if not path:
            return
        from mds.chem.workflow import write_csv
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        write_csv(target, rows(self._results))
        self.status.setText(f"Exported {len(self._results)} row(s) to {target.name}.")
