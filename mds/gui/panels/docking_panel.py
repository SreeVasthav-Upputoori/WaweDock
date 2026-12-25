"""Collapsible docking workflow backed by the existing controller and jobs."""

from __future__ import annotations

import os
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout,
                               QGroupBox, QHBoxLayout, QInputDialog, QLabel, QLineEdit,
                               QListWidget, QListWidgetItem, QPushButton, QScrollArea, QSpinBox,
                               QSizePolicy, QStyle, QToolButton, QVBoxLayout, QWidget)

from mds.chem.box import DockingBox
from mds.chem.ligand import SUPPORTED_SUFFIXES
from mds.chem.receptor import HeteroResidue, ReceptorOptions
from mds.chem.workflow import DockingParameters
from mds.gui.controller import Controller

SITE_METHODS = ["Co-crystal ligand", "Selected residues", "Whole protein (blind docking)", "Manual"]


def _spin(minimum: float, maximum: float, value: float, step: float = 1.0, decimals: int = 1) -> QDoubleSpinBox:
    s = QDoubleSpinBox()
    s.setRange(minimum, maximum)
    s.setDecimals(decimals)
    s.setSingleStep(step)
    s.setValue(value)
    return s


STEP_TITLES = ("Receptor Preparation", "Ligand Preparation", "Docking Box Configuration",
               "Docking Execution", "Results Review")


#: Statuses that mean the step cannot be considered finished.
NEEDS_ATTENTION = frozenset({"Needs attention", "Failed", "Cancelled"})


def _badge_tick(label, size: int):
    """The done tick, drawn to fit ``label`` at the display's own resolution."""
    from mds.gui.icons import glyph
    window = label.window().windowHandle()
    screen = window.screen() if window is not None else None
    ratio = screen.devicePixelRatio() if screen is not None else label.devicePixelRatioF()
    # Inside the round badge, so a little smaller than the badge itself.
    return glyph("tick", "#FFFFFF", max(8, round(size * 0.62)), ratio)


def _set_state(widget, state: str) -> None:
    """Set a widget's ``state`` property and make Qt restyle it.

    Qt resolves stylesheet rules when a widget is polished, so changing a
    property the stylesheet selects on does nothing visible on its own.
    """
    if widget.property("state") == state:
        return
    widget.setProperty("state", state)
    style = widget.style()
    style.unpolish(widget)
    style.polish(widget)


class DockingPanel(QScrollArea):
    step_activated = Signal(int)
    results_requested = Signal()
    protein_health_requested = Signal()

    def __init__(self, controller: Controller, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.c = controller
        self.setWidgetResizable(True)
        self._running = controller.docking_running
        self._execution_status = ""
        self.current_step = -1
        self.step_buttons: list[QPushButton] = []
        self.step_badges: list[QLabel] = []   # the number, or a tick once done
        self.step_titles: list[QLabel] = []
        self.step_labels: list[QLabel] = []   # the status line under the title
        self.step_arrows: list[QLabel] = []
        self.step_pages: list[QGroupBox] = []
        self.step_status: list[str] = [""] * len(STEP_TITLES)
        self.setFrameShape(QScrollArea.Shape.NoFrame)
        body = QWidget()
        lay = QVBoxLayout(body)
        lay.setContentsMargins(0, 8, 0, 8)
        lay.setSpacing(6)
        for index, page in enumerate((self._receptor_group(), self._ligand_group(),
                                      self._site_group(), self._docking_group(), self._results_group())):
            page.setTitle("")
            page.setFlat(True)
            button = QPushButton()
            button.setObjectName(f"dockingStep{index + 1}")
            # Styled by the theme as an accordion header, not a plain button.
            button.setProperty("step", True)
            # A step reads at a glance: a state badge, the step's name, and
            # where it stands. The badge carries the colour so the status line
            # does not have to shout.
            header = QHBoxLayout(button)
            header.setContentsMargins(10, 8, 10, 8)
            header.setSpacing(9)
            arrow = QLabel()
            arrow.setFixedWidth(12)
            badge = QLabel(str(index + 1))
            badge.setProperty("stepBadge", True)
            badge.setAlignment(Qt.AlignmentFlag.AlignCenter)
            title = QLabel(STEP_TITLES[index])
            title.setProperty("stepTitle", True)
            title.setWordWrap(True)
            label = QLabel()
            label.setProperty("stepStatus", True)
            label.setWordWrap(True)
            text = QVBoxLayout()
            text.setContentsMargins(0, 0, 0, 0)
            text.setSpacing(1)
            text.addWidget(title)
            text.addWidget(label)
            for child in (arrow, badge, title, label):
                child.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
            header.addWidget(arrow, 0, Qt.AlignmentFlag.AlignTop)
            header.addWidget(badge, 0, Qt.AlignmentFlag.AlignTop)
            header.addLayout(text, 1)
            self.step_badges.append(badge)
            self.step_titles.append(title)
            self.step_labels.append(label)
            self.step_arrows.append(arrow)
            button.setCheckable(True)
            button.setMinimumHeight(self.fontMetrics().lineSpacing() * 3 + 12)
            button.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            button.clicked.connect(lambda _on=False, i=index: self.show_step(
                -1 if self.current_step == i else i))
            self.step_buttons.append(button)
            self.step_pages.append(page)
            lay.addWidget(button)
            lay.addWidget(page)
        lay.addStretch()
        self.setWidget(body)
        self.show_step(0)

        c = self.c
        c.project_changed.connect(self._on_project_changed)
        c.structure_loaded.connect(self._on_structure)
        c.structure_edited.connect(lambda _old, path: self._on_structure(Path(path).stem, path))
        c.receptor_prepared.connect(self._on_receptor)
        c.receptor_checked.connect(self._on_receptor_check)
        c.receptor_check_busy.connect(self._set_receptor_check_busy)
        c.receptor_preparation_busy.connect(self._set_receptor_preparation_busy)
        c.redock_validation_busy.connect(self._set_redock_validation_busy)
        c.redock_validation_ready.connect(self._on_redock_validation_ready)
        c.hetero_found.connect(self._on_hetero)
        c.ligands_changed.connect(self._refresh_ligands)
        c.ligands_prepared.connect(lambda _o: self._refresh_ligands())
        c.box_changed.connect(self._on_box)
        c.reference_changed.connect(self._on_reference)
        for signal in (c.receptor_prepared, c.ligands_prepared, c.reference_changed):
            signal.connect(lambda *_args: self._on_box(self.c.box))
        c.docking_started.connect(lambda: self._set_running(True))
        c.docking_finished.connect(self._on_docking_finished)
        c.runner.job_cancelled.connect(lambda _i: self._on_job_stopped("Cancelled"))
        c.runner.job_failed.connect(lambda _i, _t: self._on_job_stopped("Failed"))
        c.preparation_failed.connect(self._preparation_failed)
        for signal in (c.receptor_prepared, c.ligands_changed, c.ligands_prepared,
                       c.box_changed, c.docking_finished):
            signal.connect(self._refresh_steps)
        self._refresh_ligands()
        self._site_changed()
        self._refresh_steps()

    def _set_badge(self, badge, done: bool, number: int) -> None:
        """Show the tick or the step number in ``badge``.

        The tick is drawn, not typed. U+2713 is missing from most UI fonts, so
        it arrives from whatever fallback the system has: lighter than the rest
        of the interface, vertically off-centre in a round badge, and against a
        saturated fill it reads as a grey smudge rather than a tick.
        """
        if done:
            badge.setText("")
            badge.setPixmap(_badge_tick(badge, badge.width() or 24))
        else:
            badge.setPixmap(QPixmap())      # clearPixmap keeps the old size hint
            badge.setText(str(number))

    def show_step(self, index: int) -> None:
        """Expand one step, or collapse all with -1, retaining every control value."""
        if index < -1 or index >= len(self.step_pages):
            raise ValueError(f"Unknown docking step: {index}")
        self.current_step = index
        for i, (button, page) in enumerate(zip(self.step_buttons, self.step_pages)):
            expanded = i == index
            button.setChecked(expanded)
            self.step_arrows[i].setPixmap(self.style().standardIcon(
                QStyle.StandardPixmap.SP_ArrowDown if expanded else QStyle.StandardPixmap.SP_ArrowRight
            ).pixmap(12, 12))
            page.setVisible(expanded)
        if index >= 0:
            self.ensureWidgetVisible(self.step_buttons[index])
            self.step_activated.emit(index)

    def _advanced_section(self, title: str, content: QWidget) -> QWidget:
        """Return a compact disclosure section for expert-only parameters."""
        wrapper = QWidget()
        layout = QVBoxLayout(wrapper)
        layout.setContentsMargins(0, 4, 0, 0)
        layout.setSpacing(2)
        button = QToolButton()
        button.setText(title)
        button.setCheckable(True)
        button.setChecked(False)
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        button.setArrowType(Qt.ArrowType.RightArrow)
        button.toggled.connect(content.setVisible)
        button.toggled.connect(lambda on: button.setArrowType(
            Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow))
        content.setVisible(False)
        layout.addWidget(button)
        layout.addWidget(content)
        return wrapper

    def _results_group(self) -> QGroupBox:
        group = QGroupBox()
        layout = QVBoxLayout(group)
        self.results_summary = QLabel("Run docking to review poses and scores.")
        self.results_summary.setWordWrap(True)
        layout.addWidget(self.results_summary)
        self.review_btn = QPushButton("Review Results")
        self.review_btn.clicked.connect(lambda: self.results_requested.emit())
        layout.addWidget(self.review_btn)
        return group

    def _refresh_steps(self, *_args) -> None:
        c = self.c
        ready_names = {lig.name for lig in c.prepared}
        entry_names = {lig.name for lig in c.entries}
        ligands_ready = bool(entry_names) and entry_names <= ready_names
        valid_box = c.box is not None and not c.validate_box().errors
        successes = [o for o in c.outcomes if o.status == "ok" and o.poses]
        poses = sum(len(o.poses) for o in successes)
        failures = sum(o.status != "ok" or not o.poses for o in c.outcomes)
        statuses = [
            "Prepared" if c.receptor else ("Not prepared" if c.source_pdb else "Load a structure"),
            (f"{len(ready_names)}/{len(entry_names)} prepared" if entry_names else "Add ligands"),
            "Ready" if valid_box else ("Needs attention" if c.box else "Define a box"),
            "Running" if self._running else (self._execution_status or (
                "Needs attention" if failures else ("Completed" if successes else "Not run"))),
            f"{poses} poses available" if poses else "No poses yet",
        ]
        completed = [bool(c.receptor), ligands_ready, valid_box,
                     bool(successes) and not failures and not self._running and not self._execution_status, False]
        self.step_status = statuses
        for i, button in enumerate(self.step_buttons):
            state = ("attention" if statuses[i] in NEEDS_ATTENTION else
                     "running" if statuses[i] == "Running" else
                     "done" if completed[i] else "todo")
            badge = self.step_badges[i]
            self._set_badge(badge, completed[i], i + 1)
            self.step_labels[i].setText(statuses[i])
            for widget in (badge, self.step_labels[i]):
                _set_state(widget, state)
            button.setToolTip(f"{STEP_TITLES[i]}: {statuses[i]}. Click to expand or collapse.")
            button.setAccessibleName(f"Step {i + 1}: {STEP_TITLES[i]}. {statuses[i]}")
        self.results_summary.setText(
            f"{len(successes)} ligand(s), {poses} pose(s) available. "
            f"{failures} ligand(s) failed or produced no poses."
            if c.outcomes else "Run docking to review poses and scores.")
        self.review_btn.setEnabled(bool(c.outcomes))
        missing = []
        if c.receptor is None:
            missing.append("prepare a receptor")
        if not c.prepared:
            missing.append("prepare ligands")
        if not valid_box:
            missing.append("define a valid docking box")
        self.run_readiness.setText("Before docking: " + "; ".join(missing) + "."
                                   if missing else "Ready to dock with the current project inputs.")
        self.run_btn.setEnabled(not self._running and not missing)

    def _on_project_changed(self) -> None:
        self.rec_check.clear()
        self._execution_status = ""
        if self.c.source_pdb is None:
            self.rec_label.setText("No structure loaded (File > Open Structure or Fetch from PDB)")
            self.rec_status.clear()
        self._on_hetero(self.c.hetero)
        self._refresh_ligands()
        self._on_reference(self.c.reference_name)
        self._on_box(self.c.box)
        self._set_running(self.c.docking_running)
        self._refresh_steps()

    # ------------------------------------------------------------ 1. receptor
    def _receptor_group(self) -> QGroupBox:
        g = QGroupBox("1  Receptor")
        f = QFormLayout(g)
        f.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.rec_label = QLabel("<i>No structure loaded (File ▸ Open Structure or Fetch from PDB)</i>")
        self.rec_label.setWordWrap(True)
        self.chains = QLineEdit()
        self.chains.setPlaceholderText("all chains  (or e.g. A,B)")
        self.keep_metals = QCheckBox("Keep metal ions")
        self.keep_metals.setToolTip("Retain Zn, Mg, Ca, Mn, Fe and Cu ions during receptor preparation.")
        self.keep_metals.setChecked(True)
        self.retain_waters = QCheckBox("Retain binding-site waters")
        self.retain_waters.setToolTip("Keep crystallographic waters within 4 A of an extracted ligand.")
        self.water_cutoff = _spin(2.0, 6.0, 4.0, 0.5)
        self.water_cutoff.setSuffix(" A")
        self.water_cutoff.setEnabled(False)
        self.retain_waters.toggled.connect(self.water_cutoff.setEnabled)
        self.ph = _spin(4.0, 10.0, 7.4, 0.1)
        self.check_rec_btn = QPushButton("Validate only")
        self.check_rec_btn.setToolTip("Review selected chains, missing backbone atoms, chain gaps, "
                                     "alternate conformations, waters, metals and pH without changing the structure.")
        self.check_rec_btn.clicked.connect(lambda: self.c.inspect_receptor(self._receptor_options()))
        self.rec_check = QLabel("")
        self.rec_check.setTextFormat(Qt.TextFormat.PlainText)
        self.rec_check.setWordWrap(True)
        self.chains.textChanged.connect(self.rec_check.clear)
        self.ph.valueChanged.connect(self.rec_check.clear)
        self.keep_metals.toggled.connect(self.rec_check.clear)
        self.retain_waters.toggled.connect(self.rec_check.clear)
        self.water_cutoff.valueChanged.connect(self.rec_check.clear)
        self.prep_rec_btn = QPushButton("Prepare Receptor")
        self.prep_rec_btn.setToolTip("Remove non-selected waters, rebuild missing atoms, assign protonation at the "
                                     "chosen pH (PDB2PQR/PROPKA), build PDBQT (Meeko)")
        self.prep_rec_btn.clicked.connect(self._prepare_receptor)
        self.rec_status = QLabel("")
        self.rec_status.setWordWrap(True)
        f.addRow(self.rec_label)
        advanced = QWidget()
        advanced_form = QFormLayout(advanced)
        advanced_form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        advanced_form.addRow("Chains", self.chains)
        advanced_form.addRow(self.keep_metals)
        advanced_form.addRow(self.retain_waters)
        advanced_form.addRow("Water cutoff", self.water_cutoff)
        advanced_form.addRow("Protonation pH", self.ph)
        f.addRow(self._advanced_section("Advanced Settings", advanced))
        self.health_btn = QPushButton("Open detailed diagnostics")
        self.health_btn.setToolTip("Open read-only structural diagnostics and navigate issues in the molecular viewer.")
        self.health_btn.clicked.connect(self.protein_health_requested.emit)
        f.addRow(self.health_btn)
        f.addRow(self.check_rec_btn)
        f.addRow(self.rec_check)
        f.addRow(self.prep_rec_btn)
        f.addRow(self.rec_status)
        return g

    def _prepare_receptor(self) -> None:
        self.show_step(0)
        self.c.prepare_receptor(self._receptor_options())

    def _receptor_options(self) -> ReceptorOptions:
        chains = [x.strip() for x in self.chains.text().split(",") if x.strip()] or None
        return ReceptorOptions(chains=chains, keep_metals=self.keep_metals.isChecked(), ph=self.ph.value(),
                               retain_binding_site_waters=self.retain_waters.isChecked(),
                               water_cutoff=self.water_cutoff.value())

    def _set_receptor_check_busy(self, busy: bool) -> None:
        for widget in (self.check_rec_btn, self.chains, self.ph, self.keep_metals,
                       self.retain_waters, self.water_cutoff):
            widget.setEnabled(not busy)
        if busy:
            self.rec_check.setText("Checking receptor...")
        elif self.rec_check.text() == "Checking receptor...":
            self.rec_check.clear()

    def _set_receptor_preparation_busy(self, busy: bool) -> None:
        for widget in (self.prep_rec_btn, self.check_rec_btn, self.chains, self.ph,
                       self.keep_metals, self.retain_waters, self.water_cutoff):
            widget.setEnabled(not busy)
        if busy:
            self.prep_rec_btn.setText("Preparing Receptor...")
            self.rec_status.setText("Preparing receptor...")
        else:
            self.prep_rec_btn.setText("Prepare Receptor")
            chemistry_available = self.c.chemistry is not None and self.c.chemistry.available
            self.check_rec_btn.setEnabled(True)
            self.prep_rec_btn.setEnabled(chemistry_available and self.c.source_pdb is not None)

    def _on_receptor_check(self, report) -> None:
        issues = report.errors + report.warnings
        summary = f"Check: {len(report.errors)} error(s), {len(report.warnings)} warning(s)."
        self.rec_check.setText(summary + ("\n" + "\n".join(issues[:3]) if issues else "") +
                               "\nFull details: Window > Panels > Preparation Report.")

    def _on_structure(self, name: str, path: str) -> None:
        self.rec_check.clear()
        self.rec_label.setText(f"Structure: <b>{name}</b> ({Path(path).name})")
        self.rec_status.setText("Not prepared yet")
        self._refresh_steps()

    def _on_receptor(self, result) -> None:
        w = len(result.report.warnings)
        self.rec_status.setText(f"✔ Prepared: {result.n_atoms} atoms, {w} warning(s). See the "
                                "Preparation Report tab.")

    def _preparation_failed(self, kind: str, _message: str) -> None:
        if kind == "receptor":
            self.rec_status.setText("Preparation failed. Open Preparation Report or Log for details.")
        elif kind == "ligands":
            self.lig_status.setText("Preparation failed. Open Preparation Report or Log for details.")

    # ------------------------------------------------------------- 2. ligands
    def _ligand_group(self) -> QGroupBox:
        g = QGroupBox("2  Ligands")
        v = QVBoxLayout(g)
        self.lig_list = QListWidget()
        self.lig_list.setMinimumHeight(110)
        v.addWidget(self.lig_list)
        row = QHBoxLayout()
        for text, slot in (("SMILES…", self._add_smiles), ("Import…", self._import_file),
                           ("Remove", self._remove_ligand)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            row.addWidget(b)
        v.addLayout(row)
        self.redock_btn = QPushButton("Redock co-crystal ligand")
        self.redock_btn.setToolTip("Adds the crystal ligand (re-built in 3D from its chemistry, not its "
                                   "crystal pose), sets the box around it, and reports RMSD to the "
                                   "experimental pose after docking.")
        self.redock_btn.clicked.connect(self._redock)
        v.addWidget(self.redock_btn)
        self.validate_redock_btn = QPushButton("Validate by Redocking")
        self.validate_redock_btn.setToolTip(
            "Fetch the co-crystal ligand definition, rebuild the receptor, and dock independently "
            "to test whether the crystal pose is reproduced. RMSD below 2 A is the conventional success criterion."
        )
        self.validate_redock_btn.clicked.connect(self._validate_redocking)
        v.addWidget(self.validate_redock_btn)
        self.validate_redock_status = QLabel("")
        self.validate_redock_status.setWordWrap(True)
        v.addWidget(self.validate_redock_status)
        f = QFormLayout()
        f.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.ionize = QComboBox()
        self.ionize.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.ionize.setMinimumContentsLength(12)
        self.ionize.addItem("Keep input protonation", "none")
        self.ionize.addItem("Heuristic ionisation (acids, amines, amidines)", "simple")
        self.confs = QSpinBox()
        self.confs.setRange(1, 20)
        self.lig_seed = QSpinBox()
        self.lig_seed.setRange(0, 2_000_000_000)
        self.lig_seed.setValue(42)
        advanced = QWidget()
        advanced_form = QFormLayout(advanced)
        advanced_form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        advanced_form.addRow("Ionisation", self.ionize)
        advanced_form.addRow("Input conformers", self.confs)
        advanced_form.addRow("Random seed", self.lig_seed)
        v.addWidget(self._advanced_section("Advanced Settings", advanced))
        self.prep_lig_btn = QPushButton("Prepare Ligands")
        self.prep_lig_btn.clicked.connect(self._prepare_ligands)
        v.addWidget(self.prep_lig_btn)
        self.lig_status = QLabel("")
        self.lig_status.setWordWrap(True)
        v.addWidget(self.lig_status)
        return g

    def _add_smiles(self) -> None:
        self.show_step(1)
        text, ok = QInputDialog.getText(self, "Add ligand", "SMILES (optionally followed by a name):")
        if not ok or not text.strip():
            return
        parts = text.strip().split(None, 1)
        self.c.add_smiles(parts[0], parts[1] if len(parts) > 1 else "")

    def _import_file(self) -> None:
        self.show_step(1)
        exts = " ".join(f"*{s}" for s in SUPPORTED_SUFFIXES)
        path, _ = QFileDialog.getOpenFileName(self, "Import ligands", "", f"Ligand files ({exts})")
        if path:
            self.c.import_ligand_file(Path(path))

    def _remove_ligand(self) -> None:
        for item in self.lig_list.selectedItems():
            self.c.remove_ligand(item.data(Qt.ItemDataRole.UserRole))

    def _redock(self) -> None:
        candidates = [h for h in self.c.hetero if h.kind == "ligand" and h.extracted_to]
        if not candidates:
            self.c.error.emit("No co-crystal ligand", "Prepare the receptor first; extracted hetero "
                              "groups are listed after preparation.")
            return
        if len(candidates) == 1:
            self.c.redock_cocrystal(candidates[0])
            return
        labels = [h.label for h in candidates]
        label, ok = QInputDialog.getItem(self, "Redock co-crystal ligand", "Ligand:", labels, 0, False)
        if ok:
            self.c.redock_cocrystal(candidates[labels.index(label)])

    def _validate_redocking(self) -> None:
        candidates = [h for h in self.c.hetero if h.kind == "ligand" and h.extracted_to]
        if not candidates:
            self.c.error.emit(
                "No co-crystal ligand",
                "Prepare the receptor first; extracted hetero groups are listed after preparation.",
            )
            return
        if len(candidates) == 1:
            hetero = candidates[0]
        else:
            labels = [h.label for h in candidates]
            label, ok = QInputDialog.getItem(
                self, "Validate by Redocking", "Co-crystal ligand:", labels, 0, False
            )
            if not ok:
                return
            hetero = candidates[labels.index(label)]
        self.validate_redock_status.setText("Running independent redocking validation...")
        self.c.validate_redocking(
            hetero,
            exhaustiveness=self.exh.value(),
            ionize=self.ionize.currentData(),
            seed=self.lig_seed.value(),
        )

    def _set_redock_validation_busy(self, busy: bool) -> None:
        self.validate_redock_btn.setEnabled(not busy)
        if busy:
            self.validate_redock_status.setText("Running independent redocking validation...")
        elif self.validate_redock_status.text() == "Running independent redocking validation...":
            self.validate_redock_status.clear()

    def _on_redock_validation_ready(self, result) -> None:
        if not result:
            self.validate_redock_status.setText("Validation failed. Open Preparation Report or Log for details.")
            return
        rmsd = result.get("top_pose_rmsd_A")
        rmsd_text = f"{rmsd:.2f} Å" if isinstance(rmsd, (int, float)) else "not available"
        score = result.get("top_score_kcal_per_mol")
        score_text = f"{score:.2f} kcal/mol" if isinstance(score, (int, float)) else "not available"
        verdict = "SUCCESS (<2 Å)" if result.get("success_top_pose") else "NOT reproduced (≥2 Å)"
        self.validate_redock_status.setText(
            f"{verdict}\nTop-pose RMSD: {rmsd_text}\nTop-pose score: {score_text}"
        )

    def _prepare_ligands(self) -> None:
        self.show_step(1)
        self.c.prepare_ligands(ionize=self.ionize.currentData(), n_conformers=self.confs.value(),
                               seed=self.lig_seed.value())

    def _refresh_ligands(self) -> None:
        self.lig_list.clear()
        ready = {p.name for p in self.c.prepared}
        for e in self.c.entries:
            mark = "✔ " if e.name in ready else "○ "
            item = QListWidgetItem(f"{mark}{e.name}")
            item.setData(Qt.ItemDataRole.UserRole, e.name)
            self.lig_list.addItem(item)

    # ----------------------------------------------------------- 3. binding site
    def _site_group(self) -> QGroupBox:
        g = QGroupBox("3  Binding site / docking box")
        f = QFormLayout(g)
        f.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.site_method = QComboBox()
        self.site_method.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.site_method.setMinimumContentsLength(12)
        self.site_method.addItems(SITE_METHODS)
        self.site_method.currentIndexChanged.connect(self._site_changed)
        self.site_hetero = QComboBox()
        self.site_hetero.currentIndexChanged.connect(self._box_reference_changed)
        self.site_hetero.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.site_hetero.setMinimumContentsLength(12)
        self.residues = QLineEdit()
        self.residues.setPlaceholderText("e.g. A:25, A:27, B:50   (chain:number)")
        self.padding = _spin(2, 30, 8.0, 0.5)
        self.site_btn = QPushButton("Create Box")
        self.site_btn.clicked.connect(self._make_box)
        self.cx, self.cy, self.cz = (_spin(-9999, 9999, 0, 0.5, 2) for _ in range(3))
        self.sx, self.sy, self.sz = (_spin(1, 126, 20, 1, 1) for _ in range(3))
        for s in (self.cx, self.cy, self.cz, self.sx, self.sy, self.sz):
            s.setMinimumWidth(60)
            s.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
            s.valueChanged.connect(self._manual_edit)
        self._updating_box = False
        self.box_status = QLabel("")
        self.box_status.setWordWrap(True)
        self.box_status.setTextFormat(Qt.TextFormat.PlainText)
        f.addRow("Method", self.site_method)
        f.addRow("Ligand", self.site_hetero)
        f.addRow("Residues", self.residues)
        f.addRow("Padding (Å)", self.padding)
        f.addRow(self.site_btn)
        for label, widgets in (("Centre x/y/z", (self.cx, self.cy, self.cz)),
                               ("Size x/y/z (Å)", (self.sx, self.sy, self.sz))):
            row = QHBoxLayout()
            for w in widgets:
                row.addWidget(w)
            f.addRow(label, row)
        f.addRow(self.box_status)
        return g

    def _site_changed(self) -> None:
        m = self.site_method.currentIndex()
        self.site_hetero.setEnabled(m == 0)
        self.residues.setEnabled(m == 1)
        self.padding.setEnabled(m in (0, 1))
        self.site_btn.setEnabled(m != 3)

    def _on_hetero(self, hetero: list[HeteroResidue]) -> None:
        self.site_hetero.clear()
        for h in hetero:
            if h.kind == "ligand" and h.extracted_to:
                self.site_hetero.addItem(f"{h.label} ({h.atoms} atoms)", h)

    def _box_reference_changed(self, *_args) -> None:
        hetero = self.site_hetero.currentData()
        self.c.set_box_reference(hetero.extracted_to if hetero else None)

    def _make_box(self) -> None:
        m = self.site_method.currentIndex()
        try:
            if m == 0:
                h = self.site_hetero.currentData()
                if h is None:
                    raise ValueError("No co-crystal ligand available (prepare the receptor first).")
                self.c.box_from_hetero(h, self.padding.value())
            elif m == 1:
                residues = set()
                for tok in self.residues.text().replace(";", ",").split(","):
                    tok = tok.strip()
                    if tok:
                        chain, num = tok.split(":")
                        residues.add((chain.strip(), int(num)))
                if not residues:
                    raise ValueError("Enter residues as chain:number, e.g. A:25, A:27")
                self.c.box_from_residues(residues, self.padding.value())
            elif m == 2:
                self.c.blind_box()
        except (ValueError, OSError) as exc:
            self.c.error.emit("Cannot create box", str(exc))

    def _manual_edit(self) -> None:
        if self._updating_box:
            return
        self.c.set_box(DockingBox((self.cx.value(), self.cy.value(), self.cz.value()),
                                  (self.sx.value(), self.sy.value(), self.sz.value())))

    def _on_box(self, box: DockingBox | None) -> None:
        if box is None:
            self.box_status.setText("")
            return
        self._updating_box = True
        for spin, val in zip((self.cx, self.cy, self.cz, self.sx, self.sy, self.sz), (*box.center, *box.size)):
            spin.setValue(val)
        self._updating_box = False
        rep = self.c.validate_box()
        icon = {"error": "✖", "warning": "⚠", "info": "ℹ"}
        self.box_status.setText("\n".join(f"{icon[e.level.value]} {e.text}" for e in rep.entries))

    # ----------------------------------------------------------- 4. docking
    def _docking_group(self) -> QGroupBox:
        g = QGroupBox("4  AutoDock Vina")
        f = QFormLayout(g)
        f.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        self.scoring = QComboBox()
        self.scoring.addItem("Vina", "vina")
        self.scoring.addItem("Vinardo", "vinardo")
        self.exh = QSpinBox()
        self.exh.setRange(1, 1024)
        self.exh.setValue(16)
        self.exh.setToolTip("Search effort. 8 = Vina default; use 32+ for large boxes or flexible ligands.")
        self.modes = QSpinBox()
        self.modes.setRange(1, 100)
        self.modes.setValue(9)
        self.erange = _spin(0.5, 10.0, 3.0, 0.5)
        self.cpu = QSpinBox()
        self.cpu.setRange(0, os.cpu_count() or 64)
        self.cpu.setSpecialValueText("all cores")
        self.seed = QSpinBox()
        self.seed.setRange(0, 2_000_000_000)
        self.seed.setValue(42)
        f.addRow("Exhaustiveness", self.exh)
        f.addRow("Number of poses", self.modes)
        advanced = QWidget()
        advanced_form = QFormLayout(advanced)
        advanced_form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        advanced_form.addRow("Scoring function", self.scoring)
        advanced_form.addRow("Energy range (kcal/mol)", self.erange)
        advanced_form.addRow("CPU threads", self.cpu)
        advanced_form.addRow("Random seed", self.seed)
        f.addRow(self._advanced_section("Advanced Settings", advanced))
        self.run_readiness = QLabel()
        self.run_readiness.setWordWrap(True)
        f.addRow(self.run_readiness)
        self.run_btn = QPushButton("▶  Run Docking")
        # The one filled button in the window: the theme paints "primary" in the
        # brand blue. An inline stylesheet here would override the theme.
        self.run_btn.setProperty("primary", True)
        self.run_btn.clicked.connect(self._run)
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self.c.cancel_docking)
        self.ref_label = QLabel("")
        self.ref_label.setWordWrap(True)
        row = QHBoxLayout()
        row.addWidget(self.run_btn, 3)
        row.addWidget(self.cancel_btn, 1)
        f.addRow(row)
        f.addRow(self.ref_label)
        note = QLabel("<small>Scores are Vina predictions in kcal/mol, not measured affinities.</small>")
        note.setWordWrap(True)
        f.addRow(note)
        return g

    def _run(self) -> None:
        self.show_step(3)
        self.c.run_docking(DockingParameters(self.exh.value(), self.modes.value(), self.erange.value(),
                                             self.cpu.value(), self.seed.value(), self.scoring.currentData()))

    def _set_running(self, running: bool) -> None:
        self._running = running
        if running:
            self._execution_status = ""
        self.run_btn.setEnabled(not running and self._is_ready_to_run())
        self.cancel_btn.setEnabled(running)
        self._refresh_steps()

    def _on_docking_finished(self, _outcomes) -> None:
        self._execution_status = ""
        self._set_running(False)

    def _on_job_stopped(self, status: str) -> None:
        if self._running and not self.c.docking_running:
            self._execution_status = status
        self._set_running(self.c.docking_running)

    def _is_ready_to_run(self) -> bool:
        ready_names = {lig.name for lig in self.c.prepared}
        entry_names = {lig.name for lig in self.c.entries}
        return (self.c.receptor is not None and bool(entry_names) and
                entry_names <= ready_names and self.c.box is not None and
                not self.c.validate_box().errors)

    def _on_reference(self, name: str) -> None:
        self.ref_label.setText(f"Validation reference: <b>{name}</b> (RMSD to crystal pose will be "
                               "reported)" if name else "")

    def apply_params(self, p: DockingParameters) -> None:
        self.exh.setValue(p.exhaustiveness)
        self.modes.setValue(p.num_modes)
        self.erange.setValue(p.energy_range)
        self.cpu.setValue(p.cpu)
        self.seed.setValue(p.seed)
        self.scoring.setCurrentIndex(max(0, self.scoring.findData(p.scoring)))
