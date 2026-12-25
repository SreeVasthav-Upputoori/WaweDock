"""PoseLab: rank docked compounds by how well they reproduce a reference binding mode.

Why this is its own screen
--------------------------
Docking gives every pose a score, and that score is a poor guide to which compound is
worth making. What a chemist actually does, given a known binder, is look at whether a
docked compound lands the same way: the same sub-pocket, the same contacts, the same
shape. At five compounds that is an afternoon with a mouse. At twenty thousand nobody
does it at all, so the screen gets ranked by score instead.

PoseLab does that comparison in bulk. It is deliberately separate from the Interactions
screen, which is for looking at one pose at a time and computes no verdicts. Nothing is
ranked there and nothing is inspected pose by pose here.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (QAbstractItemView, QHeaderView, QTableWidget,
                               QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

from mds.gui.panels.consistency_panel import ConsistencyPanel
from mds.gui.panels.pharmacophore_panel import PharmacophorePanel

COMPARISON_COLUMNS = ["Ligand", "Pose", "Score (kcal/mol)", "RMSD lb", "RMSD ub",
                      "RMSD to crystal (Å)", "Conformer"]


class PoseLabPanel(QWidget):
    """The analysis screen: a reference binding mode in, a ranked verdict table out."""

    pose_requested = Signal(object, int)         # LigandOutcome, pose index
    imported_pose_requested = Signal(str, str)   # display name, MDL mol block

    def __init__(self, controller, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.c = controller

        self.consistency_panel = ConsistencyPanel(controller)
        self.consistency_panel.pose_requested.connect(self.pose_requested)
        self.consistency_panel.imported_pose_requested.connect(self.imported_pose_requested)
        self.pharmacophore_panel = PharmacophorePanel(controller)
        self.pharmacophore_panel.pose_requested.connect(self.pose_requested)
        self.comparison = QTableWidget(0, len(COMPARISON_COLUMNS))
        self.comparison.setHorizontalHeaderLabels(COMPARISON_COLUMNS)
        self.comparison.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.comparison.verticalHeader().hide()
        self.comparison.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.comparison.setToolTip("The poses selected in Interactions, side by side.")

        self.tabs = QTabWidget()
        self.tabs.setObjectName("poseLabTabs")
        self.tabs.setDocumentMode(True)
        self.tabs.addTab(self.consistency_panel, "Analyse")
        self.tabs.addTab(self.pharmacophore_panel, "Pharmacophore")
        self.tabs.addTab(self.comparison, "Selected poses")

        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 4)
        layout.setSpacing(4)
        # No heading here: the stage band above already names this screen and
        # says what it does, and repeating it is the duplication this split
        # exists to remove.
        layout.addWidget(self.tabs, 1)

        controller.docking_finished.connect(lambda _outcomes: self.clear())

    # ------------------------------------------------------------------ pose relay
    def set_pose(self, outcome, pose_index: int) -> None:
        """Follow the pose chosen on the Interactions screen, so both agree on one pose."""
        self.consistency_panel.set_pose(outcome, pose_index)
        self.pharmacophore_panel.set_pose(outcome, pose_index)

    def clear_pose(self) -> None:
        self.consistency_panel.clear_pose()
        self.pharmacophore_panel.clear_pose()

    def set_comparison_rows(self, rows: list[list[str]]) -> None:
        self.comparison.setRowCount(len(rows))
        for r, cells in enumerate(rows):
            for col, text in enumerate(cells):
                self.comparison.setItem(r, col, QTableWidgetItem(text))

    def clear(self) -> None:
        self.consistency_panel.clear()
        self.pharmacophore_panel.clear()
        self.comparison.setRowCount(0)
