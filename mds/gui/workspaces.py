"""Workspace navigation around one persistent molecular viewer.

The user navigates by *category* (Structure, Ligands, Docking, Interactions,
Analysis), shown in the window chrome by
:class:`mds.gui.brand.CategoryBar`.  Internally the window still has three
*stages*, which decide which docks are on screen and how the viewer is shared;
several categories map onto one stage because they do the same thing to the
layout.  ``CATEGORY_STAGE`` is that mapping, and ``select`` still takes a stage,
so the layout save/restore and the docking steps are unchanged.
"""
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QLabel, QSplitter, QTabBar, QVBoxLayout, QWidget

STAGES = (
    ("1  Prepare", "Load a protein, prepare the receptor, and add ligands."),
    ("2  Dock", "Choose the binding site, review the box, and run docking."),
    ("3  Review", "Browse poses with a locked reference and inspect their analysis."),
)

#: Category index (see ``brand.CATEGORIES``) -> stage index (see ``STAGES``).
CATEGORY_STAGE = (0, 0, 1, 2, 2)

#: The category to show when a stage is reached some other way, such as by a
#: docking step or by restoring a saved layout.
STAGE_CATEGORY = (0, 2, 3)


class WorkspaceHost(QWidget):
    workspace_changed = Signal(int)

    def __init__(self, viewport, parent=None):
        super().__init__(parent)
        # The stage bar is the state machine, not the visible navigation: the
        # category strip in the window chrome drives it. Keeping it as a QTabBar
        # keeps stage selection, signals and index clamping in one place.
        self.tabs = QTabBar()
        self.tabs.setExpanding(False)
        self.tabs.setDocumentMode(True)
        self.tabs.setDrawBase(False)
        for title, _description in STAGES:
            self.tabs.addTab(title)
        self.tabs.hide()
        self.nav = None
        self.stage_title = QLabel()
        self.stage_title.setObjectName("workspaceStageTitle")
        self.stage_title.setStyleSheet("font-size: 15px; font-weight: 600;")
        self.stage_description = QLabel()
        self.stage_description.setObjectName("workspaceStageDescription")
        self.stage_description.setStyleSheet("color: palette(mid);")
        self.stage_description.setWordWrap(True)
        # The stage text is a band of its own, not two labels floating on the
        # viewer's background: without an edge of its own it reads as part of
        # whichever panel happens to sit next to it.
        self.stage_header = QWidget()
        self.stage_header.setObjectName("workspaceStageHeader")
        intro = QVBoxLayout(self.stage_header)
        intro.setContentsMargins(12, 7, 12, 7)
        intro.setSpacing(1)
        intro.addWidget(self.stage_title)
        intro.addWidget(self.stage_description)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.setObjectName('resultsWorkspaceSplit')
        self.splitter.setChildrenCollapsible(False)
        self.splitter.addWidget(viewport)
        self._results = None
        self._focus = False
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.stage_header)
        layout.addWidget(self.splitter, 1)
        self.tabs.currentChanged.connect(self._changed)
        self._update_stage_text(0)

    def set_nav(self, nav):
        """Give the host the visible navigation, so focus mode can hide it."""
        self.nav = nav
        self._update_visibility()

    def set_results(self, results):
        self._results = results
        self.splitter.insertWidget(0, results)
        self.splitter.setStretchFactor(0, 2)
        self.splitter.setStretchFactor(1, 3)
        self.splitter.setSizes([550, 850])
        results.hide()

    def _changed(self, index):
        self._update_stage_text(index)
        self._update_visibility()
        self.workspace_changed.emit(index)

    def _update_stage_text(self, index):
        title, description = STAGES[index]
        self.stage_title.setText(title)
        self.stage_description.setText(description)

    def _update_visibility(self):
        if self.nav is not None:
            self.nav.setVisible(not self._focus)
        self.stage_header.setVisible(not self._focus)
        if self._results is not None:
            self._results.setVisible(self.tabs.currentIndex() == 2 and not self._focus)

    def set_focus_mode(self, enabled):
        self._focus = enabled
        self._update_visibility()

    def select(self, index):
        """Select a *stage*. Use ``CATEGORY_STAGE`` to go from a category."""
        self.tabs.setCurrentIndex(index)
