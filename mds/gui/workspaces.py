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
    ("3  Review", "Pick a pose and look at the contacts it makes with the receptor."),
    ("PoseLab", "Measure docked compounds against a reference binding mode and rank them."),
)

#: Category index (see ``brand.CATEGORIES``) -> stage index (see ``STAGES``).
#: Every category that has a screen of its own gets a stage of its own. Two
#: categories sharing a stage means clicking between them changes nothing on
#: screen, which is how Interactions and Analysis came to be the same page.
CATEGORY_STAGE = (0, 0, 1, 2, 3)

#: The category to show when a stage is reached some other way, such as by a
#: docking step or by restoring a saved layout.
STAGE_CATEGORY = (0, 2, 3, 4)

#: Stages whose panel wants the whole window, so the modelling docks step
#: aside while they are shown and are put back afterwards.
FULL_WIDTH_STAGES = (2, 3)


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
        #: stage index -> the panel shown beside the viewer on that stage. A
        #: stage with no entry here shows the viewer and the docks alone.
        self._side_panels: dict[int, QWidget] = {}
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

    def set_side_panel(self, stage, panel):
        """Put ``panel`` beside the viewer, shown only while ``stage`` is current."""
        self._side_panels[stage] = panel
        self.splitter.insertWidget(0, panel)
        panel.hide()
        for index in range(self.splitter.count() - 1):
            self.splitter.setStretchFactor(index, 2)
        self.splitter.setStretchFactor(self.splitter.count() - 1, 3)
        self._repair_split()

    def _repair_split(self):
        """Give the viewer width back when the split has collapsed it to nothing.

        Every side panel is inserted in front of the viewer, so a fixed two-number
        size list stops meaning (panel, viewer) the moment there is a second panel:
        it then describes the two panels and leaves the viewer at zero width. That
        is how the 3D view vanished from the Review and PoseLab stages. Only a
        collapsed widget is corrected, so a split the user has dragged is left as
        they left it.
        """
        count = self.splitter.count()
        if count < 2:
            return
        sizes = self.splitter.sizes()
        viewer = count - 1
        panels = [i for i in range(viewer) if self.splitter.widget(i).isVisible()]
        if sizes[viewer] > 0 and all(sizes[i] > 0 for i in panels):
            return
        total = sum(sizes) or self.splitter.width() or 1400
        width = int(total * 0.42)
        self.splitter.setSizes([width if i in panels else 0 for i in range(viewer)]
                               + [max(total - width * len(panels), 1)])

    @property
    def _results(self):
        """The stage 2 panel, kept for callers that still ask for it by name."""
        return self._side_panels.get(2)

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
        stage = self.tabs.currentIndex()
        for index, panel in self._side_panels.items():
            panel.setVisible(stage == index and not self._focus)
        self._repair_split()

    def set_focus_mode(self, enabled):
        self._focus = enabled
        self._update_visibility()

    def select(self, index):
        """Select a *stage*. Use ``CATEGORY_STAGE`` to go from a category."""
        self.tabs.setCurrentIndex(index)
