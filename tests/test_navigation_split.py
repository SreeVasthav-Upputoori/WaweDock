"""Each navigation category must lead somewhere different.

Interactions and Analysis used to share a stage, so clicking between them moved
the highlight and changed nothing else on screen. These tests exist so that
cannot come back, and so the two screens keep their jobs separate: Interactions
inspects one pose, PoseLab ranks many against a reference.
"""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QTabWidget

from mds.gui.brand import CATEGORIES
from mds.gui.main_window import MainWindow
from mds.gui.workspaces import CATEGORY_STAGE, STAGES


@pytest.fixture
def window(qapp, settings):
    w = MainWindow(settings, use_viewer=False)
    yield w
    w.close()


def test_poselab_replaced_analysis_in_the_navigation():
    names = [name for name, _description in CATEGORIES]
    assert names == ["Structure", "Ligands", "Docking", "Interactions", "PoseLab"]


def test_interactions_and_poselab_do_not_share_a_stage():
    interactions = CATEGORY_STAGE[3]
    poselab = CATEGORY_STAGE[4]
    assert interactions != poselab
    assert poselab < len(STAGES)


def test_every_category_that_shares_a_stage_shares_a_screen(window):
    """Two categories may share a stage only if they really are the same screen."""
    stages = {}
    for index, (name, _description) in enumerate(CATEGORIES):
        stages.setdefault(CATEGORY_STAGE[index], []).append(name)
    # Structure and Ligands are both the modelling screen and differ only in the
    # docking step they open; every other category stands alone.
    assert stages[CATEGORY_STAGE[0]] == ["Structure", "Ligands"]
    for stage, names in stages.items():
        if stage != CATEGORY_STAGE[0]:
            assert len(names) == 1, f"stage {stage} is shared by {names}"


def test_clicking_a_category_changes_the_panel_beside_the_viewer(window):
    seen = {}
    for index in range(len(CATEGORIES)):
        window.category_bar.select(index)
        stage = window.workspace.tabs.currentIndex()
        visible = tuple(key for key, panel in window.workspace._side_panels.items()
                        if panel.isVisible())
        seen[CATEGORIES[index][0]] = (stage, visible)
    assert seen["Interactions"][0] == 2
    assert seen["PoseLab"][0] == 3
    assert seen["Interactions"] != seen["PoseLab"]


def test_no_tab_repeats_the_name_of_a_category(window):
    categories = {name.casefold() for name, _d in CATEGORIES}
    for panel in (window.results_panel, window.poselab_panel):
        for strip in panel.findChildren(QTabWidget):
            labels = [strip.tabText(i).casefold() for i in range(strip.count())]
            assert not categories & set(labels), f"{labels} repeats a category name"


def test_interactions_screen_offers_inspection_only(window):
    tabs = window.results_panel.analysis_tabs
    labels = [tabs.tabText(i) for i in range(tabs.count())]
    assert labels == ["Contacts", "2D Diagram", "Scores"]
    assert not hasattr(window.results_panel, "consistency_panel")
    assert not hasattr(window.results_panel, "pharmacophore_panel")


def test_poselab_owns_the_ranking_tools(window):
    tabs = window.poselab_panel.tabs
    labels = [tabs.tabText(i) for i in range(tabs.count())]
    assert labels == ["Pose consistency", "Pharmacophore", "Selected poses"]
    assert window.poselab_panel.consistency_panel is not None


def test_every_category_name_is_drawn_in_full(window, qapp):
    """The last category used to arrive clipped: "PoseLab" was drawn "Posel"."""
    from PySide6.QtGui import QFont, QFontMetrics

    window.resize(1280, 800)
    window.show()
    qapp.processEvents()
    bar = window.category_bar.tabs
    assert not bar.usesScrollButtons(), "scroll arrows steal the last tab's width"
    heavy = QFont(bar.font())
    heavy.setWeight(QFont.Weight.DemiBold)
    metrics = QFontMetrics(heavy)
    assert bar.width() >= bar.sizeHint().width()
    for index in range(bar.count()):
        text = bar.tabText(index)
        rect = bar.tabRect(index)
        assert rect.right() < bar.width(), f"{text} runs past the end of the strip"
        # Whatever padding the theme asks for, the heavier selected form has to
        # fit inside the box Qt measured for the lighter one.
        assert rect.width() >= metrics.horizontalAdvance(text), text
    window.close()
