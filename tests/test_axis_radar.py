"""The axis radar: what the consensus is made of, beside the consensus.

Two poses can share a consensus and disagree about every claim behind it. The
chart exists so that is visible, which means the one thing it must never do is
draw an axis that could not be measured as though it scored zero.
"""

from __future__ import annotations

import pytest

from conftest import review_screens

from mds.chem.pose_consistency import METHOD_WEIGHTS
from mds.gui.controller import Controller
from mds.gui.panels.axis_radar import AXIS_LABELS, AxisRadar
from mds.jobs import JobRunner
from mds.project import Project


class _Result:
    """Enough of a PoseConsistency for the chart and the detail pane."""

    def __init__(self, axes, label="pose A"):
        self.axes = axes
        self.label = label
        self.verdict = "Conserved"
        self.consensus = 0.8
        self.ifp_tanimoto = None
        self.missed_features = ()
        self.notes = ()


def _full(value=0.8):
    return {name: value for name in METHOD_WEIGHTS}


def test_every_axis_of_the_analysis_has_a_spoke():
    assert set(AXIS_LABELS) == set(METHOD_WEIGHTS), "a hidden axis is a hidden claim"


def test_it_shows_nothing_until_there_is_something_to_show(qapp):
    radar = AxisRadar()
    assert not radar.has_data()
    radar.set_result(_Result(_full()))
    assert radar.has_data()
    radar.clear()
    assert not radar.has_data()


def test_an_axis_that_could_not_be_measured_is_not_data(qapp):
    radar = AxisRadar()
    radar.set_result(_Result({name: None for name in METHOD_WEIGHTS}))
    assert not radar.has_data(), "all axes unmeasured means there is nothing to draw"


def test_it_paints_without_error_for_every_shape_of_result(qapp):
    """Including the awkward ones: all missing, some missing, out of range."""
    from PySide6.QtGui import QPixmap

    radar = AxisRadar()
    radar.resize(200, 170)
    cases = [
        _full(), _full(0.0), _full(1.0),
        {**_full(), "interactions": None},
        {**_full(), "interactions": None, "shape": None},
        {name: None for name in METHOD_WEIGHTS},
        {**_full(), "geometry": 1.9, "shape": -0.4},      # clamped, not crashed
        {},
    ]
    for axes in cases:
        radar.set_result(_Result(axes))
        pixmap = QPixmap(radar.size())
        pixmap.fill()
        radar.render(pixmap)


def test_a_result_without_axes_at_all_is_handled(qapp):
    """Older results, and anything that is not a consistency result."""
    radar = AxisRadar()
    radar.set_result(object())
    assert not radar.has_data()


def test_the_consistency_panel_shows_the_radar_only_with_a_selected_pose(qapp, tmp_path):
    controller = Controller(JobRunner())
    controller.set_project(Project.create(tmp_path / "project"))
    screens = review_screens(controller)
    tab = screens.poselab.consistency_panel
    assert not tab.radar.isVisibleTo(tab)
    tab._show_detail(_Result(_full()))
    assert tab.radar.isVisibleTo(tab)
    tab.clear()
    assert not tab.radar.isVisibleTo(tab)
    screens.poselab.close()
    screens.close()
