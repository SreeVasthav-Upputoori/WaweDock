"""The fields a user sets a value in.

A wheel that edits the box it scrolls past changes a number nobody chose, and
the run goes ahead on it.
"""

from __future__ import annotations

import pytest
from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import (QApplication, QComboBox, QDoubleSpinBox, QScrollArea, QSpinBox,
                               QVBoxLayout, QWidget)

from mds.gui.inputs import install_wheel_guard


def wheel(widget, steps=1):
    """A wheel event aimed at the middle of ``widget``."""
    centre = widget.rect().center()
    return QWheelEvent(QPointF(centre), QPointF(widget.mapToGlobal(centre)),
                       QPoint(0, 0), QPoint(0, 120 * steps),
                       Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier,
                       Qt.ScrollPhase.NoScrollPhase, False)


@pytest.fixture
def panel(qapp):
    """A scrolling panel holding the kinds of field the docking panel uses."""
    install_wheel_guard(qapp)
    area = QScrollArea()
    body = QWidget()
    column = QVBoxLayout(body)
    fields = {"double": QDoubleSpinBox(), "int": QSpinBox(), "combo": QComboBox()}
    fields["double"].setRange(0, 100)
    fields["double"].setValue(7.5)
    fields["int"].setRange(0, 100)
    fields["int"].setValue(20)
    fields["combo"].addItems(["Co-crystal ligand", "Residues", "Whole protein"])
    fields["combo"].setCurrentIndex(1)
    for field in fields.values():
        column.addWidget(field)
    for n in range(40):                       # enough body to make the panel scroll
        column.addWidget(QWidget())
    area.setWidget(body)
    area.setWidgetResizable(True)
    area.resize(300, 200)
    area.show()
    QApplication.processEvents()
    yield area, fields
    area.close()


@pytest.mark.parametrize("name", ["double", "int", "combo"])
def test_the_wheel_does_not_change_a_value_it_only_passes_over(panel, name):
    _area, fields = panel
    field = fields[name]
    before = field.currentIndex() if isinstance(field, QComboBox) else field.value()
    for steps in (1, -1, 3):
        QApplication.sendEvent(field, wheel(field, steps))
    QApplication.processEvents()
    after = field.currentIndex() if isinstance(field, QComboBox) else field.value()
    assert after == before, f"the wheel edited the {name} field it scrolled past"


def test_the_wheel_scrolls_the_panel_the_field_sits_in(panel):
    area, fields = panel
    bar = area.verticalScrollBar()
    assert bar.maximum() > bar.minimum(), "the panel must have somewhere to scroll"
    bar.setValue(bar.minimum() + 30)
    QApplication.processEvents()
    start = bar.value()
    QApplication.sendEvent(fields["double"], wheel(fields["double"], -1))
    QApplication.processEvents()
    assert bar.value() != start, "scrolling over a field must still scroll the panel"


def test_the_guard_takes_only_the_wheel(panel):
    # Typing, the arrow buttons and the keyboard all still set the value: the
    # guard removes one way of changing it by accident, not every way on purpose.
    _area, fields = panel
    field = fields["double"]
    field.setValue(12.5)
    assert field.value() == 12.5
    step = field.singleStep()
    field.stepBy(1)
    assert field.value() == pytest.approx(12.5 + step)
    field.stepBy(-1)
    assert field.value() == pytest.approx(12.5)


def test_a_field_may_ask_to_keep_the_wheel(panel):
    _area, fields = panel
    field = fields["int"]
    field.setProperty("wheelEdits", True)
    before = field.value()
    QApplication.sendEvent(field, wheel(field, 1))
    QApplication.processEvents()
    assert field.value() != before, "a field that opts in must still answer the wheel"
