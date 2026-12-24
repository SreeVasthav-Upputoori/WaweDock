"""Shared behaviour for the fields a user sets a value in.

A spin box or a combo box under the pointer swallows the wheel and counts up or
down with it, so scrolling a panel quietly edits whatever it passes over.  In a
docking panel that means a padding, a box centre or a search method changing
without the user seeing it happen, and a run carried out on numbers nobody
chose.  The guard here takes the wheel away from those widgets and gives it to
the panel they sit in, which is what the user was asking for by scrolling.
"""

from __future__ import annotations

from PySide6.QtCore import QEvent, QObject, QPointF
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import (QAbstractScrollArea, QAbstractSpinBox, QApplication, QComboBox,
                               QWidget)

#: The widgets that must not answer the wheel. All of them hold one value the
#: user chose, and all of them sit inside scrolling panels.
VALUE_WIDGETS = (QAbstractSpinBox, QComboBox)


def _value_widget(widget: QWidget | None) -> QWidget | None:
    """The value widget ``widget`` belongs to, if any.

    The wheel arrives at whatever is under the pointer, which for a spin box is
    usually the line edit inside it rather than the box itself.
    """
    while widget is not None:
        if isinstance(widget, VALUE_WIDGETS):
            return widget
        widget = widget.parentWidget()
    return None


def _scroll_area(widget: QWidget) -> QAbstractScrollArea | None:
    parent = widget.parentWidget()
    while parent is not None:
        if isinstance(parent, QAbstractScrollArea):
            return parent
        parent = parent.parentWidget()
    return None


class WheelGuard(QObject):
    """Gives the wheel to the panel rather than to the value under the pointer."""

    def eventFilter(self, watched, event) -> bool:  # noqa: N802 - Qt's name
        if event.type() is not QEvent.Type.Wheel or not isinstance(watched, QWidget):
            return False
        target = _value_widget(watched)
        # A widget can opt back in with a wheelEdits property, for the rare
        # place where turning the wheel is the point rather than an accident.
        if target is None or target.property("wheelEdits") is True:
            return False
        if isinstance(target, QComboBox) and target.view().isVisible():
            return False                      # the open list scrolls as it should
        area = _scroll_area(target)
        if area is not None:
            viewport = area.viewport()
            QApplication.sendEvent(viewport, QWheelEvent(
                QPointF(viewport.mapFromGlobal(event.globalPosition().toPoint())),
                event.globalPosition(), event.pixelDelta(), event.angleDelta(),
                event.buttons(), event.modifiers(), event.phase(), event.inverted()))
        return True


_guard: WheelGuard | None = None


def install_wheel_guard(app: QApplication) -> WheelGuard:
    """Install the guard once for the whole application."""
    global _guard
    if _guard is None:
        _guard = WheelGuard()
        app.installEventFilter(_guard)
    return _guard
