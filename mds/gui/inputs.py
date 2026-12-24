"""Shared behaviour for the fields a user sets a value in.

A spin box or a combo box under the pointer swallows the wheel and counts up or
down with it, so scrolling a panel quietly edits whatever it passes over.  In a
docking panel that means a padding, a box centre or a search method changing
without the user seeing it happen, and a run carried out on numbers nobody
chose.  The guard here takes the wheel away from those widgets and gives it to
the panel they sit in, which is what the user was asking for by scrolling.

The arrows are the other half: once a stylesheet touches a spin box, Qt stops
drawing the platform's own step arrows and leaves a mark the size of a dot.  Qt
Style Sheets have no way to draw a triangle, so the arrows are drawn here and
cached as images for the stylesheet to point at.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QEvent, QObject, QPointF, QStandardPaths, Qt
from PySide6.QtGui import QColor, QPainter, QPixmap, QPolygonF, QWheelEvent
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


# --------------------------------------------------------------------- arrows
#: Side of a step arrow in logical pixels, and the sizes Qt may ask for.
ARROW = 14
_RATIOS = (1, 2, 3)


def _draw_arrow(up: bool, colour: str, ratio: int) -> QPixmap:
    side = ARROW * ratio
    pixmap = QPixmap(side, side)
    pixmap.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setBrush(QColor(colour))
    painter.setPen(Qt.PenStyle.NoPen)
    # A triangle a little wider than it is tall reads as a direction at this
    # size; an equilateral one looks like a dot again.
    points = ((3.2, 8.8), (10.8, 8.8), (7.0, 4.8)) if up else \
             ((3.2, 5.2), (10.8, 5.2), (7.0, 9.2))
    painter.drawPolygon(QPolygonF([QPointF(x * ratio, y * ratio) for x, y in points]))
    painter.end()
    return pixmap


def arrow_image(up: bool, colour: str) -> str:
    """Write the step arrow once and return the path a stylesheet can use.

    Qt Style Sheets can only point an arrow at an image, so the arrows live on
    disk beside the rest of the application's cache, one file per direction and
    colour. They are rewritten only when they are missing.
    """
    root = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.CacheLocation)
    folder = Path(root or ".") / "arrows"
    folder.mkdir(parents=True, exist_ok=True)
    name = f"{'up' if up else 'down'}-{colour.lstrip('#').lower()}.png"
    path = folder / name
    if not path.is_file():
        # One file carrying every ratio Qt may ask for, so the arrow stays sharp
        # on a high-resolution display.
        image = _draw_arrow(up, colour, max(_RATIOS))
        image.setDevicePixelRatio(max(_RATIOS))
        if not image.save(str(path)):
            return ""
    return path.as_posix()
