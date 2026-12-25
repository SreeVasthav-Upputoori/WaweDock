"""A five-spoke radar: what went into a pose's consensus, beside the consensus itself.

Why a picture here
------------------
The consensus is one number standing in for five different claims, and two poses
with the same consensus can disagree completely about which claims they are
making. A pose that keeps the shape but loses every hydrogen bond, and one that
makes the contacts from the wrong place, both score around the middle. The
shape of the polygon says which is which at a glance, where twelve table columns
do not.

Axes that could not be computed are drawn as a gap rather than as zero, because
"not measured" and "measured as nothing" are different findings and the
consensus already excludes the former.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetrics, QPainter, QPainterPath, QPen, QPolygonF
from PySide6.QtWidgets import QSizePolicy, QWidget

from mds.chem.pose_consistency import METHOD_WEIGHTS

#: Short names for the spokes, in the order they are drawn. The keys are the
#: axis names the analysis uses; the text is what fits beside a small chart.
AXIS_LABELS = {
    "geometry": "Geometry",
    "interactions": "Contacts",
    "features": "Features",
    "shape": "Shape",
    "orientation": "Orientation",
}

_RINGS = 4


class AxisRadar(QWidget):
    """Draws one pose's axis scores, each on its own 0 to 1 spoke."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._axes: dict[str, float | None] = {}
        self._label = ""
        self._brand = QColor("#064DFF")
        self._ink = QColor("#171717")
        self._rule = QColor("#D8DCE3")
        self.setMinimumSize(170, 150)
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        self.setToolTip("Each spoke is one axis of the comparison, on its own 0 to 1 scale. "
                        "A spoke with no point on it could not be measured.")

    def _refresh_colours(self) -> None:
        """Follow the current theme, read the same way the dock title bars read it."""
        from PySide6.QtWidgets import QApplication
        from mds.gui.theme import Theme, tokens_for

        app = QApplication.instance()
        if app is None:
            return
        try:
            theme = Theme(app.property("wawedockTheme") or Theme.LIGHT.value)
        except ValueError:
            theme = Theme.LIGHT
        tokens = tokens_for(theme)
        self._brand = QColor(tokens.brand)
        self._ink = QColor(tokens.ink_2)
        self._rule = QColor(tokens.rule)

    def set_result(self, result) -> None:
        """Show one :class:`PoseConsistency`, or clear with ``None``."""
        self._axes = dict(getattr(result, "axes", {}) or {}) if result is not None else {}
        self._label = getattr(result, "label", "") if result is not None else ""
        self.update()

    def clear(self) -> None:
        self.set_result(None)

    def has_data(self) -> bool:
        return any(value is not None for value in self._axes.values())

    # ------------------------------------------------------------------ drawing
    def _geometry(self) -> tuple[QPointF, float, list[str]]:
        names = [name for name in METHOD_WEIGHTS if name in AXIS_LABELS]
        metrics = QFontMetrics(self.font())
        margin = max(metrics.horizontalAdvance(text) for text in AXIS_LABELS.values()) / 2 + 6
        centre = QPointF(self.width() / 2, self.height() / 2 + 2)
        radius = max(18.0, min(self.width() / 2 - margin,
                               self.height() / 2 - metrics.height() - 6))
        return centre, radius, names

    def _point(self, centre: QPointF, radius: float, index: int, count: int,
               value: float) -> QPointF:
        angle = -math.pi / 2 + 2 * math.pi * index / count
        return QPointF(centre.x() + radius * value * math.cos(angle),
                       centre.y() + radius * value * math.sin(angle))

    def paintEvent(self, event) -> None:  # noqa: N802 - Qt's name
        self._refresh_colours()
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        centre, radius, names = self._geometry()
        count = len(names)
        if count < 3:
            painter.end()
            return

        # The web: rings and spokes, faint enough to read values against.
        painter.setPen(QPen(self._rule, 1))
        for ring in range(1, _RINGS + 1):
            web = QPolygonF([self._point(centre, radius, i, count, ring / _RINGS)
                             for i in range(count)])
            painter.drawPolygon(web)
        for index in range(count):
            painter.drawLine(centre, self._point(centre, radius, index, count, 1.0))

        # The labels, placed outside their spoke and kept inside the widget.
        small = QFont(self.font())
        small.setPointSizeF(max(6.5, self.font().pointSizeF() - 1.5))
        painter.setFont(small)
        painter.setPen(QPen(self._ink, 1))
        metrics = QFontMetrics(small)
        for index, name in enumerate(names):
            text = AXIS_LABELS[name]
            anchor = self._point(centre, radius + 2, index, count, 1.0)
            rect = QRectF(anchor.x() - metrics.horizontalAdvance(text) / 2 - 2,
                          anchor.y() - metrics.height() / 2,
                          metrics.horizontalAdvance(text) + 4, metrics.height())
            rect.moveLeft(min(max(0.0, rect.left()), self.width() - rect.width()))
            rect.moveTop(min(max(0.0, rect.top()), self.height() - rect.height()))
            painter.drawText(rect, Qt.AlignmentFlag.AlignCenter, text)

        if not self.has_data():
            painter.end()
            return

        # The pose itself. A missing axis breaks the outline rather than being
        # drawn at zero, so an unmeasured axis never reads as a failed one.
        fill = QColor(self._brand)
        fill.setAlpha(55)
        complete = all(self._axes.get(name) is not None for name in names)
        # Start just after a gap, so the measured axes form one unbroken run
        # round the chart instead of leaving the first one stranded on its own.
        start = 0
        if not complete:
            missing = next(i for i, name in enumerate(names) if self._axes.get(name) is None)
            start = (missing + 1) % count
        path, started = QPainterPath(), False
        for step in range(count):
            index = (start + step) % count
            value = self._axes.get(names[index])
            if value is None:
                started = False
                continue
            point = self._point(centre, radius, index, count, max(0.0, min(1.0, float(value))))
            if started:
                path.lineTo(point)
            else:
                path.moveTo(point)
                started = True
        if complete:
            path.closeSubpath()
            painter.setBrush(fill)
        else:
            painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.setPen(QPen(self._brand, 2))
        painter.drawPath(path)

        painter.setBrush(self._brand)
        painter.setPen(Qt.PenStyle.NoPen)
        for index, name in enumerate(names):
            value = self._axes.get(name)
            if value is None:
                continue
            point = self._point(centre, radius, index, count,
                                max(0.0, min(1.0, float(value))))
            painter.drawEllipse(point, 2.6, 2.6)
        painter.end()
