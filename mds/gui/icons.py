"""Flat line icons drawn in the interface's own palette.

Qt's platform pixmaps (``QStyle.StandardPixmap``) are the Windows shell icons:
a yellow folder, a blue floppy disk.  They carry their own colours and their own
era, and beside the rest of the window they read as borrowed.  These are drawn
from the same vocabulary as everything else: a 16 unit grid, 1.5 unit strokes,
round joins, and the caller's colour.

Each entry is either an outline path (stroked) or a solid one (filled), because
a play triangle has to be solid to read as a play triangle.
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

#: name -> (path data, filled?)
_PATHS: dict[str, tuple[str, bool]] = {
    "new": ("M9 2H4v12h8V5zM9 2v3h3M8 7.5v4M6 9.5h4", False),
    "open": ("M2 13V3.5h4.5L8 5h5v2M2 13l2-6h10.5l-2 6z", False),
    "save": ("M2.5 2.5h9l2 2v9h-11zM5 2.5V6h5V2.5M5 13.5V9h6v4.5", False),
    "structure": ("M8 2.2v3.1M5.4 9.6 3.6 11M10.6 9.6l1.8 1.4M8 5.3 5.2 7.4v3.4"
                  "L8 12.9l2.8-2.1V7.4zM8 1a1.2 1.2 0 1 0 0 2.4A1.2 1.2 0 0 0 8 1z"
                  "M2.6 11a1.2 1.2 0 1 0 0 2.4 1.2 1.2 0 0 0 0-2.4z"
                  "M13.4 11a1.2 1.2 0 1 0 0 2.4 1.2 1.2 0 0 0 0-2.4z", False),
    "download": ("M8 2v7.5M5 6.8 8 9.8l3-3M2.8 11.5v2h10.4v-2", False),
    "box": ("M8 1.6 13.8 4.8v6.4L8 14.4 2.2 11.2V4.8zM2.2 4.8 8 8m0 0 5.8-3.2M8 8v6.4", False),
    "play": ("M4.4 2.4 13 8l-8.6 5.6z", True),
    "stop": ("M4 4h8v8H4z", True),
    "reset": ("M13.3 8A5.3 5.3 0 1 1 11.6 4.1M13.4 1.9v3.1h-3.1", False),
    "fullscreen": ("M2.6 6V2.6H6M10 2.6h3.4V6M13.4 10v3.4H10M6 13.4H2.6V10", False),
    "undo": ("M5.4 3 2.4 6l3 3M2.4 6H10a3.5 3.5 0 0 1 0 7H6", False),
    "redo": ("M10.6 3l3 3-3 3M13.6 6H6a3.5 3.5 0 0 0 0 7h4", False),
}


def _svg(name: str, colour: str) -> str:
    path, filled = _PATHS[name]
    paint = (f'fill="{colour}" stroke="none"' if filled else
             f'fill="none" stroke="{colour}" stroke-width="1.5" '
             'stroke-linecap="round" stroke-linejoin="round"')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16">'
            f'<path d="{path}" {paint}/></svg>')


def line_icon(name: str, colour: str, size: int = 16, ratio: float = 1.0) -> QIcon:
    """One icon in ``colour``. ``ratio`` is the device pixel ratio to draw for."""
    if name not in _PATHS:
        raise KeyError(f"Unknown icon: {name}")
    side = max(1, int(round(size * max(ratio, 1.0))))
    pixmap = QPixmap(side, side)
    pixmap.fill(Qt.GlobalColor.transparent)
    renderer = QSvgRenderer(_svg(name, colour).encode("utf-8"))
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    renderer.render(painter)
    painter.end()
    pixmap.setDevicePixelRatio(max(ratio, 1.0))
    return QIcon(pixmap)


def names() -> tuple[str, ...]:
    return tuple(_PATHS)
