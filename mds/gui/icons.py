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

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QIcon, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

#: name -> (path data, filled?)
_PATHS: dict[str, tuple[str, bool]] = {
    "new": ("M9 2H4v12h8V5zM9 2v3h3M8 7.5v4M6 9.5h4", False),
    "open": ("M2 13V3.5h4.5L8 5h5v2M2 13l2-6h10.5l-2 6z", False),
    "save": ("M2.5 2.5h9l2 2v9h-11zM5 2.5V6h5V2.5M5 13.5V9h6v4.5", False),
    "structure": ("M8 4.5v3M6.4 9.4 4.6 11M9.6 9.4l1.8 1.6"
                  "M8 2.3a2.2 2.2 0 1 0 0 4.4 2.2 2.2 0 0 0 0-4.4z"
                  "M3.5 10.8a2.2 2.2 0 1 0 0 4.4 2.2 2.2 0 0 0 0-4.4z"
                  "M12.5 10.8a2.2 2.2 0 1 0 0 4.4 2.2 2.2 0 0 0 0-4.4z", False),
    "download": ("M8 2v7.5M5 6.8 8 9.8l3-3M2.8 11.5v2h10.4v-2", False),
    "box": ("M8 1.6 13.8 4.8v6.4L8 14.4 2.2 11.2V4.8zM2.2 4.8 8 8m0 0 5.8-3.2M8 8v6.4", False),
    "play": ("M4.4 2.4 13 8l-8.6 5.6z", True),
    "stop": ("M4 4h8v8H4z", True),
    "reset": ("M13.3 8A5.3 5.3 0 1 1 11.6 4.1M13.4 1.9v3.1h-3.1", False),
    "fullscreen": ("M2.6 6V2.6H6M10 2.6h3.4V6M13.4 10v3.4H10M6 13.4H2.6V10", False),
    "undo": ("M5.4 3 2.4 6l3 3M2.4 6H10a3.5 3.5 0 0 1 0 7H6", False),
    # Drawn rather than written: the tick character U+2713 is not in every UI
    # font, so it is served by whatever fallback the system picks. That glyph is
    # thinner than the rest of the interface and sits off-centre in a round
    # badge, which against a saturated fill reads as grey and smudged.
    "tick": ("M3.6 8.4 6.6 11.4 12.4 5", False),
    # Dock title bar controls. Qt's own are the platform's, and with the icons
    # turned off entirely the buttons were drawn as empty ghosts: present, and
    # clickable, but all but invisible against the title bar.
    "close": ("M4.2 4.2 11.8 11.8M11.8 4.2 4.2 11.8", False),
    "undock": ("M3.2 6.4h6.4v6.4H3.2zM6.4 6.4V3.2h6.4v6.4h-3.2", False),
    "redo": ("M10.6 3l3 3-3 3M13.6 6H6a3.5 3.5 0 0 0 0 7h4", False),
}


#: Strokes heavier than the 1.5 unit default, for icons that have to hold their
#: own against a filled background rather than sit on the page.
_WEIGHTS = {"tick": 2.2, "close": 1.7}


def _svg(name: str, colour: str) -> str:
    path, filled = _PATHS[name]
    paint = (f'fill="{colour}" stroke="none"' if filled else
             f'fill="none" stroke="{colour}" stroke-width="{_WEIGHTS.get(name, 1.5)}" '
             'stroke-linecap="round" stroke-linejoin="round"')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 16 16">'
            f'<path d="{path}" {paint}/></svg>')


#: Sizes baked into every icon. A QIcon holding one 16 px bitmap is stretched by
#: the display's device pixel ratio, which is what makes icons look soft on a
#: scaled screen. Supplying the whole ladder lets Qt pick an exact match instead:
#: 16 at 200% asks for 32, and 32 is here.
_SIZES = (16, 20, 24, 28, 32, 40, 48, 64)


def _render(name: str, colour: str, side: int) -> QPixmap:
    pixmap = QPixmap(side, side)
    pixmap.fill(Qt.GlobalColor.transparent)
    renderer = QSvgRenderer(_svg(name, colour).encode("utf-8"))
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    renderer.render(painter)
    painter.end()
    return pixmap


def line_icon(name: str, colour: str, size: int = 16) -> QIcon:
    """One icon in ``colour``, drawn fresh at every size Qt is likely to ask for.

    ``size`` is the size the caller cares about; it is added to the ladder if it
    is not already on it, so an unusual toolbar size is still drawn exactly
    rather than scaled.
    """
    if name not in _PATHS:
        raise KeyError(f"Unknown icon: {name}")
    icon = QIcon()
    for side in sorted({*_SIZES, int(size), int(size) * 2}):
        if side > 0:
            icon.addPixmap(_render(name, colour, side))
    return icon


def glyph(name: str, colour: str, size: int, ratio: float = 1.0) -> QPixmap:
    """One icon as a pixmap laid out at ``size``, drawn at the display's own
    resolution.

    A pixmap handed to a QLabel without a device pixel ratio is stretched by the
    display's scale factor, so it is drawn at ``size * ratio`` real pixels and
    then told what that ratio is.
    """
    if name not in _PATHS:
        raise KeyError(f"Unknown icon: {name}")
    ratio = max(1.0, float(ratio))
    pixmap = _render(name, colour, max(1, round(size * ratio)))
    pixmap.setDevicePixelRatio(ratio)
    return pixmap


#: Ratios baked into a stylesheet image, so it stays sharp on a scaled display.
_IMAGE_RATIO = 3


def icon_image(name: str, colour: str) -> str:
    """Write an icon once and return the path a stylesheet can point at.

    Qt Style Sheets cannot draw a shape: properties such as
    ``titlebar-close-icon`` take an image and nothing else. The icons therefore
    live on disk beside the rest of the application's cache, one file per name
    and colour, rewritten only when missing.
    """
    from PySide6.QtCore import QStandardPaths

    root = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.CacheLocation)
    folder = Path(root or ".") / "icons"
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{name}-{colour.lstrip('#').lower()}.png"
    if not path.is_file():
        pixmap = _render(name, colour, 16 * _IMAGE_RATIO)
        pixmap.setDevicePixelRatio(_IMAGE_RATIO)
        if not pixmap.save(str(path)):
            return ""
    return path.as_posix()


def names() -> tuple[str, ...]:
    return tuple(_PATHS)
