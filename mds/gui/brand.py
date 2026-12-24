"""Shell widgets that carry the WaweDock identity.

The window is laid out the way a modelling suite is: an identity band that also
carries the menus, a strip of task categories, a toolbar, then the working area.
Selecting a category swaps which tool groups the left dock offers, so the dock
always shows the work for the stage the user is in rather than every panel at
once.

Colour is applied in :mod:`mds.gui.theme`; nothing here hard-codes a value apart
from the logo mark, which is the logo.
"""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (QApplication, QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea,
                               QSizePolicy, QTabBar, QVBoxLayout, QWidget)

from mds.core.paths import assets_dir

#: The mark's edge in logical pixels.
MARK = 20

#: Task categories, in the order a docking study is actually carried out.
CATEGORIES = (
    ("Structure", "Load a protein, inspect it, and clean it up."),
    ("Ligands", "Bring in ligands, draw them, and prepare them for docking."),
    ("Docking", "Set the binding site, choose search settings, and run docking."),
    ("Interactions", "Review poses and the contacts they make with the receptor."),
    ("Analysis", "Compare runs, score distributions and descriptors."),
)


def screen_ratio(widget: QWidget | None = None) -> float:
    """How many device pixels the display puts in one logical pixel.

    Anything drawn at the logical size and handed to Qt as if it were a plain
    image gets stretched by this factor on a scaled display, which is what
    makes a mark or a splash look soft. Drawing at ``size * ratio`` and
    declaring the ratio is what keeps it crisp.
    """
    screen = None
    if widget is not None and widget.window().windowHandle() is not None:
        screen = widget.window().windowHandle().screen()
    if screen is None:
        app = QApplication.instance()
        screen = app.primaryScreen() if app is not None else None
    return max(1.0, screen.devicePixelRatio() if screen is not None else 1.0)


def logo_pixmap(size: int = 20, ratio: float | None = None) -> QPixmap:
    """The binding-pocket mark, white-on-transparent for the ink band.

    Drawn at the display's own resolution, then told what that resolution is,
    so Qt lays it out at ``size`` logical pixels instead of scaling a
    ``size``-pixel image up to fill them.
    """
    if ratio is None:
        ratio = screen_ratio()
    ratio = max(1.0, float(ratio))
    side = max(1, round(size * ratio))
    pixmap = QPixmap(side, side)
    pixmap.fill(Qt.GlobalColor.transparent)
    svg = assets_dir() / "wawedock.svg"
    if svg.is_file():
        renderer = QSvgRenderer(str(svg))
        if renderer.isValid():
            painter = QPainter(pixmap)
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            renderer.render(painter)
            painter.end()
    pixmap.setDevicePixelRatio(ratio)
    return pixmap


class BrandHeader(QFrame):
    """The ink band at the top of the window.

    It carries the mark, the app name, the menu bar and the open project.  The
    menus sit here rather than on a bar of their own so the window spends one
    row on commands instead of two: the only other horizontal strip is the
    category bar, which navigates rather than commands.
    """

    def __init__(self, app_name: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("brandHeader")
        self.setFixedHeight(38)
        self.mark = QLabel()
        self.mark.setFixedSize(QSize(MARK, MARK))
        self.refresh_mark()
        self.title = QLabel(app_name)
        self.title.setObjectName("brandTitle")
        self.project = QLabel()
        self.project.setObjectName("brandProject")
        self.project.setTextFormat(Qt.TextFormat.PlainText)
        self.divider = QFrame()
        self.divider.setObjectName("brandDivider")
        self.divider.setFixedWidth(1)
        self.divider.hide()                      # shown once the menus arrive
        self.row = QHBoxLayout(self)
        self.row.setContentsMargins(16, 0, 16, 0)
        self.row.setSpacing(12)
        middle = Qt.AlignmentFlag.AlignVCenter
        self.row.addWidget(self.mark, 0, middle)
        self.row.addWidget(self.title, 0, middle)
        self.row.addWidget(self.divider, 0, middle)
        self.row.addStretch(1)
        self.row.addWidget(self.project, 0, middle)

    def set_menu_bar(self, bar: QWidget) -> None:
        """Place the menu bar in the band, just right of the app name.

        It is centred rather than stretched: a menu bar given the band's full
        height lays its items out along the top edge, which leaves them
        floating above the mark and the app name instead of on their line.
        """
        self.divider.setFixedHeight(18)
        self.divider.show()
        self.row.insertWidget(3, bar, 0, Qt.AlignmentFlag.AlignVCenter)

    def refresh_mark(self) -> None:
        """Redraw the mark for the display the band is actually on.

        Called again when the window moves between screens: a mark drawn for a
        1x display and then shown on a 2x one is the blur this avoids.
        """
        self.mark.setPixmap(logo_pixmap(MARK, screen_ratio(self)))

    def set_project(self, name: str) -> None:
        self.project.setText(name or "No project")


class CategoryBar(QFrame):
    """The strip of task categories under the menu bar."""

    category_changed = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("categoryBar")
        self.tabs = QTabBar()
        self.tabs.setExpanding(False)
        self.tabs.setDocumentMode(True)
        self.tabs.setDrawBase(False)
        self.tabs.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        for title, description in CATEGORIES:
            index = self.tabs.addTab(title)
            self.tabs.setTabToolTip(index, description)
        row = QHBoxLayout(self)
        row.setContentsMargins(6, 0, 6, 0)
        row.setSpacing(0)
        row.addWidget(self.tabs)
        row.addStretch(1)
        self.tabs.currentChanged.connect(self.category_changed)

    def current(self) -> int:
        return self.tabs.currentIndex()

    def select(self, index: int) -> None:
        if 0 <= index < self.tabs.count():
            self.tabs.setCurrentIndex(index)


class ToolGroup(QWidget):
    """One collapsible group in the tool dock: a header button over a body."""

    toggled_open = Signal(bool)

    def __init__(self, title: str, body: QWidget, *, open_: bool = False,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._title = title
        self.header = QPushButton(title)
        self.header.setObjectName("toolGroup")
        self.header.setCheckable(True)
        self.header.setFlat(True)
        self.header.setCursor(Qt.CursorShape.PointingHandCursor)
        self.header.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.body = body
        self.body.setObjectName("toolGroupBody")
        column = QVBoxLayout(self)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        column.addWidget(self.header)
        column.addWidget(self.body)
        self.header.toggled.connect(self._apply)
        self.header.setChecked(open_)
        self._apply(open_)

    def _apply(self, open_: bool) -> None:
        self.body.setVisible(open_)
        # The caret reads as a state, so it has to agree with the body.
        self.header.setText(("\u25be  " if open_ else "\u25b8  ") + self._title)
        self.toggled_open.emit(open_)

    def title_text(self) -> str:
        return self._title

    def set_open(self, open_: bool) -> None:
        self.header.setChecked(open_)

    def is_open(self) -> bool:
        return self.header.isChecked()


class ToolDock(QScrollArea):
    """A scrolling column of :class:`ToolGroup` widgets for one category."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._host = QWidget()
        self._host.setObjectName("toolGroupBody")
        self._column = QVBoxLayout(self._host)
        self._column.setContentsMargins(0, 0, 0, 0)
        self._column.setSpacing(0)
        self._column.addStretch(1)
        self.setWidget(self._host)
        self.groups: list[ToolGroup] = []

    def add_group(self, group: ToolGroup) -> ToolGroup:
        self._column.insertWidget(self._column.count() - 1, group)
        self.groups.append(group)
        return group

    def open_only(self, title: str) -> None:
        """Open the named group and close the others, so the dock stays short."""
        for group in self.groups:
            group.set_open(group.title_text() == title)
