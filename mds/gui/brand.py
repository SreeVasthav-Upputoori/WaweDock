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
from PySide6.QtGui import QFont, QFontMetrics, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (QApplication, QDockWidget, QFrame, QHBoxLayout, QLabel,
                               QPushButton, QScrollArea, QSizePolicy, QTabBar, QToolButton,
                               QVBoxLayout, QWidget)

from mds.core.paths import assets_dir

#: The mark's edge in logical pixels.
MARK = 20

#: Task categories, in the order a docking study is actually carried out.
CATEGORIES = (
    ("Structure", "Load a protein, inspect it, and clean it up."),
    ("Ligands", "Bring in ligands, draw them, and prepare them for docking."),
    ("Docking", "Set the binding site, choose search settings, and run docking."),
    ("Interactions", "Look at one pose at a time and the contacts it makes."),
    ("PoseLab", "Rank docked compounds by how well they reproduce a reference binding mode."),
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


class DockTitleBar(QWidget):
    """The title row of a dock panel, drawn here rather than by the platform.

    A floating ``QDockWidget`` on Windows is given the platform's own title bar,
    and no stylesheet rule reaches it. That was established by setting the bar
    magenta and watching it stay grey, so the faint grey-on-grey close control a
    floating panel carried was Windows' own and could not be restyled. On a
    panel floating over the workspace it was almost invisible, which made the
    panel look stuck there.

    Owning the row fixes that, and it also makes a panel look the same whether
    it is docked or floating.

    Mouse presses on the empty part of the row are deliberately left unhandled,
    so they travel on to the ``QDockWidget`` and dragging a panel by its title
    keeps working, re-docking included.
    """

    def __init__(self, dock) -> None:
        super().__init__(dock)
        self.setObjectName("dockTitleBar")
        self.dock = dock
        self.label = QLabel(dock.windowTitle())
        self.label.setObjectName("dockTitleText")
        self.float_button = self._button("undock", self._toggle_floating)
        self.close_button = self._button("close", dock.close)
        self.close_button.setObjectName("dockTitleClose")
        row = QHBoxLayout(self)
        row.setContentsMargins(10, 4, 5, 4)
        row.setSpacing(2)
        row.addWidget(self.label, 1, Qt.AlignmentFlag.AlignVCenter)
        row.addWidget(self.float_button, 0, Qt.AlignmentFlag.AlignVCenter)
        row.addWidget(self.close_button, 0, Qt.AlignmentFlag.AlignVCenter)
        dock.windowTitleChanged.connect(self.label.setText)
        dock.topLevelChanged.connect(lambda _on: self.refresh())
        dock.featuresChanged.connect(lambda _f: self.refresh())
        self.refresh()

    def _button(self, icon: str, slot) -> QToolButton:
        button = QToolButton(self)
        button.setObjectName("dockTitleButton")
        button.setAutoRaise(True)
        button.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        button.setIconSize(QSize(12, 12))
        button.setProperty("dockIcon", icon)
        button.clicked.connect(slot)
        return button

    def _toggle_floating(self) -> None:
        self.dock.setFloating(not self.dock.isFloating())

    def refresh(self) -> None:
        """Match the buttons to what the panel currently allows and is doing."""
        from mds.gui.icons import line_icon
        from mds.gui.theme import Theme, tokens_for

        app = QApplication.instance()
        theme = Theme(app.property("wawedockTheme") or Theme.LIGHT.value) if app else Theme.LIGHT
        colour = tokens_for(theme).ink_2
        features = self.dock.features()
        self.close_button.setVisible(bool(features & QDockWidget.DockWidgetFeature.DockWidgetClosable))
        self.float_button.setVisible(bool(features & QDockWidget.DockWidgetFeature.DockWidgetFloatable))
        floating = self.dock.isFloating()
        self.float_button.setToolTip("Dock this panel" if floating else "Float this panel")
        self.close_button.setToolTip("Close this panel (reopen from View > Panels)")
        for button in (self.float_button, self.close_button):
            button.setIcon(line_icon(str(button.property("dockIcon")), colour, 12))
        self.label.setText(self.dock.windowTitle())


class _CategoryTabBar(QTabBar):
    """Category tabs that keep one width whether or not they are selected.

    The selected category is drawn in a heavier weight, but Qt measures a tab in
    the weight it has while unselected, so a name whose heavier form is wider
    than its measured box is drawn clipped: "PoseLab" lost its last two letters
    for want of a single pixel. Reserving the heavier width for every tab fixes
    that, and as a side effect the strip stops shifting sideways as the
    selection moves from one category to the next.
    """

    def tabSizeHint(self, index: int):  # noqa: N802 - Qt's name
        size = super().tabSizeHint(index)
        text = self.tabText(index)
        heavy = QFont(self.font())
        heavy.setWeight(QFont.Weight.DemiBold)
        grown = QFontMetrics(heavy).horizontalAdvance(text) - \
            QFontMetrics(self.font()).horizontalAdvance(text)
        size.setWidth(size.width() + max(0, grown) + 2)
        return size


class CategoryBar(QFrame):
    """The strip of task categories under the menu bar."""

    category_changed = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("categoryBar")
        self.tabs = _CategoryTabBar()
        self.tabs.setExpanding(False)
        # Off, or Qt keeps room at the right edge for scroll arrows it never
        # needs here and draws the last category clipped: "PoseLab" arrived as
        # "Posel". The strip is laid out at its own size hint, so every category
        # always fits and there is nothing to scroll to.
        self.tabs.setUsesScrollButtons(False)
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
