"""Light and dark application themes built on the WaweDock identity.

The palette is the logo's: electric blue ``#064DFF``, ink ``#171717`` and white
(see ``tools/make_logo.py`` and ``mds/assets/wawedock.svg``).  Ink carries the
window chrome; the blue is reserved for what the user can act on, so a blue
element in the interface always means "this does something" or "this is
selected".  That keeps blue free to mean *site box* and *nitrogen* in the 3D
viewer without the chrome competing with it.

Uses Qt's *Fusion* style with an explicit ``QPalette`` so both themes look
identical on every Windows version, independent of the OS colour scheme.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import QApplication

from mds.gui.inputs import ARROW, arrow_image, install_wheel_guard


class Theme(str, Enum):
    LIGHT = "light"
    DARK = "dark"


#: The logo's blue. Never dimmed: it is the one saturated colour in the app.
BRAND = "#064DFF"
#: The wordmark's ink, used for window chrome and body text.
INK = "#171717"


@dataclass(frozen=True)
class Tokens:
    """Every colour the stylesheet uses, named by role rather than by value."""

    brand: str            # actions, selection, focus
    brand_deep: str       # the pressed/hover state of brand
    brand_tint: str       # a wash of brand behind a hovered or open control
    chrome: str           # the identity band at the top of the window
    chrome_fg: str
    chrome_dim: str       # secondary text on the chrome band
    paper: str            # panel and field backgrounds
    surface: str          # dock titles, table headers, status bar
    ink: str              # body text
    ink_2: str            # secondary text
    ink_3: str            # labels, units, disabled
    rule: str             # borders
    rule_soft: str        # table row separators
    row_sel: str          # selected table row
    ok: str
    warn: str
    bad: str


LIGHT = Tokens(
    brand=BRAND, brand_deep="#0A3BB8", brand_tint="#E8EEFF",
    chrome=INK, chrome_fg="#FFFFFF", chrome_dim="#A3A6AD",
    paper="#FFFFFF", surface="#F6F7FA",
    ink=INK, ink_2="#4A4C52", ink_3="#73767E",
    rule="#DCDFE6", rule_soft="#EBEDF2", row_sel="#F4F4F5",
    ok="#128A4E", warn="#B26A00", bad="#C62828",
)

# The brand blue is too dark to read on a near-black panel, so dark mode keeps
# the same hue and lifts its lightness. Everything else is a considered value,
# not an inversion of the light palette.
DARK = Tokens(
    brand="#5B8CFF", brand_deep="#7BA4FF", brand_tint="#1B2744",
    chrome="#0E0E0F", chrome_fg="#FFFFFF", chrome_dim="#8B8E96",
    paper="#1C1D20", surface="#232428",
    ink="#E8E9EC", ink_2="#B0B2B9", ink_3="#83868E",
    rule="#34363C", rule_soft="#2A2C31", row_sel="#2A2C31",
    ok="#4CC98A", warn="#E0A33F", bad="#FF6B6B",
)


def tokens_for(theme: Theme) -> Tokens:
    return DARK if theme is Theme.DARK else LIGHT


def _palette(t: Tokens, dark: bool) -> QPalette:
    disabled = QColor(t.ink_3)
    p = QPalette()
    p.setColor(QPalette.ColorRole.Window, QColor(t.surface))
    p.setColor(QPalette.ColorRole.WindowText, QColor(t.ink))
    p.setColor(QPalette.ColorRole.Base, QColor(t.paper))
    p.setColor(QPalette.ColorRole.AlternateBase, QColor(t.surface))
    p.setColor(QPalette.ColorRole.ToolTipBase, QColor(t.chrome))
    p.setColor(QPalette.ColorRole.ToolTipText, QColor(t.chrome_fg))
    p.setColor(QPalette.ColorRole.PlaceholderText, disabled)
    p.setColor(QPalette.ColorRole.Text, QColor(t.ink))
    p.setColor(QPalette.ColorRole.Button, QColor(t.paper))
    p.setColor(QPalette.ColorRole.ButtonText, QColor(t.ink))
    p.setColor(QPalette.ColorRole.BrightText, QColor(t.bad))
    p.setColor(QPalette.ColorRole.Link, QColor(t.brand))
    p.setColor(QPalette.ColorRole.LinkVisited, QColor(t.brand_deep))
    p.setColor(QPalette.ColorRole.Highlight, QColor(t.brand))
    p.setColor(QPalette.ColorRole.HighlightedText, QColor("#FFFFFF" if not dark else t.chrome))
    p.setColor(QPalette.ColorRole.Mid, QColor(t.ink_3))
    p.setColor(QPalette.ColorRole.Dark, QColor(t.rule))
    for role in (QPalette.ColorRole.WindowText, QPalette.ColorRole.Text,
                 QPalette.ColorRole.ButtonText, QPalette.ColorRole.Link):
        p.setColor(QPalette.ColorGroup.Disabled, role, disabled)
    return p


def stylesheet(t: Tokens, base_pt: float = 9.0) -> str:
    """The Sample B chrome: ink identity band, blue only on what acts.

    ``base_pt`` is the application font size. Secondary labels are derived from
    it rather than fixed in pixels, so the window still reads correctly when
    Windows is set to a larger font or a scaled display.

    Qt's stylesheet subset has no ``text-transform`` and no ``letter-spacing``,
    so hierarchy here is size, weight and colour only.
    """
    small = round(max(base_pt - 1.0, base_pt * 0.85), 1)
    arrow = ARROW
    up, down = arrow_image(True, t.ink_2), arrow_image(False, t.ink_2)
    up_off, down_off = arrow_image(True, t.ink_3), arrow_image(False, t.ink_3)
    #: Step badge edge in px, even so the circle is symmetrical about its centre.
    badge = max(22, round(base_pt * 2.4 / 2) * 2)
    return f"""
/* ---------- identity band ---------- */
#brandHeader {{ background: {t.chrome}; }}
#brandHeader QLabel {{ color: {t.chrome_fg}; }}
#brandTitle {{ font-weight: 600; }}
QLabel#brandProject {{ color: {t.chrome_dim}; font-size: {small}pt; }}
/* A hairline between the identity and the menus, so the band reads as two
   things on one line rather than one crowded row. */
#brandDivider {{ background: {t.chrome_dim}; border: none; }}

/* ---------- menu bar ----------
   The menus sit inside the ink band, so they are light on dark and the band
   draws its own edge. The plain rules below are the fallback for a menu bar
   that is ever shown on its own. */
QMenuBar {{ background: {t.paper}; border-bottom: 1px solid {t.rule}; padding: 2px 4px; }}
QMenuBar::item {{ padding: 6px 11px; border-radius: 4px; color: {t.ink_2}; }}
QMenuBar::item:selected {{ background: {t.brand_tint}; color: {t.brand_deep}; }}
QMenuBar::item:pressed {{ background: {t.brand}; color: #FFFFFF; }}
#brandHeader QMenuBar {{ background: transparent; border: none; padding: 0; }}
#brandHeader QMenuBar::item {{ padding: 5px 10px; border-radius: 4px; color: {t.chrome_fg}; }}
#brandHeader QMenuBar::item:selected {{ background: {t.brand}; color: #FFFFFF; }}
#brandHeader QMenuBar::item:pressed {{ background: {t.brand_deep}; color: #FFFFFF; }}
QMenu {{ background: {t.paper}; border: 1px solid {t.rule}; padding: 4px; }}
QMenu::item {{ padding: 6px 24px 6px 22px; border-radius: 4px; }}
QMenu::item:selected {{ background: {t.brand_tint}; color: {t.brand_deep}; }}
QMenu::item:disabled {{ color: {t.ink_3}; }}
QMenu::separator {{ height: 1px; background: {t.rule_soft}; margin: 4px 8px; }}

/* ---------- category strip ---------- */
#categoryBar {{ background: {t.paper}; border-bottom: 1px solid {t.rule}; }}
#categoryBar QTabBar::tab {{
    background: transparent; border: none; border-bottom: 3px solid transparent;
    padding: 9px 16px; margin: 0; color: {t.ink_2};
}}
#categoryBar QTabBar::tab:hover {{ color: {t.brand_deep}; }}
#categoryBar QTabBar::tab:selected {{
    border-bottom-color: {t.brand}; color: {t.brand}; font-weight: 600;
}}

/* ---------- tool bars ---------- */
QToolBar {{ background: {t.paper}; border-bottom: 1px solid {t.rule}; spacing: 3px; padding: 5px 10px; }}
QToolBar::separator {{ width: 1px; background: {t.rule}; margin: 4px 7px; }}
QToolButton {{ border: 1px solid transparent; border-radius: 5px; padding: 5px 7px; color: {t.ink_2}; }}
QToolButton:hover {{ background: {t.brand_tint}; color: {t.brand_deep}; }}
QToolButton:pressed, QToolButton:checked {{ background: {t.brand}; color: #FFFFFF; }}
QToolButton:disabled {{ color: {t.ink_3}; }}

/* ---------- docks ---------- */
/* Every panel is bounded. The gutter a dock is dragged by carries a hairline
   on each side rather than fading into its neighbours, so the window reads as
   panels laid side by side instead of one sheet with text on it. */
QMainWindow::separator {{ background: {t.surface}; }}
QMainWindow::separator:vertical {{
    width: 5px; border-left: 1px solid {t.rule}; border-right: 1px solid {t.rule};
}}
QMainWindow::separator:horizontal {{
    height: 5px; border-top: 1px solid {t.rule}; border-bottom: 1px solid {t.rule};
}}
QMainWindow::separator:hover {{ background: {t.brand_tint}; }}
/* Every dock gets its own title row (brand.DockTitleBar), so Qt's built-in one
   is never shown and the rules that would have styled it are not here. They
   could not have worked anyway: a floating dock is handed to the platform, and
   nothing in a stylesheet reaches its title bar. */
#dockTitleBar {{
    background: {t.surface};
    border-top: 1px solid {t.rule}; border-bottom: 1px solid {t.rule};
}}
#dockTitleText {{ font-size: {small}pt; font-weight: 600; color: {t.ink_2}; }}
QToolButton#dockTitleButton {{
    background: transparent; border: 1px solid transparent; border-radius: 4px;
    padding: 3px;
}}
QToolButton#dockTitleButton:hover {{ background: {t.brand_tint}; border-color: {t.brand}; }}
QToolButton#dockTitleButton:pressed {{ background: {t.brand}; }}
QToolButton#dockTitleClose:hover {{ background: {t.bad}; border-color: {t.bad}; }}
QToolButton#dockTitleClose:pressed {{ background: {t.bad}; }}
QDockWidget > QWidget {{ background: {t.paper}; }}

/* ---------- the stage band over the viewer ---------- */
#workspaceStageHeader {{ background: {t.surface}; border-bottom: 1px solid {t.rule}; }}
#workspaceStageHeader QLabel {{ background: transparent; }}
#poseLabHeadline {{ font-weight: 700; color: {t.brand_deep}; }}

/* ---------- accordion tool groups ---------- */
QPushButton#toolGroup {{
    background: {t.surface}; border: none; border-bottom: 1px solid {t.rule};
    border-left: 3px solid transparent; border-radius: 0;
    padding: 9px 12px; text-align: left; font-weight: 600; color: {t.ink};
}}
QPushButton#toolGroup:hover {{ background: {t.brand_tint}; color: {t.brand_deep}; }}
QPushButton#toolGroup:checked {{ border-left-color: {t.brand}; background: {t.surface}; }}
#toolGroupBody {{ background: {t.paper}; }}
#toolHint {{ color: {t.ink_2}; padding: 2px 0; }}
#toolCaption {{ font-size: {small}pt; font-weight: 600; color: {t.ink_3}; padding-top: 4px; }}

/* ---------- buttons ---------- */
QPushButton {{
    background: {t.paper}; border: 1px solid {t.rule}; border-radius: 5px;
    padding: 6px 12px; color: {t.ink}; font-weight: 500;
}}
QPushButton:hover {{ background: {t.brand_tint}; border-color: {t.brand}; color: {t.brand_deep}; }}
QPushButton:pressed {{ background: {t.brand}; border-color: {t.brand}; color: #FFFFFF; }}
QPushButton:disabled {{ color: {t.ink_3}; border-color: {t.rule_soft}; background: {t.surface}; }}
QPushButton[primary="true"] {{
    background: {t.brand}; border: 1px solid {t.brand}; color: #FFFFFF; font-weight: 600;
}}
QPushButton[primary="true"]:hover {{ background: {t.brand_deep}; border-color: {t.brand_deep}; }}
QPushButton[primary="true"]:disabled {{
    background: {t.surface}; border-color: {t.rule_soft}; color: {t.ink_3};
}}
QPushButton:flat {{ border-color: transparent; background: transparent; }}

/* A workflow step: an accordion header that happens to be a button. Its label
   lives in a child QLabel, so the text colour is set on that, not on the button.
   No min-height anywhere above: the panel sets its own, and a stylesheet
   min-height would override it. */
QPushButton[step="true"] {{
    background: {t.paper}; border: none; border-bottom: 1px solid {t.rule};
    border-left: 3px solid transparent; border-radius: 0;
    padding: 0; text-align: left;
}}
QPushButton[step="true"]:hover {{ background: {t.surface}; }}
/* The open step is the one place in the panel that carries the brand. */
QPushButton[step="true"]:checked {{
    background: {t.brand_tint}; border-left-color: {t.brand};
    border-bottom-color: {t.brand_tint};
}}
/* These are scoped under the button on purpose: a descendant rule such as
   `QPushButton[step] QLabel` outranks a plain `QLabel[stepTitle]`, so an
   unscoped rule here would be silently overridden. Sizes are in em so the
   badge grows with the user's font instead of clipping its own glyph. */
QPushButton[step="true"] QLabel {{ background: transparent; color: {t.ink_2}; }}

/* A step's state badge: the number while it waits, a tick once it is done,
   and the colour that says which of those it is. The size is in px, worked
   out from the user's font, because a border-radius given in em does not
   round the corner reliably and the badge then reads as a grey box. */
QPushButton[step="true"] QLabel[stepBadge="true"] {{
    min-width: {badge}px; max-width: {badge}px;
    min-height: {badge}px; max-height: {badge}px;
    border: 2px solid transparent; border-radius: {badge // 2}px;
    font-weight: 700; color: #FFFFFF; background: {t.ink_3};
}}
/* A step still to do is an outline, not a filled chip: the filled badges then
   read as progress rather than as five identical grey squares. */
QPushButton[step="true"] QLabel[stepBadge="true"][state="todo"] {{
    background: {t.paper}; border-color: {t.rule}; color: {t.ink_2};
}}
QPushButton[step="true"] QLabel[stepBadge="true"][state="done"] {{ background: {t.ok}; }}
QPushButton[step="true"] QLabel[stepBadge="true"][state="running"] {{ background: {t.brand}; }}
QPushButton[step="true"] QLabel[stepBadge="true"][state="attention"] {{ background: {t.warn}; }}

QPushButton[step="true"] QLabel[stepTitle="true"] {{ font-weight: 600; color: {t.ink}; }}
QPushButton[step="true"] QLabel[stepStatus="true"] {{ color: {t.ink_3}; font-size: {small}pt; }}
QPushButton[step="true"] QLabel[stepStatus="true"][state="done"] {{ color: {t.ok}; }}
QPushButton[step="true"] QLabel[stepStatus="true"][state="running"] {{
    color: {t.brand}; font-weight: 600;
}}
QPushButton[step="true"] QLabel[stepStatus="true"][state="attention"] {{
    color: {t.warn}; font-weight: 600;
}}
QPushButton[step="true"]:disabled QLabel {{ color: {t.ink_3}; }}

/* ---------- fields ---------- */
QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox, QPlainTextEdit, QTextEdit {{
    background: {t.paper}; border: 1px solid {t.rule}; border-radius: 5px;
    padding: 4px 8px; color: {t.ink}; selection-background-color: {t.brand};
    selection-color: #FFFFFF;
}}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus,
QPlainTextEdit:focus, QTextEdit:focus {{ border-color: {t.brand}; }}
QLineEdit:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled, QComboBox:disabled {{
    background: {t.surface}; color: {t.ink_3};
}}
/* Step arrows. Once a stylesheet touches a spin box Qt stops drawing the
   platform's own arrows, and the sheet language cannot draw a triangle, so
   these point at images drawn in mds.gui.inputs. */
QSpinBox::up-button, QDoubleSpinBox::up-button {{
    subcontrol-origin: border; subcontrol-position: top right;
    width: 18px; border: none; border-top-right-radius: 5px;
    background: transparent;
}}
QSpinBox::down-button, QDoubleSpinBox::down-button {{
    subcontrol-origin: border; subcontrol-position: bottom right;
    width: 18px; border: none; border-bottom-right-radius: 5px;
    background: transparent;
}}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover,
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover {{
    background: {t.brand_tint};
}}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {{
    image: url({up}); width: {arrow}px; height: {arrow}px;
}}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {{
    image: url({down}); width: {arrow}px; height: {arrow}px;
}}
QSpinBox::up-arrow:disabled, QSpinBox::up-arrow:off,
QDoubleSpinBox::up-arrow:disabled, QDoubleSpinBox::up-arrow:off {{
    image: url({up_off});
}}
QSpinBox::down-arrow:disabled, QSpinBox::down-arrow:off,
QDoubleSpinBox::down-arrow:disabled, QDoubleSpinBox::down-arrow:off {{
    image: url({down_off});
}}
QComboBox::drop-down {{ border: none; width: 22px; }}
QComboBox::down-arrow {{ image: url({down}); width: {arrow}px; height: {arrow}px; }}
QComboBox::down-arrow:disabled {{ image: url({down_off}); }}
QComboBox QAbstractItemView {{
    background: {t.paper}; border: 1px solid {t.rule};
    selection-background-color: {t.brand_tint}; selection-color: {t.brand_deep};
}}

QCheckBox, QRadioButton {{ spacing: 7px; color: {t.ink}; }}
QCheckBox:disabled, QRadioButton:disabled {{ color: {t.ink_3}; }}
QGroupBox {{
    border: 1px solid {t.rule}; border-radius: 6px; margin-top: 10px; padding-top: 8px;
}}
QGroupBox::title {{
    subcontrol-origin: margin; left: 10px; padding: 0 5px;
    font-size: {small}pt; font-weight: 600; color: {t.ink_3};
}}

/* ---------- tables and trees ---------- */
QTreeView, QTableView, QListView, QTableWidget, QTreeWidget, QListWidget {{
    background: {t.paper}; border: none; alternate-background-color: {t.surface};
    gridline-color: {t.rule_soft}; outline: none;
}}
QTreeView::item, QTableView::item, QListView::item {{ padding: 4px 3px; }}
QTreeView::item:selected, QTableView::item:selected, QListView::item:selected {{
    background: {t.row_sel}; color: {t.ink};
}}
QTreeView::item:hover, QTableView::item:hover, QListView::item:hover {{ background: {t.brand_tint}; }}
QHeaderView::section {{
    background: {t.surface}; border: none; border-bottom: 1px solid {t.rule};
    border-right: 1px solid {t.rule_soft}; padding: 7px 6px;
    font-size: {small}pt; font-weight: 600; color: {t.ink_3};
}}

/* ---------- tabs (non-category) ---------- */
QTabWidget::pane {{ border: 1px solid {t.rule}; border-radius: 0; top: -1px; }}
QTabBar::tab {{
    background: {t.surface}; border: 1px solid {t.rule}; border-bottom: none;
    padding: 6px 13px; margin-right: 2px; color: {t.ink_2};
}}
QTabBar::tab:selected {{ background: {t.paper}; color: {t.brand}; font-weight: 600; }}
QTabBar::tab:hover {{ color: {t.brand_deep}; }}

/* ---------- progress, scroll, splitters ---------- */
QProgressBar {{
    background: {t.rule}; border: none; border-radius: 3px; height: 6px;
    text-align: center; color: {t.ink_2};
}}
QProgressBar::chunk {{ background: {t.brand}; border-radius: 3px; }}
QScrollBar:vertical {{ background: transparent; width: 11px; margin: 0; }}
QScrollBar:horizontal {{ background: transparent; height: 11px; margin: 0; }}
QScrollBar::handle {{ background: {t.rule}; border-radius: 5px; min-height: 28px; min-width: 28px; }}
QScrollBar::handle:hover {{ background: {t.ink_3}; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: transparent; }}
QSplitter::handle {{ background: {t.rule}; }}
QSplitter::handle:horizontal {{ width: 1px; }}
QSplitter::handle:vertical {{ height: 1px; }}

/* ---------- status bar ---------- */
QStatusBar {{ background: {t.surface}; border-top: 1px solid {t.rule}; color: {t.ink_2}; }}
QStatusBar::item {{ border: none; }}
QStatusBar QLabel {{ padding: 0 7px; }}
#statusReady {{ color: {t.ok}; font-weight: 600; }}
#statusPending {{ color: {t.ink_3}; }}
#statusActive {{ color: {t.brand}; font-weight: 600; }}

QToolTip {{
    background: {t.chrome}; color: {t.chrome_fg};
    border: 1px solid {t.chrome}; padding: 5px 8px;
}}
"""


def apply_theme(app: QApplication, theme: Theme) -> None:
    t = tokens_for(theme)
    app.setStyle("Fusion")
    app.setPalette(_palette(t, theme is Theme.DARK))
    # The wheel must not edit a value the user is only scrolling past. This is
    # application-wide and installed once, so it covers every panel.
    install_wheel_guard(app)
    # Recorded so widgets that draw their own icons, such as the dock title
    # bars, can pick the right colour without being handed the theme.
    app.setProperty("wawedockTheme", theme.value)
    base = app.font().pointSizeF()
    app.setStyleSheet(stylesheet(t, base if base > 0 else 9.0))
