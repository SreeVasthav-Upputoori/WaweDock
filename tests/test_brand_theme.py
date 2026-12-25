"""The WaweDock identity layer: palette, stylesheet and drawn icons.

Several bugs in this layer fail silently rather than crashing, so they are
pinned here: a stylesheet property Qt does not support is simply ignored, and an
icon whose path data is wrong still produces a valid, empty QIcon.
"""

from __future__ import annotations

import re
from dataclasses import fields

import pytest

from PySide6.QtWidgets import QApplication, QMenu

from mds.core.paths import assets_dir, revision_base, revision_path
from mds.gui.main_window import MainWindow
from mds.gui.icons import line_icon, names
from mds.gui.theme import BRAND, DARK, INK, LIGHT, Theme, stylesheet, tokens_for

# Qt Style Sheets implement a subset of CSS. Anything here is accepted by the
# parser and then ignored, so it must never reach the stylesheet.
UNSUPPORTED = ("text-transform", "letter-spacing", "box-shadow", "backdrop-filter",
               "transition", "transform", "flex", "grid-template", "gap:")


@pytest.fixture
def window(qapp, settings):
    w = MainWindow(settings, use_viewer=False)   # headless tests skip the WebEngine viewer
    yield w
    w.close()


def test_the_palette_is_taken_from_the_logo():
    svg = (assets_dir() / "wawedock.svg").read_text(encoding="utf-8")
    assert BRAND.upper() in svg.upper(), "the brand blue must be the logo's blue"
    assert BRAND == "#064DFF" and INK == "#171717"
    assert LIGHT.brand == BRAND and LIGHT.ink == INK


def test_both_themes_define_every_colour():
    for tokens in (LIGHT, DARK):
        for field in fields(tokens):
            value = getattr(tokens, field.name)
            assert re.fullmatch(r"#[0-9A-Fa-f]{6}", value), f"{field.name} = {value!r}"


@pytest.mark.parametrize("theme", list(Theme))
def test_the_stylesheet_uses_no_property_qt_ignores(qapp, theme):
    css = stylesheet(tokens_for(theme))
    found = [prop for prop in UNSUPPORTED if prop in css]
    assert not found, f"Qt ignores these, so they do nothing: {found}"


@pytest.mark.parametrize("theme", list(Theme))
def test_the_stylesheet_is_fully_substituted(qapp, theme):
    css = stylesheet(tokens_for(theme))
    assert "{t." not in css and "{small}" not in css
    # Every colour in the sheet should come from the tokens, never be inlined.
    allowed = {getattr(tokens_for(theme), f.name).lower() for f in fields(LIGHT)}
    allowed |= {"#ffffff"}
    used = {m.lower() for m in re.findall(r"#[0-9A-Fa-f]{6}", css)}
    assert used <= allowed, f"colours not in the palette: {sorted(used - allowed)}"


def test_secondary_text_scales_with_the_application_font(qapp):
    small_at_9 = re.findall(r"font-size: ([\d.]+)pt", stylesheet(LIGHT, 9.0))
    small_at_14 = re.findall(r"font-size: ([\d.]+)pt", stylesheet(LIGHT, 14.0))
    assert small_at_9 and len(small_at_9) == len(small_at_14)
    assert all(float(b) > float(a) for a, b in zip(small_at_9, small_at_14))


def test_every_icon_draws_something(qapp):
    for name in names():
        image = line_icon(name, "#4A4C52", 16).pixmap(16, 16).toImage()
        painted = sum(image.pixelColor(x, y).alpha() > 0
                      for x in range(image.width()) for y in range(image.height()))
        assert painted >= 8, f"{name} drew only {painted} pixels"


def test_an_unknown_icon_is_reported_rather_than_drawn_blank(qapp):
    with pytest.raises(KeyError):
        line_icon("no-such-icon", "#000000")


def test_every_action_that_claims_an_icon_has_one(window):
    from mds.gui.main_window import ACTION_ICONS
    for key, icon_name in ACTION_ICONS.items():
        assert icon_name in names(), f"{key} wants a missing icon: {icon_name}"
        assert not window.actions_[key].icon().isNull(), key


def test_switching_theme_redraws_the_icons(window):
    before = window.actions_["docking.run"].icon().pixmap(16, 16).toImage()
    window.set_theme(Theme.DARK)
    after = window.actions_["docking.run"].icon().pixmap(16, 16).toImage()
    assert before != after, "icons must follow the theme's ink colour"
    window.set_theme(Theme.LIGHT)


def test_the_identity_band_shows_the_open_project(window, tmp_path):
    from mds.project import Project
    assert window.brand_header.project.text() == "No project"
    project = Project.create(tmp_path / "brandproj")
    window.controller.set_project(project)
    assert window.brand_header.project.text() == project.name


def test_the_menus_live_in_the_identity_band(window):
    # One horizontal row carries the commands and one carries the navigation.
    # A menu bar of its own would repeat what the category strip already says.
    assert window.menu_bar.parent() is window.brand_header
    assert [m.title().replace("&", "") for m in window.menu_bar.findChildren(QMenu)
            if m.parent() is window.menu_bar][:3] == ["File", "Edit", "View"]
    band = window.brand_header
    assert band.row.indexOf(window.menu_bar) < band.row.indexOf(band.project), \
        "the project name belongs at the far end of the band, after the menus"


def test_the_band_puts_everything_on_one_centre_line(window):
    # A menu bar stretched to the band's full height lays its items along the
    # top edge, which leaves them floating above the mark and the app name.
    band = window.brand_header
    window.resize(1200, 800)
    window.show()
    QApplication.processEvents()
    middle = band.height() / 2
    for name, widget in (("mark", band.mark), ("title", band.title),
                         ("menus", window.menu_bar), ("project", band.project)):
        centre = widget.geometry().center().y()
        assert abs(centre - middle) <= 2, f"{name} sits at {centre}, not on {middle}"
    assert window.menu_bar.height() < band.height(), \
        "the menu bar must take its own height, not the band's"
    window.hide()


def test_the_step_badge_is_round_and_sized_in_pixels(qapp):
    # An em border-radius leaves the badge a grey box, which is what made the
    # step list read as dull. Pin the px sizing that actually rounds it.
    css = stylesheet(tokens_for(Theme.LIGHT), 9.0)
    rule = css.split('QLabel[stepBadge="true"] {')[1].split("}")[0]
    side = int(re.search(r"min-width: (\d+)px", rule).group(1))
    radius = int(re.search(r"border-radius: (\d+)px", rule).group(1))
    assert side % 2 == 0 and radius * 2 == side, rule
    assert side >= 22, "a smaller badge clips its own glyph at the default font"


def test_a_structure_revision_is_named_after_its_structure(tmp_path):
    first = revision_path(tmp_path, "1HVR", "edit", ".pdb")
    assert first.name == "1HVR_edit1.pdb"
    first.write_text("x", encoding="utf-8")
    # A revision of a revision stays named after the original structure, and
    # never collides with one already written.
    assert revision_path(tmp_path, first.stem, "edit", ".pdb").name == "1HVR_edit2.pdb"
    assert revision_path(tmp_path, "1HVR_edit3_repair2", "repair", ".pdb").name == "1HVR_repair1.pdb"
    assert revision_base("1HVR_edit2") == "1HVR"
    assert revision_base("my_protein") == "my_protein"


@pytest.mark.parametrize("ratio", [1.0, 1.5, 2.0, 3.0])
def test_the_mark_is_drawn_at_the_displays_own_resolution(qapp, ratio):
    """A mark drawn at its logical size is stretched, and reads as blurred.

    The bug this pins is silent: the pixmap is valid and the band lays out
    correctly, it is simply upscaled by the display's scale factor.
    """
    from mds.gui.brand import MARK, logo_pixmap

    mark = logo_pixmap(MARK, ratio)
    assert mark.devicePixelRatio() == ratio
    assert mark.width() == round(MARK * ratio)
    # Whatever it was drawn at, Qt must still lay it out at the logical size.
    assert mark.width() / mark.devicePixelRatio() == MARK


def test_the_mark_follows_the_screen_it_is_shown_on(window):
    """The band is built before the window has a screen, so it redraws on show."""
    from mds.gui.brand import MARK, screen_ratio

    ratio = screen_ratio(window.brand_header)
    mark = window.brand_header.mark.pixmap()
    assert not mark.isNull()
    assert mark.devicePixelRatio() == ratio
    assert mark.width() == round(MARK * ratio)


def test_the_startup_image_is_scaled_for_the_display(qapp):
    """The splash was scaled to 280 flat, then stretched again by the display."""
    from mds.app import _splash_pixmap

    splash = _splash_pixmap(qapp, 280)
    ratio = max(1.0, qapp.primaryScreen().devicePixelRatio())
    assert splash.devicePixelRatio() == ratio
    assert splash.width() == round(280 * ratio)
    assert splash.width() / splash.devicePixelRatio() == 280


def test_the_done_tick_is_drawn_not_typed(qapp):
    """U+2713 is not in most UI fonts, so writing it leaves the system to choose.

    The fallback glyph is lighter than the rest of the interface and sits off
    the badge's optical centre, which against the green fill read as a grey
    smudge. Drawing it keeps the weight and the colour under our control.
    """
    from mds.gui.icons import glyph, names

    assert "tick" in names()
    mark = glyph("tick", "#FFFFFF", 16, 2.0)
    assert mark.devicePixelRatio() == 2.0
    assert mark.width() == 32            # drawn at the display's resolution
    assert mark.width() / mark.devicePixelRatio() == 16

    image = mark.toImage()
    white = sum(1 for y in range(image.height()) for x in range(image.width())
                if image.pixelColor(x, y).alpha() > 128
                and image.pixelColor(x, y).lightness() > 200)
    assert white > 40, "the tick should be drawn in the colour it was asked for"


def test_a_step_badge_shows_a_tick_or_its_number_but_never_both(qapp, tmp_path):
    """Switching between the two must not leave the old one behind."""
    from PySide6.QtWidgets import QLabel
    from mds.gui.panels.docking_panel import DockingPanel

    badge = QLabel()
    badge.resize(24, 24)
    DockingPanel._set_badge(None, badge, True, 1)
    assert badge.text() == "" and not badge.pixmap().isNull()
    DockingPanel._set_badge(None, badge, False, 1)
    assert badge.text() == "1" and badge.pixmap().isNull()


def test_a_floating_panel_has_a_close_control_we_drew(window):
    """Qt hands a floating dock to the platform, whose title bar ignores the
    stylesheet entirely.

    That was established by styling the title bar magenta and watching it stay
    grey. The close control a floating panel carried was therefore Windows' own
    grey-on-grey, nearly invisible over the workspace, and no rule here could
    change it. Every dock now owns its title row instead.
    """
    from mds.gui.brand import DockTitleBar

    dock = window.dock_health
    bar = dock.titleBarWidget()
    assert isinstance(bar, DockTitleBar)
    assert bar.label.text() == dock.windowTitle()

    dock.show()
    dock.setFloating(True)
    assert bar.close_button.isVisibleTo(bar)
    assert bar.float_button.isVisibleTo(bar)
    # The tooltip has to tell the user how to get the panel back.
    assert "View" in bar.close_button.toolTip()
    assert bar.float_button.toolTip() == "Dock this panel"
    dock.setFloating(False)
    bar.refresh()
    assert bar.float_button.toolTip() == "Float this panel"


def test_the_close_control_closes_and_the_menu_brings_it_back(window):
    """Closing a panel must not be a one-way door.

    ``isVisible`` is False throughout here because the test window is never
    shown, so the explicit hidden state is what is checked.
    """
    dock = window.dock_health
    dock.show()
    assert not dock.isHidden()
    dock.titleBarWidget().close_button.click()
    assert dock.isHidden()
    dock.toggleViewAction().trigger()
    assert not dock.isHidden()


def test_the_title_row_leaves_presses_for_the_dock_to_drag(window):
    """A custom title bar must not swallow the drag that moves the panel.

    Nothing in the row handles a mouse press, so it travels on to the
    QDockWidget, which is what undocks a panel and lets it be dropped back.
    """
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    window.show()
    dock = window.dock_project
    dock.show()
    dock.setFloating(False)
    bar = dock.titleBarWidget()
    qapp = QApplication.instance()
    qapp.processEvents()

    start = QPoint(max(bar.width() // 2, 8), max(bar.height() // 2, 4))

    def press(kind, offset, buttons):
        point = start + offset
        qapp.sendEvent(bar, QMouseEvent(kind, QPointF(point), QPointF(bar.mapToGlobal(point)),
                                        Qt.MouseButton.LeftButton, buttons,
                                        Qt.KeyboardModifier.NoModifier))

    press(QEvent.Type.MouseButtonPress, QPoint(0, 0), Qt.MouseButton.LeftButton)
    for step in (30, 90, 160):
        press(QEvent.Type.MouseMove, QPoint(step, step), Qt.MouseButton.LeftButton)
        qapp.processEvents()
    press(QEvent.Type.MouseButtonRelease, QPoint(160, 160), Qt.MouseButton.NoButton)
    qapp.processEvents()

    assert dock.isFloating(), "dragging the title row no longer undocks the panel"
    dock.setFloating(False)
