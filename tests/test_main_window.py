from __future__ import annotations

import logging

import pytest
from conftest import wait_until
from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QDockWidget, QMessageBox, QToolBar

from mds.gui.layouts import LayoutManager
from mds.gui.main_window import MainWindow
from mds.gui.theme import Theme
from mds.jobs import JobState
from mds.jobs.diagnostics import JobSystemSelfTest
from mds.project import Project


@pytest.fixture
def window(qapp, settings):
    w = MainWindow(settings, use_viewer=False)   # headless tests skip the WebEngine viewer
    yield w
    w.close()


def test_menus_and_docks_exist(window):
    titles = [a.text().replace("&", "") for a in window.menuBar().actions()]
    assert titles == ["File", "Edit", "View", "Build", "Prepare", "Docking",
                      "Analyse", "Tools", "Window", "Help"]
    assert window.actions_["analyse.compare_runs"].isEnabled()
    for dock in (window.dock_project, window.dock_docking, window.dock_properties,
                 window.dock_report, window.dock_log, window.dock_jobs):
        assert dock.objectName()
    assert window.windowTitle() == "WaweDock"


def test_help_guide_action_exists_and_guide_is_bundled(window):
    assert window.actions_["help.guide"].text().replace("&", "") == "User Guide"
    assert window.actions_["help.guide"].isEnabled()
    from mds.core.paths import assets_dir
    guide = assets_dir() / "help-guide.html"
    assert guide.exists()
    assert "WaweDock User Guide" in guide.read_text(encoding="utf-8")


def test_recent_projects_remember_newest_and_prune_missing(window, tmp_path):
    first = Project.create(tmp_path / "first")
    second = Project.create(tmp_path / "second")
    window.controller.set_project(first)
    window.controller.set_project(second)

    assert window._recent_project_paths() == [second.root, first.root]

    first.root.joinpath("project.json").unlink()
    assert window._recent_project_paths() == [second.root]
    assert window.settings.value("projects/recent") == [str(second.root)]


def test_recent_project_menu_opens_selected_project(window, tmp_path, monkeypatch):
    current = Project.create(tmp_path / "current")
    target = Project.create(tmp_path / "target")
    window.controller.set_project(current)
    window.settings.setValue("projects/recent", [str(target.root), str(current.root)])
    monkeypatch.setattr(
        QMessageBox,
        "question",
        lambda *args, **kwargs: QMessageBox.StandardButton.Discard,
    )
    monkeypatch.setattr(window.controller, "load_project_state", lambda: None)

    window._refresh_recent_projects_menu()
    actions = window.recent_projects_menu.actions()
    assert [action.text() for action in actions] == ["target", "current"]
    actions[0].trigger()

    assert window.controller.project.root == target.root


def test_default_workspace_prioritises_viewer(window):
    assert window.centralWidget() is window.workspace
    # The side panels are inserted before the viewport, which stays last.
    splitter = window.workspace.splitter
    assert splitter.widget(splitter.count() - 1) is window.viewport
    assert window.results_panel.isHidden()
    assert not window.findChildren(QDockWidget, "dockResults")
    assert not window.findChildren(QDockWidget, "dockAppearance")
    assert not window.dock_project.isHidden()
    assert not window.dock_docking.isHidden()
    for dock in (window.dock_selection, window.dock_properties,
                 window.dock_report, window.dock_log, window.dock_jobs):
        assert dock.isHidden()
        assert dock.features() & QDockWidget.DockWidgetFeature.DockWidgetFloatable
        dock.toggleViewAction().trigger()
        assert not dock.isHidden()
        dock.toggleViewAction().trigger()
    assert len(window.findChildren(QToolBar)) == 1


def test_workspaces_explain_the_current_stage_and_reduce_results_clutter(window):
    assert window.workspace.stage_title.text() == "1  Prepare"
    assert "prepare the receptor" in window.workspace.stage_description.text()
    window.workspace.select(2)
    assert window.workspace.stage_title.text() == "3  Review"
    assert "contacts it makes" in window.workspace.stage_description.text()
    assert window.dock_project.isHidden()
    window.workspace.select(3)
    assert window.workspace.stage_title.text() == "PoseLab"
    assert window.dock_project.isHidden()
    window.workspace.select(0)
    assert not window.dock_project.isHidden()


def test_workspace_has_one_clear_navigation_bar(window):
    # The category strip is the only navigation on screen; the stage bar behind it
    # is state, not a second row of tabs for the user to choose between.
    bar = window.category_bar
    assert [bar.tabs.tabText(i) for i in range(bar.tabs.count())] == [
        "Structure", "Ligands", "Docking", "Interactions", "PoseLab"
    ]
    assert window.workspace.tabs.isHidden()
    assert not window.findChild(type(window.workspace.stage_title), "commandSearch")


def test_each_category_opens_the_stage_it_belongs_to(window):
    stages = []
    for category in range(window.category_bar.tabs.count()):
        window.category_bar.select(category)
        stages.append(window.workspace.tabs.currentIndex())
    assert stages == [0, 0, 1, 2, 3]


def test_choosing_a_category_that_shares_a_stage_does_not_move_the_strip(window):
    # Structure and Ligands are both the modelling screen, so selecting one must
    # not snap the strip back to the other just because the stage did not change.
    window.category_bar.select(0)
    assert window.category_bar.current() == 0
    window.category_bar.select(1)
    assert window.category_bar.current() == 1
    assert window.workspace.tabs.currentIndex() == 0


def test_molecular_fullscreen_restores_panels_and_maximised_window(window):
    window.showMaximized()
    window.dock_selection.show()
    docks = window.findChildren(QDockWidget)
    before = {dock.objectName(): dock.isHidden() for dock in docks}
    window.actions_["view.fullscreen"].setChecked(True)
    assert window.isFullScreen()
    assert all(dock.isHidden() for dock in docks)
    assert window.menuBar().isHidden()
    assert window.statusBar().isHidden()
    window.actions_["view.exit_fullscreen"].trigger()
    assert not window.isFullScreen()
    # A real window manager restores the maximised state on its own event, a
    # beat after the call returns; the headless platform does it at once.
    assert wait_until(window.isMaximized, 5)
    assert not window.menuBar().isHidden()
    assert not window.statusBar().isHidden()
    assert before == {dock.objectName(): dock.isHidden() for dock in docks}


def test_working_actions_enabled_and_future_ones_labelled(window):
    assert window.actions_["docking.run"].isEnabled()
    assert window.actions_["file.open_structure"].isEnabled()
    screen = window.actions_["docking.screen"]
    assert not screen.isEnabled() and "Phase 9" in screen.toolTip()


def test_docking_actions_follow_background_job_lifecycle(window):
    c = window.controller
    assert not window.actions_["docking.cancel"].isEnabled()
    c._docking_job = 70
    c.docking_started.emit()
    assert not window.actions_["docking.run"].isEnabled()
    assert window.actions_["docking.cancel"].isEnabled()
    c.runner.job_cancelled.emit(70)
    assert window.actions_["docking.run"].isEnabled()
    assert not window.actions_["docking.cancel"].isEnabled()
    c._docking_job = 71
    c.docking_started.emit()
    c._docking_job = None
    c.docking_finished.emit([])
    assert window.actions_["docking.run"].isEnabled()
    assert not window.actions_["docking.cancel"].isEnabled()


def test_workflow_actions_open_the_relevant_step(window, monkeypatch):
    panel = window.docking_panel
    monkeypatch.setattr(window.controller, "prepare_receptor", lambda _options: None)
    monkeypatch.setattr(window.controller, "prepare_ligands", lambda **_options: None)
    monkeypatch.setattr(window.controller, "run_docking", lambda _options: None)
    for action, step in (("prepare.protein", 0), ("prepare.ligands", 1),
                         ("docking.box", 2), ("docking.run", 3)):
        window.dock_docking.hide()
        panel.show_step(-1)
        window.actions_[action].trigger()
        assert not window.dock_docking.isHidden()
        assert panel.current_step == step
        assert sum(not page.isHidden() for page in panel.step_pages) == 1
    window.workspace.select(0)
    panel.review_btn.setEnabled(True)
    panel.review_btn.click()
    assert window.workspace.tabs.currentIndex() == 2
    assert not window.results_panel.isHidden()


def test_log_panel_receives_records(window):
    logging.getLogger("mds.test").warning("hello from test")
    assert wait_until(lambda: "hello from test" in window.log_panel._view.toPlainText())


def test_theme_switch_persists(window, settings):
    window.set_theme(Theme.DARK)
    assert settings.value("appearance/theme") == "dark"
    assert window.actions_["view.theme.dark"].isChecked()
    window.set_theme(Theme.LIGHT)
    assert window.actions_["view.theme.light"].isChecked()


def test_selection_updates_properties_and_status(window):
    window.project_explorer.view.setCurrentIndex(window.project_explorer.model.index(0, 0))
    assert window.properties._title.text() == "<b>Proteins</b>"


def test_named_layout_round_trip(window):
    window.dock_jobs.hide()
    window.layouts.save_named("minimal")
    window.dock_jobs.show()
    assert window.layouts.names() == ["minimal"]
    assert window.layouts.restore_named("minimal")
    assert window.dock_jobs.isHidden()
    window.layouts.delete_named("minimal")
    assert window.layouts.names() == []


def test_session_layout_restored_in_new_window(qapp, tmp_path):
    path = str(tmp_path / "s.ini")
    first = MainWindow(QSettings(path, QSettings.Format.IniFormat), use_viewer=False)
    first.dock_report.hide()
    first.close()
    second = MainWindow(QSettings(path, QSettings.Format.IniFormat), use_viewer=False)
    try:
        assert second.dock_report.isHidden()
    finally:
        second.close()


def test_self_test_job_appears_in_jobs_panel(window):
    job_id = window.job_runner.submit(JobSystemSelfTest(steps=3, interval_s=0.01))
    assert window.jobs_panel.row_count() == 1
    assert wait_until(lambda: window.job_runner.state(job_id) is JobState.FINISHED)


def test_layout_version_rejects_stale_state(window, settings):
    settings.setValue("session/state", b"garbage")
    assert LayoutManager(window, settings).restore_session() is False


def test_hidden_docks_do_not_leave_their_tab_names_on_a_full_width_stage(qapp, tmp_path):
    """Qt keeps a tabified group's tab bar when the docks are hidden in code.

    On the Review and PoseLab stages every dock is hidden at once, and the leftover
    bar painted "Project Explorer" and "Selection and Cleanup" over the panel.
    """
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QDockWidget, QTabBar

    settings = QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)
    window = MainWindow(settings, use_viewer=False, restore_session=False)
    try:
        window.show()
        qapp.processEvents()
        window.workspace.select(3)
        qapp.processEvents()

        assert not any(dock.isVisible() for dock in window.findChildren(QDockWidget))
        leftover = [bar for bar in window.findChildren(QTabBar)
                    if bar.parent() is window and bar.isVisible() and bar.count()]
        assert not leftover, [[b.tabText(i) for i in range(b.count())] for b in leftover]

        window.workspace.select(0)
        qapp.processEvents()
        assert window.dock_project.isVisible()
    finally:
        window.close()
