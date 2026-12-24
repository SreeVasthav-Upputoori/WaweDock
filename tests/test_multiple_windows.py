"""Several windows at once.

A window is a study of its own: its own project, viewer, jobs and docks. The
tests here pin what that independence has to mean, including what happens when
two of them hold the same project folder.
"""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QMessageBox

from mds.gui import windows
from mds.gui.main_window import MainWindow
from mds.project import Project


@pytest.fixture
def opened(qapp, settings):
    """Windows opened through the registry, all closed again afterwards."""
    made: list[MainWindow] = []

    def open_one() -> MainWindow:
        window = windows.open_window(settings, use_viewer=False)
        made.append(window)
        return window

    yield open_one
    for window in reversed(made):
        window.close()
    for window in list(windows.windows()):
        windows.forget(window)



def test_a_second_window_is_a_study_of_its_own(opened):
    first, second = opened(), opened()
    assert first is not second
    assert first.controller is not second.controller
    assert first.job_runner is not second.job_runner, \
        "jobs started in one window must not be cancelled by closing the other"
    assert first.project_explorer is not second.project_explorer
    assert windows.windows() == [first, second]


def test_only_the_first_window_owns_the_saved_session(opened):
    first, second = opened(), opened()
    assert first._owns_session and not second._owns_session, \
        "a second window restoring the session would open exactly on top of the first"
    assert windows.owns_session(first) and not windows.owns_session(second)


def test_a_new_window_is_offset_from_the_one_that_opened_it(opened):
    first = opened()
    first.setGeometry(100, 100, 900, 700)
    second = first._new_window()
    try:
        assert second.geometry().topLeft() != first.geometry().topLeft()
    finally:
        second.close()


def test_closing_a_window_leaves_the_others_running(opened):
    first, second = opened(), opened()
    second.close()
    assert windows.windows() == [first]
    assert first.job_runner.active_count() == 0 and first.isEnabled()
    assert first.controller.add_smiles("CCO", "ethanol"), \
        "the surviving window must still work after its neighbour closes"


def test_the_window_menu_lists_what_is_open(opened):
    first, second = opened(), opened()
    first._refresh_open_windows_menu()
    labels = [a.text() for a in first.open_windows_menu.actions()]
    assert len(labels) == 2
    assert [a.isChecked() for a in first.open_windows_menu.actions()] == [True, False]
    assert second in windows.windows()


def test_a_project_open_twice_is_found(opened, tmp_path):
    first, second = opened(), opened()
    project = Project.create(tmp_path / "shared")
    first.controller.set_project(project)
    assert windows.holders_of(project.root) == [first]
    second.controller.set_project(Project.open(project.root))
    assert windows.holders_of(project.root) == [first, second]


def test_a_shared_project_keeps_the_previous_file_when_it_saves(opened, tmp_path):
    # Both windows write project.json, so the one that saves last would replace
    # the other's work. The previous file has to survive under a timestamp.
    project = Project.create(tmp_path / "shared")
    project.state["marker"] = "first window"
    project.save()
    again = Project.open(project.root)
    again.state["marker"] = "second window"
    backup = again.save(keep_previous=True)
    assert backup is not None and backup.exists()
    import json
    assert json.loads(backup.read_text(encoding="utf-8"))["marker"] == "first window"
    assert json.loads((project.root / "project.json").read_text(encoding="utf-8"))["marker"] \
        == "second window"
    assert project.save() is None, "a project only one window holds needs no backup"


def test_opening_a_shared_project_warns_first(opened, tmp_path, monkeypatch):
    first, second = opened(), opened()
    project = Project.create(tmp_path / "shared")
    first.controller.set_project(project)
    asked = []
    monkeypatch.setattr(QMessageBox, "warning",
                        lambda *a, **k: asked.append(a[2]) or QMessageBox.StandardButton.Cancel)
    assert second._confirm_shared_project(Project.open(project.root)) is False
    assert asked and "open in 1 other window" in asked[0]
