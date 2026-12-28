"""Choosing the interaction backend from the Analyse menu, and what that changes.

The choice has to survive a restart, it has to reach the panel that runs the analysis, and it
must not quietly relabel a result that an earlier backend produced.
"""

from __future__ import annotations

import pytest
from PySide6.QtCore import QSettings

from mds.chem import interactions, plip_backend
from mds.gui.main_window import MainWindow


@pytest.fixture(autouse=True)
def _restore_preference():
    """Leave the module-level preference as it was found, whatever a test sets."""
    before = interactions.preferred_backend()
    yield
    interactions.set_preferred_backend(before)


@pytest.fixture
def window(qapp, settings):
    w = MainWindow(settings, use_viewer=False, restore_session=False)
    yield w
    w.close()


def test_every_backend_has_a_menu_entry_and_automatic_is_the_default(window):
    for key in ("auto", *interactions.BACKENDS):
        assert window.actions_[f"analyse.backend.{key}"].isCheckable()
    assert window.actions_["analyse.backend.auto"].isChecked()
    assert interactions.preferred_backend() == "auto"


def test_a_backend_whose_libraries_are_missing_is_shown_disabled_not_hidden(window):
    """The menu is also the answer to "why can I not use PLIP here?"."""
    for name in interactions.BACKENDS:
        action = window.actions_[f"analyse.backend.{name}"]
        if interactions.backend_available(name):
            assert action.isEnabled()
            assert "not installed" not in action.text()
        else:
            assert not action.isEnabled()
            assert "not installed" in action.text()


def test_the_bundled_fallback_is_always_offered(window):
    assert window.actions_["analyse.backend.distance"].isEnabled()


def test_automatic_is_not_treated_as_a_backend_of_its_own(window):
    """"auto" is not in BACKENDS, so asking whether it is installed answers no."""
    automatic = window.actions_["analyse.backend.auto"]
    assert automatic.isEnabled()
    assert "not installed" not in automatic.text()


def test_the_submenu_lists_automatic_then_every_backend(window):
    analyse = next(action for action in window.menuBar().actions()
                   if "Analyse" in action.text())
    submenu = next(action.menu() for action in analyse.menu().actions()
                   if action.menu() is not None and "Backend" in action.text())
    entries = [action.text().replace("&", "") for action in submenu.actions()
               if not action.isSeparator()]

    assert entries[0].startswith("Automatic")
    assert len(entries) == 1 + len(interactions.BACKENDS)
    assert any(entry.startswith("PLIP") for entry in entries)
    assert any(entry.startswith("Distance-based") for entry in entries)


def test_picking_a_backend_reaches_the_panel_that_runs_the_analysis(window):
    window.set_interaction_backend("distance")

    panel = window.results_panel.interactions_panel
    assert interactions.resolve_backend() == "distance"
    assert "distance-based" in panel.analyse_btn.text()
    assert "distances alone" in panel.analyse_btn.toolTip()


def test_switching_back_to_automatic_restores_the_best_installed_backend(window):
    window.set_interaction_backend("distance")
    window.set_interaction_backend("auto")

    expected = interactions.available_backends()[0]
    assert interactions.resolve_backend() == expected
    assert interactions.BACKEND_NAMES[expected] in window.results_panel.interactions_panel.analyse_btn.text()


def test_the_choice_is_remembered_across_a_restart(qapp, tmp_path):
    path = str(tmp_path / "settings.ini")
    first = MainWindow(QSettings(path, QSettings.Format.IniFormat), use_viewer=False,
                       restore_session=False)
    try:
        first.set_interaction_backend("distance")
    finally:
        first.close()

    interactions.set_preferred_backend("auto")        # as a fresh process would start
    second = MainWindow(QSettings(path, QSettings.Format.IniFormat), use_viewer=False,
                        restore_session=False)
    try:
        assert interactions.preferred_backend() == "distance"
        assert second.actions_["analyse.backend.distance"].isChecked()
    finally:
        second.close()


def test_a_remembered_backend_that_is_no_longer_installed_still_leaves_a_working_panel(
        qapp, tmp_path, monkeypatch):
    path = str(tmp_path / "settings.ini")
    settings = QSettings(path, QSettings.Format.IniFormat)
    settings.setValue("interactions/backend", "plip")
    settings.sync()
    monkeypatch.setattr(plip_backend, "plip_available", lambda: False)

    window = MainWindow(QSettings(path, QSettings.Format.IniFormat), use_viewer=False,
                       restore_session=False)
    try:
        assert interactions.preferred_backend() == "plip", "the choice is still remembered"
        assert interactions.resolve_backend() != "plip", "but something that runs is used"
        assert window.results_panel.interactions_panel.analyse_btn.isEnabled()
    finally:
        window.close()


def test_switching_backend_does_not_relabel_a_result_an_earlier_backend_produced(window):
    """The caveat on screen describes the rules that were actually applied to those numbers."""
    from mds.chem.interactions import InteractionResult, ResidueInteractions

    panel = window.results_panel.interactions_panel
    outcome = _outcome()
    panel.set_pose(outcome, 0)
    result = InteractionResult([ResidueInteractions("ASP189:A", ["H-bond (ligand donor)"])],
                               None, 1, [], backend="distance",
                               caveat="Distance-based candidates only.")
    panel._ready(outcome, 0, result)
    assert panel.caveat.text().startswith("Distance-based")

    window.set_interaction_backend("auto")

    assert panel.caveat.text().startswith("Distance-based"), \
        "the result still came from the distance backend"


def _outcome():
    from mds.chem.workflow import LigandOutcome, Pose

    return LigandOutcome("phenol", "ok", poses=[Pose(1, -5.0, 0, 0, "")])
