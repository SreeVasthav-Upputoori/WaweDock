"""Shared test fixtures. Tests run headless via Qt's 'offscreen' platform."""

from __future__ import annotations

import os
import time
from collections.abc import Callable

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from PySide6.QtCore import QCoreApplication, QEvent, QSettings, Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402


@pytest.fixture(scope="session")
def qapp() -> QApplication:
    """The application, started the way ``mds.app`` starts the real one.

    The shared-OpenGL-contexts attribute has to be set before the application
    exists, and the WebEngine viewer needs it: without it the 3D view loses its
    GL context when the window is resized and never gets it back, which the
    product never does because ``mds.app`` sets the attribute.
    """
    existing = QApplication.instance()
    if existing is not None:
        return existing
    QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    return QApplication([])


@pytest.fixture(autouse=True)
def _destroy_widgets_after_each_test():
    """Destroy the widgets a test leaves behind.

    ``qapp`` is session scoped, so every widget a test creates stays registered
    with that one QApplication until it is destroyed. Closing a window only
    hides it: the C++ object lives on. Each main window is ~700 widgets, so the
    suite used to accumulate five figures of them. Qt propagates an
    application-wide palette or stylesheet change to every live widget and that
    cost grows quadratically (20k widgets took ~37s against 0s when clean), so
    the one test that switches theme stalled the whole run.

    Autouse fixtures are set up first and therefore torn down last, so this runs
    after each test's own window and panel fixtures have closed their widgets.
    """
    app = QApplication.instance()
    # Keep strong references, so these ids cannot be recycled by a new widget.
    before = list(QApplication.topLevelWidgets()) if app is not None else []
    before_ids = {id(widget) for widget in before}

    yield

    if QApplication.instance() is None:
        return
    for widget in QApplication.topLevelWidgets():
        if id(widget) in before_ids:
            continue
        try:
            # Not close(): that would re-run MainWindow.closeEvent (project save,
            # "Jobs Running" prompt) after the test's own fixture already closed it.
            widget.deleteLater()
        except RuntimeError:
            continue  # already destroyed on the C++ side
    # deleteLater() only queues the deletion; drain it before the next test.
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    QCoreApplication.processEvents()


# MainWindow.closeEvent asks this before exiting while background jobs run.
_JOBS_RUNNING_TITLE = "Jobs Running"


@pytest.fixture(autouse=True)
def _no_blocking_message_boxes(monkeypatch):
    """Keep a modal QMessageBox from blocking the headless run.

    Under the offscreen platform nobody can answer a modal dialog, so one that
    opens blocks the run with no error. That happened when a window
    was closed while its start-up chemistry check was still running: closeEvent
    asked "Jobs Running ... Cancel them and exit?" and waited.

    That prompt is answered Yes, as a user closing the app would: closeEvent then
    cancels the jobs and waits for them with a bounded timeout. Any other message
    box a test did not patch for itself returns at once and fails the test with
    the dialog's title. A test that patches QMessageBox itself overrides this.
    """
    unexpected: list[str] = []

    def _fake(kind):
        def dialog(parent=None, title="", text="", *args, **kwargs):
            if kind == "question" and title == _JOBS_RUNNING_TITLE:
                return QMessageBox.StandardButton.Yes
            unexpected.append(f"QMessageBox.{kind}({title!r}): {text}")
            return QMessageBox.StandardButton.NoButton
        return staticmethod(dialog)

    for kind in ("question", "warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, kind, _fake(kind))

    yield

    if unexpected:
        pytest.fail("Unexpected modal dialog during a headless test:\n" + "\n".join(unexpected))


@pytest.fixture
def settings(tmp_path) -> QSettings:
    """Isolated INI-file settings so tests never touch the user's registry."""
    return QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)


def wait_until(predicate: Callable[[], bool], timeout: float = 5.0) -> bool:
    """Process Qt events until ``predicate`` is true or the timeout expires."""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        QCoreApplication.processEvents()
        if predicate():
            return True
        time.sleep(0.01)
    return False


def review_screens(controller):
    """Build the Interactions and PoseLab screens wired as ``MainWindow`` wires them.

    The two screens are separate widgets but one review: PoseLab follows the pose
    picked in Interactions. Tests that exercise either one need both connected,
    and this is the single place that mirrors the window's wiring so the tests
    cannot drift from it.
    """
    from mds.gui.panels.poselab_panel import PoseLabPanel
    from mds.gui.panels.results_panel import ResultsPanel

    results = ResultsPanel(controller)
    poselab = PoseLabPanel(controller)
    results.pose_selected.connect(poselab.set_pose)
    results.pose_cleared.connect(poselab.clear_pose)
    results.selection_changed.connect(poselab.set_comparison_rows)
    poselab.pose_requested.connect(results.select_pose)
    results.poselab = poselab          # test handle; the window keeps them side by side
    return results
