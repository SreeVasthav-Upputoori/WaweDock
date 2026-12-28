"""The floating window that shows one background job running.

A window that follows one background job: it says what that job says, it offers a way out,
and it closes itself however the job ends. What is tested is that it follows the one job it
was given and no other, that it never asks the user anything, and that a fetch, which is the
work it was built for, actually puts one on screen.
"""

import pytest
from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QDialog

from mds.gui.progress import BusySpinner, JobProgressDialog


class _Runner(QObject):
    """The signals JobProgressDialog listens to, without a thread pool behind them."""

    job_progress = Signal(int, int, str)
    job_finished = Signal(int, object)
    job_failed = Signal(int, str)
    job_cancelled = Signal(int)

    def __init__(self):
        super().__init__()
        self.cancelled: list[int] = []

    def cancel(self, job_id):
        self.cancelled.append(job_id)


@pytest.fixture
def runner(qapp):
    return _Runner()


@pytest.fixture
def main_window(qapp, settings):
    from mds.gui.main_window import MainWindow
    window = MainWindow(settings, use_viewer=False)   # the viewer plays no part here
    yield window
    window.close()


@pytest.fixture
def main_window(qapp, settings):
    from mds.gui.main_window import MainWindow
    window = MainWindow(settings, use_viewer=False)   # the viewer plays no part here
    yield window
    window.close()


@pytest.fixture
def dialog(qapp, runner):
    widget = JobProgressDialog(runner, 7, "Fetching 6QZ9 from the RCSB PDB")
    widget.show()
    yield widget
    widget.close()


def test_it_shows_the_job_name_and_starts_busy(dialog):
    assert dialog.windowTitle() == "Fetching 6QZ9 from the RCSB PDB"
    assert dialog.heading.text() == "Fetching 6QZ9 from the RCSB PDB"
    assert dialog.spinner.isVisible() and dialog.spinner._timer.isActive()


def test_it_repeats_what_the_job_says_about_itself(dialog, runner):
    runner.job_progress.emit(7, 42, "Downloading 6QZ9.cif (4.0 of 9.3 MB)")
    assert dialog.step.text() == "Downloading 6QZ9.cif (4.0 of 9.3 MB)"
    assert dialog.bar.value() == 42
    runner.job_progress.emit(7, 74, "Converting the mmCIF file to PDB format")
    assert dialog.step.text() == "Converting the mmCIF file to PDB format"


def test_an_unmeasurable_step_makes_the_bar_indeterminate_rather_than_stuck(dialog, runner):
    runner.job_progress.emit(7, -1, "Downloading 3J3Q.cif (41.2 MB)")
    assert (dialog.bar.minimum(), dialog.bar.maximum()) == (0, 0), "Qt's busy bar"
    assert dialog.step.text() == "Downloading 3J3Q.cif (41.2 MB)"
    runner.job_progress.emit(7, 74, "Converting the mmCIF file to PDB format")
    assert (dialog.bar.minimum(), dialog.bar.maximum()) == (0, 100)
    assert dialog.bar.value() == 74


def test_an_unmeasurable_step_makes_the_bar_indeterminate_rather_than_stuck(dialog, runner):
    runner.job_progress.emit(7, -1, "Downloading 3J3Q.cif (41.2 MB)")
    assert (dialog.bar.minimum(), dialog.bar.maximum()) == (0, 0), "Qt's busy bar"
    assert dialog.step.text() == "Downloading 3J3Q.cif (41.2 MB)"
    runner.job_progress.emit(7, 74, "Converting the mmCIF file to PDB format")
    assert (dialog.bar.minimum(), dialog.bar.maximum()) == (0, 100)
    assert dialog.bar.value() == 74


def test_another_job_running_at_the_same_time_does_not_touch_it(dialog, runner):
    runner.job_progress.emit(7, 30, "Downloading")
    runner.job_progress.emit(9, 90, "Preparing some other receptor")
    assert dialog.step.text() == "Downloading" and dialog.bar.value() == 30
    runner.job_finished.emit(9, None)
    assert dialog.isVisible(), "a different job finishing must not close this window"


@pytest.mark.parametrize("ending", ["finished", "failed", "cancelled"])
def test_it_closes_itself_however_the_job_ends(dialog, runner, ending):
    assert dialog.isVisible()
    if ending == "finished":
        runner.job_finished.emit(7, object())
    elif ending == "failed":
        runner.job_failed.emit(7, "Traceback...")
    else:
        runner.job_cancelled.emit(7)
    assert not dialog.isVisible()


def test_cancelling_cancels_the_work_rather_than_only_hiding_the_window(dialog, runner):
    dialog.cancel_button.click()
    assert runner.cancelled == [7]
    assert not dialog.cancel_button.isEnabled(), "one press is enough"


def test_it_never_asks_the_user_anything(dialog):
    """The conversion happens without permission; this window reports, it does not ask."""
    assert not dialog.isModal(), "the rest of the application stays usable"
    buttons = [b.text() for b in dialog.findChildren(type(dialog.cancel_button))]
    assert buttons == ["Cancel"], f"a way out, and no question: {buttons}"


def test_the_standing_explanation_can_be_shown_and_hidden(dialog):
    assert not dialog.detail.isVisible()
    dialog.say("Entries too large for the PDB format are released as mmCIF only.")
    assert dialog.detail.isVisible()
    assert "mmCIF" in dialog.detail.text()
    dialog.say("")
    assert not dialog.detail.isVisible()


def test_a_closed_window_stops_listening(dialog, runner):
    runner.job_progress.emit(7, 30, "Downloading")
    dialog.close()
    runner.job_progress.emit(7, 99, "should not be delivered")
    assert dialog.bar.value() == 30 and dialog.step.text() == "Downloading"


def test_the_spinner_turns_while_visible_and_stops_when_hidden(qapp):
    spinner = BusySpinner(24)
    spinner.show()
    assert spinner._timer.isActive()
    first = spinner._angle
    spinner._step()
    assert spinner._angle != first, "a still spinner says nothing is happening"
    spinner.hide()
    assert not spinner._timer.isActive(), "a hidden window must not keep repainting"


# ------------------------------------------------------------------ wired to the window


def test_the_main_window_opens_one_for_a_fetch_and_tells_it_what_to_expect(main_window):
    window = main_window
    window.controller.fetch_started.emit(21, "6QZ9")
    dialogs = [d for d in window.findChildren(QDialog) if isinstance(d, JobProgressDialog)]
    assert len(dialogs) == 1
    assert dialogs[0].windowTitle() == "Fetching 6QZ9 from the RCSB PDB"
    assert "mmCIF" in dialogs[0].detail.text()
    dialogs[0].close()
