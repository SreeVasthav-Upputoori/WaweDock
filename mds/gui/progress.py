"""A floating window that shows one background job while it runs.

Used where the application does several steps on the user's behalf and the steps are worth
seeing: fetching an entry from the PDB can turn into downloading a 200 MB mmCIF file and
converting it, and a window that reports nothing for a minute reads as a hung application.

The window never asks anything. It reports, it offers a way out, and it closes itself when
the job ends. It is deliberately modeless: the rest of the application stays usable, and the
action that started the job is the one responsible for not starting a second.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtGui import QColor, QConicalGradient, QPainter, QPen
from PySide6.QtWidgets import (QDialog, QHBoxLayout, QLabel, QProgressBar, QPushButton,
                               QSizePolicy, QVBoxLayout, QWidget)

from mds.gui.theme import BRAND, INK


class BusySpinner(QWidget):
    """A ring that turns while work is happening.

    A moving thing is the part of this window that says "still running" at a glance; the
    progress bar says how far, which is not the same question. It stops itself when hidden
    so a window left open behind another costs nothing.
    """

    def __init__(self, diameter: int = 26, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._diameter = diameter
        self._angle = 0
        self.setFixedSize(diameter, diameter)
        self._timer = QTimer(self)
        self._timer.setInterval(40)
        self._timer.timeout.connect(self._step)

    def _step(self) -> None:
        self._angle = (self._angle + 9) % 360
        self.update()

    def showEvent(self, event) -> None:      # noqa: N802 - Qt's own name
        super().showEvent(event)
        self._timer.start()

    def hideEvent(self, event) -> None:      # noqa: N802 - Qt's own name
        self._timer.stop()
        super().hideEvent(event)

    def paintEvent(self, event) -> None:     # noqa: N802 - Qt's own name
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        width = max(2.5, self._diameter / 9)
        inset = width / 2 + 1
        box = self.rect().adjusted(int(inset), int(inset), -int(inset), -int(inset))
        painter.setPen(QPen(QColor(BRAND).lighter(185), width, Qt.PenStyle.SolidLine,
                            Qt.PenCapStyle.RoundCap))
        painter.drawArc(box, 0, 360 * 16)
        gradient = QConicalGradient(self.rect().center(), -self._angle)
        gradient.setColorAt(0.0, QColor(BRAND))
        gradient.setColorAt(0.75, QColor(BRAND).lighter(185))
        painter.setPen(QPen(gradient, width, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap))
        painter.drawArc(box, -self._angle * 16, 110 * 16)


class JobProgressDialog(QDialog):
    """Follows one job by id and closes when that job ends.

    Connects to the runner rather than to the thing that started the job, so it reports what
    actually happened: a failure closes it with the failure shown by whoever raised it, and
    cancelling here cancels the work rather than only hiding the window.
    """

    cancelled = Signal()

    def __init__(self, runner, job_id: int, title: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._runner = runner
        self._job_id = job_id
        self.setWindowTitle(title)
        self.setWindowFlag(Qt.WindowType.WindowContextHelpButtonHint, False)
        self.setMinimumWidth(430)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(20, 18, 20, 16)
        outer.setSpacing(12)

        head = QHBoxLayout()
        head.setSpacing(14)
        self.spinner = BusySpinner(26, self)
        head.addWidget(self.spinner, 0, Qt.AlignmentFlag.AlignTop)
        headings = QVBoxLayout()
        headings.setSpacing(3)
        self.heading = QLabel(title)
        self.heading.setStyleSheet(f"font-weight:600;font-size:13px;color:{INK};")
        self.step = QLabel("Starting")
        self.step.setWordWrap(True)
        self.step.setStyleSheet("font-size:12px;")
        self.step.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Minimum)
        headings.addWidget(self.heading)
        headings.addWidget(self.step)
        head.addLayout(headings, 1)
        outer.addLayout(head)

        self.bar = QProgressBar()
        self.bar.setRange(0, 100)
        self.bar.setTextVisible(False)
        self.bar.setFixedHeight(8)
        outer.addWidget(self.bar)

        #: Shown only when the job has something the user would not otherwise know, such as
        #: an entry that had to be converted from mmCIF.
        self.detail = QLabel()
        self.detail.setWordWrap(True)
        self.detail.setStyleSheet("font-size:12px;color:#4A4C52;")
        self.detail.hide()
        outer.addWidget(self.detail)

        buttons = QHBoxLayout()
        buttons.addStretch(1)
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.clicked.connect(self._cancel)
        buttons.addWidget(self.cancel_button)
        outer.addLayout(buttons)

        runner.job_progress.connect(self._progress)
        runner.job_finished.connect(self._ended)
        runner.job_failed.connect(self._ended)
        runner.job_cancelled.connect(self._cancelled)

    # ------------------------------------------------------------------ the job talks
    def _progress(self, job_id: int, percent: int, message: str) -> None:
        if job_id != self._job_id:
            return
        if percent < 0:
            self.bar.setRange(0, 0)          # indeterminate: working, length unknown
        else:
            self.bar.setRange(0, 100)
            self.bar.setValue(max(0, min(100, int(percent))))
        if message:
            self.step.setText(message)

    def say(self, text: str) -> None:
        """Add a line the job itself cannot know to phrase, such as what happens next."""
        self.detail.setText(text)
        self.detail.setVisible(bool(text))

    def _ended(self, job_id: int, _payload=None) -> None:
        if job_id == self._job_id:
            self.close()

    def _cancelled(self, job_id: int) -> None:
        self._ended(job_id)

    # ------------------------------------------------------------------ the user talks
    def _cancel(self) -> None:
        self.cancel_button.setEnabled(False)
        self.step.setText("Cancelling")
        self._runner.cancel(self._job_id)
        self.cancelled.emit()

    def closeEvent(self, event) -> None:     # noqa: N802 - Qt's own name
        for signal, slot in ((self._runner.job_progress, self._progress),
                             (self._runner.job_finished, self._ended),
                             (self._runner.job_failed, self._ended),
                             (self._runner.job_cancelled, self._cancelled)):
            try:
                signal.disconnect(slot)
            except (RuntimeError, TypeError):   # already gone, or never connected
                pass
        super().closeEvent(event)
