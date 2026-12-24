"""Open windows, and the registry that keeps them alive.

Each window is a study of its own: it owns its project, its 3D viewer, its
background jobs and its docks, so two windows never share state behind the
user's back.  The registry exists for three reasons.  A window created outside
``app`` has no other owner and Python would collect it the moment the slot that
made it returns.  The Window menu needs to list what is open.  And opening the
same project twice has to be noticed, because both windows write ``project.json``
when they close.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QSettings

#: Every open window, oldest first. The first one owns the saved session layout.
_windows: list = []

#: How far a new window is placed from the one it was opened from, so it does
#: not land exactly on top of it.
CASCADE = 32


def windows() -> list:
    """The open windows, oldest first."""
    return list(_windows)


def register(window) -> None:
    """Take a window into the registry, if it is not already in it."""
    if window not in _windows:
        _windows.append(window)


def forget(window) -> None:
    """Drop a window from the registry. Called from its ``closeEvent``."""
    if window in _windows:
        _windows.remove(window)


def owns_session(window) -> bool:
    """Whether this window reads and writes the stored session layout.

    Only the first window does. Later windows would otherwise overwrite each
    other's geometry on close, and all of them would open stacked exactly on
    top of one another on the next run.
    """
    return bool(_windows) and _windows[0] is window


def holders_of(root: Path) -> list:
    """The open windows whose project is the one in ``root``."""
    root = Path(root).resolve()
    out = []
    for window in _windows:
        project = getattr(window.controller, "project", None)
        if project is not None and Path(project.root).resolve() == root:
            out.append(window)
    return out


def open_window(settings: QSettings, log_dir: Path | None = None, *,
                use_viewer: bool = True, beside=None):
    """Open a new main window and keep it alive.

    ``beside`` is the window it was opened from: the new one is offset from it
    so both are reachable with the mouse.
    """
    from mds.gui.main_window import MainWindow
    window = MainWindow(settings, log_dir=log_dir, use_viewer=use_viewer,
                        restore_session=not _windows)
    register(window)
    if beside is not None:
        frame = beside.geometry()
        window.setGeometry(frame.translated(CASCADE, CASCADE))
    window.show()
    window.raise_()
    window.activateWindow()
    return window
