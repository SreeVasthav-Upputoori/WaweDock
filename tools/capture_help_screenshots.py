"""Capture the screenshots used by ``docs/help-guide.md`` from the running application.

Every image here is a photograph of WaweDock doing the thing the guide describes,
taken from one real project: 3PTB prepared, four ligands from the sample set docked
against the benzamidine site with AutoDock Vina, and the contacts classified by the
installed interaction backend. No screen is staged and no number is written by hand.

The hard parts are the same two that ``tools/make_demo.py`` solves, so its machinery
is reused rather than copied:

* ``QWidget.grab()`` may not include the QtWebEngine viewport, in which case the 3D
  canvas has to be read separately and pasted into place (``Composite``).
* The viewer's JavaScript is asynchronous, and its drawing surface resizes a beat
  after Qt's layout does, so a frame taken too early is torn (``Pump``, ``_settle``).

Usage::

    .\\.venv\\Scripts\\python.exe tools\\capture_help_screenshots.py --reuse-run

``--reuse-run`` reopens the cached docking run in ``docs/demo/run`` instead of docking
again. Without it the tool prepares and docks for real, which needs AutoDock Vina and
takes a few minutes. A shot that cannot be taken is reported as a failure; nothing is
substituted for it.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

from make_demo import (Composite, Pump, _only, _settle, build_window, ensure_reference,
                       ensure_state, stable_view)

#: Where the images live. The application ships them (Help > User Guide reads
#: mds/assets/help-guide.html beside them), and docs/help-guide.md points at the same
#: files rather than keeping a second copy of every picture in the repository.
OUT = ROOT / "mds" / "assets" / "help-images"

#: Guide images are read at a column width, not at full screen resolution. The window is
#: captured at twice its logical size on this display; saving that unscaled puts about a
#: megabyte and a half of PNG per picture into the repository for detail no reader sees.
TARGET_WIDTH = 1600

#: The entry used for the fetch window. It has no legacy PDB file at the RCSB, so the
#: picture shows the mmCIF download and conversion the guide describes, rather than a
#: plain download that would illustrate only half of it.
FETCH_ID = "6QZ9"


def _save(image, name: str) -> Path:
    path = OUT / name
    if image.width() > TARGET_WIDTH:
        image = image.scaledToWidth(TARGET_WIDTH, Qt.TransformationMode.SmoothTransformation)
    if not image.save(str(path), "PNG"):
        raise RuntimeError(f"Could not write {path}")
    return path


def ensure_ligands(window, pump) -> None:
    """Prepare the ligands if reopening the project did not bring them back.

    A reopened project restores the receptor, the box and the docked poses, but not the
    prepared ligand files, so the Ligand Preparation step reads "0/4 prepared" and the
    readiness line still asks for them. Preparing them again is quick, and it is the
    state the guide describes, so the pictures are taken of a project that really is
    ready to dock rather than of one that only looks it.
    """
    c = window.controller
    if not c.entries or c.prepared:
        return
    print("  preparing the ligands (a reopened project does not restore them)")
    done: list = []
    c.ligands_prepared.connect(done.append)
    c.prepare_ligands(ionize="simple", n_conformers=1, seed=3)
    pump.until(lambda: bool(done), 900, "ligand preparation")
    print(f"    prepared: {[p.name for p in c.prepared]}")


def _native(controller):
    """Benzamidine's outcome: the ligand with a crystal pose in this structure."""
    outcomes = controller.outcomes
    return next((o for o in outcomes if o.name.startswith("benzamidine")),
                max(outcomes, key=lambda o: len(o.poses)))


def _thin_protein(window, viewer) -> None:
    """Leave one receptor on screen, drawn as lines.

    The pose shots come after the editing shot, which brings the editable source
    structure back. Two proteins are then in the viewer, and the source is the one in
    front of the pose, as a cartoon with its waters as spheres. So the source is hidden
    again here and whatever is left is thinned to lines: a contact drawn inside a ribbon
    is a contact nobody can see.
    """
    names = window.project_explorer.object_names("Proteins")
    prepared = [n for n in names if n.endswith("(prepared)")]
    for name in names:
        if prepared and name not in prepared:
            viewer.set_visible(name, False)
        else:
            viewer.set_visible(name, True)
            viewer.set_representation(name, "lines")


def _frame(ctx) -> object:
    """One composited frame of the window, retried while the canvas is mid-resize."""
    for _attempt in range(40):
        try:
            return ctx.comp.frame()
        except RuntimeError:
            ctx.pump.js(ctx.viewer, "requestViewportSync(); true")
            ctx.app.processEvents()
            time.sleep(0.02)
    raise RuntimeError("the viewer canvas never matched its rectangle")


def _park(ctx, turn: float = 0.0, zoom: float = 0.0) -> None:
    """Settle the view, then leave the camera still at a readable distance.

    ``zoom`` is 3Dmol's own factor, applied with a duration of zero so it lands at once
    rather than animating into whatever is read next: above one moves in, below one
    moves out. It is asked for explicitly per shot because framing a 25 kDa protein and
    framing the nine heavy atoms of a ligand want opposite corrections.
    """
    _settle(ctx.app, ctx.pump, ctx.viewer, 40)
    if zoom:
        ctx.pump.js(ctx.viewer, f"viewer.zoom({zoom}, 0); viewer.render(); true")
        _settle(ctx.app, ctx.pump, ctx.viewer, 20)
    view = stable_view(ctx.pump, ctx.app, ctx.viewer)
    if turn:
        from make_demo import orbit_views
        view = orbit_views(view, turns=turn, frames=2)[1]
    # A message left over from setting the project up is not part of the screen
    # being photographed, and reads as a caption on it.
    ctx.window.statusBar().clearMessage()
    ctx.pump.js(ctx.viewer, f"viewer.setView({json.dumps(view)}); viewer.render(); true")
    ctx.app.processEvents()


# ------------------------------------------------------------------------ shots
def shot_main_window(ctx):
    """The window as it looks with a structure loaded: category strip, explorer, steps."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    w.docking_panel.show_step(0)
    _only(w, w.dock_project, w.dock_docking)
    ctx.hide_results()
    viewer.clear_box()
    viewer.clear_interactions()
    viewer.set_color_scheme(ctx.structure, "spectrum")
    viewer.zoom_to(ctx.structure)
    _park(ctx)


def shot_selection(ctx):
    """Selection & Cleanup and Properties, the panels the editing section names."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    _only(w, w.dock_selection, w.dock_properties)
    w.dock_selection.raise_()
    viewer.clear_box()
    viewer.clear_interactions()
    # Selection and editing act on the editable source structure, so the picture is taken
    # of that, with a few pocket residues picked: with nothing selected every control in
    # the panel is greyed out and the picture shows none of what it does.
    w.actions_["edit.show_structure"].trigger()
    ctx.app.processEvents()
    source = next((n for n in w.project_explorer.object_names("Proteins")
                   if not n.endswith("(prepared)")), None)
    if source:
        viewer.set_selection({source: [{"chain": "A", "resi": resi}
                                       for resi in (189, 190, 195, 213, 215)]})
        ctx.app.processEvents()
        viewer.zoom_to(source)
    _park(ctx, zoom=1.6)


def shot_diagnostics(ctx):
    """Prepare Receptor: Diagnostics, where the structural issues are listed."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    w.docking_panel.show_step(0)
    _only(w, w.dock_health, w.dock_docking)
    w.dock_health.raise_()
    health = w.health_panel
    if health.issues.count() == 0 and health.check_btn.isEnabled():
        health.check_btn.click()
        ctx.pump.until(lambda: health.issues.count() > 0 or "no " in health.summary.text().lower(),
                       600, "the protein check")
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _park(ctx)


def shot_receptor(ctx):
    """Step 1 with its advanced settings open and the preparation report beside it."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    w.docking_panel.show_step(0)
    _only(w, w.dock_docking)
    ctx.open_advanced(0)
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _park(ctx)


def shot_ligands(ctx):
    """Step 2 with the four prepared ligands listed and its advanced settings open."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(1)
    w.docking_panel.show_step(1)
    _only(w, w.dock_project, w.dock_docking)
    ctx.open_advanced(1)
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _park(ctx)


def shot_box(ctx):
    """Step 3 with the box drawn around the site and its check underneath."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(1)
    w.category_bar.select(2)
    w.docking_panel.show_step(2)
    _only(w, w.dock_docking)
    ctx.hide_results()
    box = w.controller.box
    if box is None:
        raise RuntimeError("the project has no docking box")
    viewer.clear_interactions()
    viewer.show_box(box.center, box.size, "ok")
    viewer.zoom_to(ctx.structure)
    _park(ctx, turn=0.12, zoom=1.45)


def shot_run(ctx):
    """Step 4: the search settings and the readiness line that gates Run Docking."""
    w, viewer = ctx.window, ctx.viewer
    w.workspace.select(1)
    w.category_bar.select(2)
    w.docking_panel.show_step(3)
    _only(w, w.dock_docking)
    ctx.open_advanced(3)
    box = w.controller.box
    if box is not None:
        viewer.show_box(box.center, box.size, "ok")
    viewer.zoom_to(ctx.structure)
    _park(ctx)


def shot_results(ctx):
    """The Interactions screen: the ranked poses and the score chart."""
    w = ctx.window
    w.workspace.select(2)
    w.category_bar.select(3)
    _only(w)
    panel = w.results_panel
    panel.show()
    panel.analysis_tabs.setCurrentWidget(panel.score_chart)
    # The chart needs the larger share: at an even split its axis labels are cut off.
    panel.splitter.setSizes([360, 600])
    ctx.viewer.clear_box()
    _park(ctx)


def shot_contacts(ctx):
    """The Contacts tab: the distance-based contact preview for the selected pose."""
    w = ctx.window
    w.workspace.select(2)
    w.category_bar.select(3)
    _only(w)
    panel = w.results_panel
    panel.select_pose(_native(w.controller), 0)
    panel.analysis_tabs.setCurrentWidget(panel.contacts.parentWidget())
    panel.splitter.setSizes([520, 440])
    ctx.app.processEvents()
    ctx.pump.until(lambda: panel.contacts.rowCount() > 0, 300, "the contact preview")
    ctx.viewer.clear_box()
    _thin_protein(w, ctx.viewer)
    ctx.frame_pose()
    _park(ctx, zoom=0.5)


def shot_interactions(ctx):
    """Classified contacts: dashed sticks, the residues they land on, and the table."""
    panel, tab = ctx.classify()
    tab.show_3d.setChecked(True)
    tab.labels.setChecked(True)
    tab.residues.setChecked(True)
    panel.splitter.setSizes([420, 540])
    ctx.app.processEvents()
    ctx.frame_pose()
    _park(ctx, zoom=0.5)


def shot_diagram(ctx):
    """The 2D diagram pane, given most of the panel."""
    panel, tab = ctx.classify()
    tab.show_3d.setChecked(False)
    tab.residues.setChecked(False)
    panel.splitter.setSizes([260, 700])
    tab.table.setMaximumHeight(120)
    ctx.app.processEvents()
    for _ in range(120):
        ctx.app.processEvents()
        time.sleep(0.02)
    ctx.restore.append(lambda: tab.table.setMaximumHeight(16777215))


def shot_poselab(ctx):
    """PoseLab: every docked pose measured against the reference binding mode."""
    w = ctx.window
    panel = ctx.rank()
    if panel.table.rowCount():
        panel.table.selectRow(0)
    _only(w)
    ctx.app.processEvents()
    ctx.frame_pose()
    _park(ctx)


def shot_pharmacophore(ctx):
    """The Pharmacophore tab, with the features derived from the reference pose."""
    w = ctx.window
    ctx.rank()
    lab = w.poselab_panel
    lab.tabs.setCurrentWidget(lab.pharmacophore_panel)
    pharm = lab.pharmacophore_panel
    # Deriving reads the pose selected in the results table. Making that selection here
    # is the same call a click makes, and without it the button only prints a hint.
    lab.set_pose(_native(w.controller), 0)
    ctx.app.processEvents()
    if pharm.features.rowCount() == 0:
        pharm.derive_btn.click()
        ctx.pump.until(lambda: pharm.features.rowCount() > 0, 300, "the pharmacophore")
    if pharm.matches.rowCount() == 0 and pharm.score_btn.isEnabled():
        pharm.score_btn.click()
        ctx.pump.until(lambda: pharm.matches.rowCount() > 0 and pharm.score_btn.isEnabled(),
                       600, "the pharmacophore scores")
    # Without this the features are a table beside an empty viewport.
    pharm.show_in_viewer.setChecked(True)
    _only(w)
    ctx.app.processEvents()
    ctx.frame_pose()
    _park(ctx)


def shot_fetch(ctx):
    """The floating window a fetch puts on screen, during a real download.

    Taken last, because it replaces the structure in the window. The dialog is a window
    of its own, so it returns its own grab rather than letting the main window be
    captured around it.
    """
    from mds.gui.progress import JobProgressDialog
    from mds.project import Project

    w, pump = ctx.window, ctx.pump
    folder = Path(ctx.holder) / "fetch"
    w.controller.set_project(Project.create(folder))
    ctx.app.processEvents()
    w.controller.fetch_pdb(FETCH_ID)
    pump.until(lambda: bool(w.findChildren(JobProgressDialog)), 60, "the fetch window")
    dialog = w.findChildren(JobProgressDialog)[-1]
    # Wait for the download step, so the window is caught saying something rather than
    # in the blank moment between opening and its first message.
    pump.until(lambda: "download" in dialog.step.text().lower()
               or "convert" in dialog.step.text().lower(), 180, "the download to start")
    for _ in range(40):
        ctx.app.processEvents()
        time.sleep(0.02)
    image = dialog.grab().toImage()
    dialog.cancel_button.click()
    ctx.app.processEvents()
    return image


SHOTS = (
    ("help-main-window.png", shot_main_window),
    ("help-selection.png", shot_selection),
    ("help-diagnostics.png", shot_diagnostics),
    ("help-receptor.png", shot_receptor),
    ("help-ligands.png", shot_ligands),
    ("help-box.png", shot_box),
    ("help-run.png", shot_run),
    ("help-results.png", shot_results),
    ("help-contacts.png", shot_contacts),
    ("help-interactions.png", shot_interactions),
    ("help-diagram.png", shot_diagram),
    ("help-poselab.png", shot_poselab),
    ("help-pharmacophore.png", shot_pharmacophore),
    ("help-fetch.png", shot_fetch),
)


class Ctx:
    """The window, plus the few stateful set-ups more than one shot needs."""

    def __init__(self, app, window, pump, holder):
        self.app, self.window, self.pump = app, window, pump
        self.viewer = window.viewer
        self.holder = holder
        self.comp = Composite(window, self.viewer, pump)
        self.comp.composite = True
        self.structure = (window.controller.source_pdb.stem
                          if window.controller.source_pdb else "3PTB")
        self._classified = None
        self._ranked = None
        #: Undo callbacks for the few shots that move a widget to take their picture.
        self.restore: list = []

    def hide_results(self) -> None:
        """Hide the docked poses, so the setting-up screens show the starting point."""
        names = json.loads(self.pump.js(self.viewer, "JSON.stringify(Object.keys(objects))"))
        for name in names:
            if name.startswith("pose:") or name.endswith(": ok"):
                self.viewer.set_visible(name, False)

    def open_advanced(self, step: int) -> None:
        """Expand a step's Advanced Settings, so the picture shows the named fields."""
        from PySide6.QtWidgets import QToolButton
        page = self.window.docking_panel.step_pages[step]
        for button in page.findChildren(QToolButton):
            if button.text() == "Advanced Settings" and not button.isChecked():
                button.click()
        self.app.processEvents()

    def detect(self) -> bool:
        return self.comp.detect()

    def frame_pose(self) -> None:
        """Point the camera at the docked pose, which is what these screens are about.

        Fit frames the reference together with the pose, and from a half-width viewport
        that still leaves a 25 kDa protein in the picture with the ligand a few pixels
        across.
        """
        names = json.loads(self.pump.js(self.viewer, "JSON.stringify(Object.keys(objects))"))
        target = next((n for n in names if n.startswith("pose:")), None)
        if target:
            self.viewer.zoom_to(target)
            self.app.processEvents()

    def classify(self):
        """The Interactions screen with benzamidine's best pose classified."""
        w = self.window
        w.workspace.select(2)
        w.category_bar.select(3)
        _only(w)
        panel = w.results_panel
        tab = panel.interactions_panel
        panel.review_bar.hide_protein.setChecked(False)
        self.viewer.clear_box()
        _thin_protein(w, self.viewer)
        panel.select_pose(_native(w.controller), 0)
        panel.analysis_tabs.setCurrentWidget(tab)
        if not tab._contacts:
            tab.analyse_btn.click()
            self.pump.until(lambda: bool(tab._contacts), 900, "the interaction analysis")
            print(f"    {len(tab._contacts)} contacts classified")
        # Van der Waals contacts cover most of the interface and would bury the pose in
        # labels. They stay in the table; they are left out of the picture.
        if "VdWContact" in tab.legend._boxes:
            tab.legend._boxes["VdWContact"].setChecked(False)
        self.app.processEvents()
        return panel, tab

    def rank(self):
        """PoseLab with every pose compared against the co-crystal reference."""
        w = self.window
        w.workspace.select(3)
        w.category_bar.select(4)
        _only(w)
        w.results_panel.review_bar.hide_protein.setChecked(True)
        self.viewer.clear_box()
        self.viewer.clear_interactions()
        lab = w.poselab_panel
        lab.tabs.setCurrentWidget(lab.consistency_panel)
        panel = lab.consistency_panel
        position = panel.reference.findData("crystal")
        if position >= 0:
            panel.reference.setCurrentIndex(position)
        if panel.table.rowCount() == 0:
            panel.compare_btn.click()
            self.pump.until(lambda: panel.table.rowCount() > 0 and panel.compare_btn.isEnabled(),
                            1800, "the pose comparison")
            print(f"    {panel.table.rowCount()} poses ranked")
        w.results_panel.review_bar.fit.click()
        return panel


def capture(args) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    holder = tempfile.TemporaryDirectory(prefix="wawedock-help-")
    started = time.monotonic()

    print("Building the window")
    app, window, pump = build_window(Path(holder.name))
    print(f"  device pixel ratio {window.devicePixelRatioF()}, "
          f"window {window.width()}x{window.height()} logical")

    ensure_state(window, pump, args.reuse_run)
    ensure_ligands(window, pump)
    ensure_reference(window, pump)
    ctx = Ctx(app, window, pump, holder.name)

    detected = False
    failures = []
    for name, build in SHOTS:
        print(f"{name}")
        try:
            # A shot composes the screen and usually leaves the capture to the loop.
            # Only the fetch window, which is a window of its own, returns an image.
            image = build(ctx)
            if image is None:
                if not detected:
                    # Detection has to wait for a screen to be composed: an empty
                    # viewport is a flat fill whether or not the grab caught it.
                    direct = ctx.detect()
                    detected = True
                    print(f"  grab() {'includes' if direct else 'does NOT include'} "
                          f"the 3D viewport")
                image = _frame(ctx)
        except Exception as exc:                        # noqa: BLE001
            failures.append((name, f"{type(exc).__name__}: {exc}"))
            print(f"  FAILED: {type(exc).__name__}: {exc}")
            continue
        finally:
            while ctx.restore:
                ctx.restore.pop()()
        path = _save(image, name)
        print(f"  {path.relative_to(ROOT)}  {path.stat().st_size / 1e3:.0f} kB")

    window.close()
    app.processEvents()
    holder.cleanup()

    print("\n" + "=" * 68)
    print(f"{len(SHOTS) - len(failures)}/{len(SHOTS)} images in "
          f"{time.monotonic() - started:.0f}s -> {OUT.relative_to(ROOT)}")
    if failures:
        print("NOT CAPTURED (nothing was substituted for them):")
        for name, why in failures:
            print(f"  {name}: {why}")
    print("=" * 68)
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse-run", action="store_true",
                        help="reopen the cached docking run in docs/demo/run instead of docking again")
    parser.add_argument("--only", action="append", default=None,
                        help="capture only these images, by file name; may be repeated")
    args = parser.parse_args(argv)
    if args.only:
        wanted = set(args.only)
        missing = wanted - {name for name, _ in SHOTS}
        if missing:
            raise SystemExit(f"No such shot: {', '.join(sorted(missing))}")
        globals()["SHOTS"] = tuple(s for s in SHOTS if s[0] in wanted)
    return capture(args)


if __name__ == "__main__":
    raise SystemExit(main())
