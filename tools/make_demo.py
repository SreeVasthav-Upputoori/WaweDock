"""Record a scripted WaweDock demo: an MP4 for sharing and stills for static posts.

The run is real. 3PTB is prepared, four ligands from the sample set are docked
against the BEN site with AutoDock Vina, and whatever scores come back are what
the video shows. Nothing here invents a number.

Two things make this harder than ``tools/capture_help_screenshots.py``:

* ``QWidget.grab()`` does not capture the QtWebEngine viewport. It returns the
  widget tree Qt itself painted, and the 3D view is a Chromium compositor
  surface that Qt never touches. Both existing capture tools sidestep this by
  passing ``use_viewer=False``. Here the viewport is the point, so every frame
  is composited: ``window.grab()`` for the chrome, the viewer's own canvas for
  the viewport, pasted into the viewport's rectangle.
* The viewer's JavaScript is asynchronous. ``runJavaScript`` takes a callback,
  so every read has to be pumped to completion before the frame is built.

Capture runs in two passes so captions can be reworded without docking again:
a caption-free master, then an overlay pass that reads ``captions.json``.
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from PySide6.QtCore import QPoint, QSettings, Qt
from PySide6.QtGui import QImage, QPainter
from PySide6.QtWidgets import QApplication

DATA = ROOT / "tests" / "data"
OUT = ROOT / "docs" / "demo"
RUN_CACHE = OUT / "run"

#: The four ligands this demo docks, by their name in the sample set.
LIGANDS = ("benzamidine", "aspirin", "caffeine", "ibuprofen")

#: Docking settings. Fixed seed so a re-run reproduces the same poses.
EXHAUSTIVENESS, NUM_MODES, SEED = 8, 5, 3

#: Padding in Angstrom around the BEN co-crystal ligand.
BOX_PADDING = 8.0

#: The delivered video size.
WIDTH, HEIGHT = 1920, 1080

#: The window's logical size, in 16:9. This has to fit the desktop: a window
#: asked for more than the screen holds is silently clamped, and the capture
#: then has whatever aspect ratio the screen happened to allow. On a display
#: with a device pixel ratio of 2 this is captured at 2560x1440 and comes down
#: to 1080p, so the video is supersampled rather than upscaled. The stills keep
#: the full captured resolution.
LOGICAL_WIDTH, LOGICAL_HEIGHT = 1280, 720


# --------------------------------------------------------------- event pumping
class Pump:
    """Runs the Qt loop until something a background job will eventually do."""

    def __init__(self, app: QApplication) -> None:
        self.app = app

    def until(self, test, timeout: float = 600.0, what: str = "condition") -> None:
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            self.app.processEvents()
            if test():
                return
            time.sleep(0.005)
        raise TimeoutError(f"Timed out after {timeout:.0f}s waiting for {what}")

    def js(self, viewer, code: str, timeout: float = 30.0):
        """Run JavaScript in the viewer and return its result.

        ``runJavaScript`` is asynchronous, so the only way to read a value is to
        pump the loop until the callback has fired.
        """
        box: list = []
        viewer.page().runJavaScript(code, box.append)
        self.until(lambda: bool(box), timeout, f"JavaScript: {code[:60]}")
        return box[0]


# ------------------------------------------------------------------ the capture
@dataclass
class Composite:
    """Captures one frame of the window, 3D viewport included.

    The received wisdom in this repo is that ``QWidget.grab()`` cannot capture
    the QtWebEngine viewport, which is why the other capture tools run with
    ``use_viewer=False``. That is worth testing rather than assuming: with
    high-DPI scaling on and a GPU-composited surface, Qt 6 does render the web
    view into the grab here. So the tool measures it once at startup.

    When the grab does include the viewport, it is used on its own. Pasting the
    canvas over it as well is not merely redundant: the canvas and the grab can
    disagree about scale for a moment after a dock is shown or hidden, and the
    paste then lands as a visibly torn rectangle over a frame that was already
    correct.

    When the grab does not include it, the canvas is composited in, and the
    frame is refused outright if the two disagree about size.
    """

    window: object
    viewer: object
    pump: Pump
    composite: bool = False

    def __post_init__(self) -> None:
        self.ratio = self.window.devicePixelRatioF()

    def viewport_rect(self):
        """Where the viewer sits inside the window, in captured-pixmap pixels."""
        host = self.viewer
        top_left = host.mapTo(self.window, QPoint(0, 0))
        r = self.ratio
        return (round(top_left.x() * r), round(top_left.y() * r),
                round(host.width() * r), round(host.height() * r))

    def detect(self) -> bool:
        """Decide, by looking, whether a plain grab already holds the 3D view.

        The viewport is judged captured if the pixels inside its rectangle are
        not all one colour: an uncaptured web view comes back as a single flat
        fill, while any rendered molecule has a range of colour in it.
        """
        image = self.window.grab().toImage()
        x, y, w, h = self.viewport_rect()
        if w < 8 or h < 8:
            self.composite = True
            return False
        patch = image.copy(x, y, w, h)
        seen = set()
        for row in range(0, h, max(1, h // 24)):
            for col in range(0, w, max(1, w // 24)):
                seen.add(patch.pixel(col, row))
                if len(seen) > 6:
                    self.composite = False
                    return True
        self.composite = True
        return False

    def canvas_png(self) -> bytes:
        """The viewport's current pixels, straight off the WebGL canvas.

        ``toDataURL`` reads the canvas as it already stands. The viewer's own
        ``exportPng`` is not used for motion frames: it changes the pixel ratio,
        resizes and renders twice per call, which costs far more per frame and
        makes the viewport flicker through a resize on every single one.
        """
        uri = self.pump.js(self.viewer, "viewer.getCanvas().toDataURL('image/png')")
        if not isinstance(uri, str) or "," not in uri:
            raise RuntimeError("Viewer returned no canvas image")
        return base64.b64decode(uri.split(",", 1)[1])

    def frame(self) -> QImage:
        """One frame of the window as it actually looks."""
        chrome = self.window.grab().toImage()
        expected = (round(LOGICAL_WIDTH * self.ratio), round(LOGICAL_HEIGHT * self.ratio))
        if (chrome.width(), chrome.height()) != expected:
            raise RuntimeError(f"Window is {chrome.width()}x{chrome.height()}, expected "
                               f"{expected[0]}x{expected[1]}; its layout moved mid-capture")
        if not self.composite:
            return chrome
        viewport = QImage()
        viewport.loadFromData(self.canvas_png(), "PNG")
        if viewport.isNull():
            raise RuntimeError("Viewer canvas image could not be decoded")
        x, y, w, h = self.viewport_rect()
        if (viewport.width(), viewport.height()) != (w, h):
            raise RuntimeError(f"Viewer canvas is {viewport.width()}x{viewport.height()} "
                               f"but its rectangle is {w}x{h}; the surface is mid-resize")
        painter = QPainter(chrome)
        painter.drawImage(QPoint(x, y), viewport)
        painter.end()
        return chrome


# ------------------------------------------------------------------- the camera
def stable_view(pump: Pump, app, viewer, tries: int = 60) -> list:
    """The camera, read only once it has stopped moving.

    ``zoomTo`` animates, so a view read straight after it is a frame from
    part-way through the move. Orbiting from that half-finished camera is what
    left the molecule as a flattened sliver at the edge of the viewport.
    """
    previous = None
    for _ in range(tries):
        current = json.loads(pump.js(viewer, "JSON.stringify(viewer.getView())"))
        if previous is not None and all(abs(a - b) < 1e-4 for a, b in zip(current, previous)):
            return current
        previous = current
        for _ in range(4):
            app.processEvents()
            time.sleep(0.02)
    return previous or [0, 0, 0, -50, 0, 0, 0, 1]


def pulled_back(view: list, factor: float) -> list:
    """The same camera, moved away from what it is looking at.

    3Dmol's view is ``[x, y, z, z-position, qx, qy, qz, qw]``, and the fourth
    number moves the model along the camera axis: larger is closer, so a factor
    below one pulls back. Doing this arithmetically beats calling ``zoom``, which
    animates: a zoom issued while ``zoomTo`` is still running is overwritten by
    the end of that animation, which is how an earlier attempt kept landing the
    camera inside the fold.
    """
    out = list(view)
    out[3] = view[3] * factor
    return out


def orbit_views(base: list, turns: float, frames: int) -> list[list]:
    """``setView`` arguments for a full, deterministic orbit about the Y axis.

    The view is recomputed from the starting camera for every frame rather than
    nudged along from the previous one, so frame *n* does not depend on frame
    *n-1* and nothing fights the pose review's keep-camera setting.

    3Dmol's view is ``[x, y, z, zoom, qx, qy, qz, qw]``: a translation, a zoom
    and the rotation as a quaternion.
    """
    x, y, z, zoom = base[:4]
    bx, by, bz, bw = base[4:8]
    views = []
    for i in range(frames):
        angle = 2.0 * math.pi * turns * i / frames
        s, c = math.sin(angle / 2.0), math.cos(angle / 2.0)
        # Quaternion product (0, s, 0, c) * (bx, by, bz, bw), rotating about Y.
        qx = c * bx + s * bz
        qy = c * by + s * bw
        qz = c * bz - s * bx
        qw = c * bw - s * by
        views.append([x, y, z, zoom, qx, qy, qz, qw])
    return views


# ----------------------------------------------------------------- the real run
def do_run(window, pump: Pump) -> dict:
    """Prepare 3PTB, add the ligands, box the BEN site and dock. For real."""
    from mds.chem.receptor import ReceptorOptions
    from mds.chem.workflow import DockingParameters

    c = window.controller
    log = print

    log("  loading 3PTB.pdb")
    c.load_structure(DATA / "3PTB.pdb")
    pump.until(lambda: c.source_pdb is not None, 120, "the structure to load")

    log("  preparing receptor")
    done: list = []
    c.receptor_prepared.connect(done.append)
    c.prepare_receptor(ReceptorOptions(ph=7.4))
    pump.until(lambda: bool(done), 600, "receptor preparation")
    log(f"    receptor: {c.receptor.pdbqt.name}")

    log("  adding ligands")
    wanted = {}
    for line in (DATA / "sample_docking_ligands.smi").read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        smiles, name = line.split()
        if name in LIGANDS:
            wanted[name] = smiles
    missing = [n for n in LIGANDS if n not in wanted]
    if missing:
        raise SystemExit(f"Ligands missing from the sample set: {', '.join(missing)}")
    for name in LIGANDS:                       # added in the order asked for
        c.add_smiles(wanted[name], name)
    pump.until(lambda: len(c.entries) == len(LIGANDS), 60, "ligands to be added")

    log("  preparing ligands")
    prepared: list = []
    c.ligands_prepared.connect(prepared.append)
    c.prepare_ligands(ionize="simple", n_conformers=1, seed=SEED)
    pump.until(lambda: bool(prepared), 600, "ligand preparation")
    log(f"    prepared: {[p.name for p in c.prepared]}")

    log("  boxing the BEN site")
    ben = [h for h in c.hetero if h.name == "BEN" and h.extracted_to is not None]
    if not ben:
        raise SystemExit("3PTB has no extracted BEN residue to box")
    box = c.box_from_hetero(ben[0], BOX_PADDING)
    report = c.validate_box()
    log(f"    box centre {box.center} size {box.size}")

    log(f"  docking (exhaustiveness={EXHAUSTIVENESS}, num_modes={NUM_MODES}, seed={SEED})")
    outcomes: list = []
    c.docking_finished.connect(outcomes.append)
    started = time.monotonic()
    c.run_docking(DockingParameters(exhaustiveness=EXHAUSTIVENESS, num_modes=NUM_MODES, seed=SEED))
    pump.until(lambda: bool(outcomes), 3600, "docking to finish")
    elapsed = time.monotonic() - started
    log(f"    docking took {elapsed:.1f}s")

    results = []
    for o in outcomes[0]:
        results.append({"name": o.name, "status": o.status, "smiles": o.smiles,
                        "best_score": o.best_score,
                        "scores": [p.score for p in o.poses]})
        log(f"    {o.name}: {o.status}, best {o.best_score}")
    return {"ligands": results, "box": {"center": list(box.center), "size": list(box.size)},
            "box_warnings": list(report.warnings), "box_errors": list(report.errors),
            "docking_seconds": round(elapsed, 1),
            "parameters": {"exhaustiveness": EXHAUSTIVENESS, "num_modes": NUM_MODES, "seed": SEED,
                           "padding": BOX_PADDING}}


# ------------------------------------------------------------------- the window
def build_window(folder: Path):
    """A real MainWindow with the real viewer, sized for 1080p capture.

    ``folder`` holds only the window's settings. The project itself lives in
    ``docs/demo/run/project`` so that a later re-cut can reopen it.
    """
    from mds.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    settings = QSettings(str(folder / "settings.ini"), QSettings.Format.IniFormat)
    # MainWindow applies the stored theme itself; apply_theme takes a Theme,
    # not a settings object, and passing one here only looked like it worked.
    window = MainWindow(settings, use_viewer=True, restore_session=False)
    screen = app.primaryScreen().availableGeometry()
    if LOGICAL_WIDTH > screen.width() or LOGICAL_HEIGHT > screen.height():
        raise SystemExit(
            f"The desktop is {screen.width()}x{screen.height()} logical pixels, too small to lay "
            f"the window out at {LOGICAL_WIDTH}x{LOGICAL_HEIGHT}. Capture would be clamped to the "
            f"screen and come out at the wrong aspect ratio.")
    window.move(screen.topLeft())
    window.resize(LOGICAL_WIDTH, LOGICAL_HEIGHT)
    window.show()
    # Showing the results panel asks for more height than the window has, and
    # Qt grows the window to give it: the capture would then change shape
    # part-way through. Pin the size instead and let the panels fit it.
    window.setFixedSize(LOGICAL_WIDTH, LOGICAL_HEIGHT)
    pump = Pump(app)
    pump.until(lambda: window.viewer is not None and window.viewer._ready, 120,
               "the 3D viewer to load")
    return app, window, pump


def ensure_state(window, pump: Pump, reuse: bool) -> dict:
    """Get the window into its post-docking state, docking again only if asked.

    On reuse the project is reopened and the controller rebuilds itself from
    ``results.csv`` in the cached run directory, so the scores on screen are the
    ones the engine actually produced. Nothing is replayed from memory and
    nothing is invented.
    """
    from mds.project import Project

    root = RUN_CACHE / "project"
    summary_path = RUN_CACHE / "run.json"
    if reuse and root.is_dir() and summary_path.is_file():
        print("Reopening the cached run (no docking)")
        window.controller.set_project(Project.open(root))
        window.controller.load_project_state()
        pump.until(lambda: bool(window.controller.outcomes), 120, "the cached results to load")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        for entry in summary["ligands"]:
            print(f"    {entry['name']}: {entry['status']}, best {entry['best_score']}")
        return summary

    if root.exists():
        import shutil
        shutil.rmtree(root)
    RUN_CACHE.mkdir(parents=True, exist_ok=True)
    window.controller.set_project(Project.create(root))
    print("Running the real docking job")
    summary = do_run(window, pump)
    window.controller.save_project()
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"  cached to {summary_path}")
    return summary


def ensure_reference(window, pump: Pump) -> str:
    """Set the co-crystal ligand as the reference pose, which is what PoseLab ranks against.

    Boxing the site from BEN does not make it the reference; that is a separate choice,
    and PoseLab needs it. Set here rather than inside a scene so the comparison is ready
    before any frame is captured, and so a scene never silently falls back to ranking
    poses against another pose.
    """
    controller = window.controller
    if controller.reference is not None:
        return controller.reference_name
    ligands = [h for h in controller.hetero
               if h.kind == "ligand" and getattr(h, "extracted_to", None)]
    if not ligands:
        print("  no extracted co-crystal ligand: PoseLab will rank against a docked pose")
        return ""
    controller.set_reference(ligands[0])
    pump.until(lambda: controller.reference is not None, 300, "the reference pose")
    print(f"  reference pose: {controller.reference_name}")
    return controller.reference_name


# -------------------------------------------------------------------- scenes
FPS = 30
SCENE_SECONDS = 6


def _only(window, *visible) -> None:
    """Show exactly these docks and hide the rest."""
    docks = {window.dock_project, window.dock_selection, window.dock_docking,
             window.dock_properties, window.dock_health, window.dock_report,
             window.dock_log, window.dock_jobs}
    for dock in docks:
        dock.setVisible(dock in visible)
    for dock in visible:
        dock.raise_()


#: Reports the canvas size against the size of the element holding it.
_CANVAS_PROBE = """(function(){
  var c = viewer.getCanvas(), h = document.getElementById('v');
  var r = window.devicePixelRatio || 1;
  return JSON.stringify([c.width, c.height,
                         Math.round(h.clientWidth * r), Math.round(h.clientHeight * r)]);
})()"""


def _settle(app, pump, viewer, rounds: int = 25) -> None:
    """Let Qt lay out, then wait for the viewer's canvas to catch up.

    Showing and hiding docks resizes the viewport, and Chromium does not resize
    its drawing surface in step with Qt's layout: the viewer debounces the
    resize and then waits for an animation frame. Capturing inside that window
    yields a canvas holding part of the old render at the old scale and part of
    the new one, which composites into a visibly torn frame. So the canvas is
    polled until it matches the element holding it, rather than merely slept on.
    """
    for _ in range(rounds):
        app.processEvents()
        time.sleep(0.008)

    def matched() -> bool:
        cw, ch, hw, hh = json.loads(pump.js(viewer, _CANVAS_PROBE))
        return cw == hw and ch == hh and cw > 0

    deadline = time.monotonic() + 20.0
    while time.monotonic() < deadline:
        if matched():
            break
        pump.js(viewer, "requestViewportSync(); true")
        for _ in range(6):
            app.processEvents()
            time.sleep(0.01)
    else:
        cw, ch, hw, hh = json.loads(pump.js(viewer, _CANVAS_PROBE))
        raise RuntimeError(f"Viewer canvas stayed {cw}x{ch} while its host is {hw}x{hh}")
    # Two more painted frames, so the surface holds a complete render.
    for _ in range(2):
        pump.js(viewer, "viewer.render(); true")
        app.processEvents()
        time.sleep(0.02)


def scene_structure(ctx):
    """1. The loaded protein, spectrum coloured, orbiting slowly."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    w.docking_panel.show_step(0)
    _only(w, w.dock_project, w.dock_docking)
    viewer.set_color_scheme(ctx.structure, "spectrum")
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _settle(app, pump, viewer)
    base = stable_view(pump, app, viewer)
    views = orbit_views(base, turns=1.0, frames=ctx.frames)

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_receptor(ctx):
    """2. Receptor preparation, with the preparation report on screen."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(0)
    w.docking_panel.show_step(0)
    _only(w, w.dock_docking, w.dock_report)
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _settle(app, pump, viewer)
    base = stable_view(pump, app, viewer)
    views = orbit_views(base, turns=0.35, frames=ctx.frames)

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_ligands(ctx):
    """3. The four ligands, listed with their SMILES."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(0)
    w.category_bar.select(1)
    w.docking_panel.show_step(1)
    _only(w, w.dock_project, w.dock_docking)
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _settle(app, pump, viewer)
    base = stable_view(pump, app, viewer)
    views = orbit_views(base, turns=0.35, frames=ctx.frames)

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_box(ctx):
    """4. The docking box appearing around the BEN site, with its check."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(1)
    w.category_bar.select(2)
    w.docking_panel.show_step(2)
    _only(w, w.dock_docking, w.dock_report)
    box = w.controller.box
    ctx.hide_results()
    viewer.clear_box()
    viewer.zoom_to(ctx.structure)
    _settle(app, pump, viewer)
    base = stable_view(pump, app, viewer)
    views = orbit_views(base, turns=0.5, frames=ctx.frames)
    appears_at = ctx.frames // 5          # a beat of protein, then the box

    def step(i):
        if i == appears_at and box is not None:
            viewer.show_box(box.center, box.size, "ok")
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_results(ctx):
    """6. The ranked results and the score chart, with the whole protein behind them."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(2)
    w.category_bar.select(3)
    _only(w)
    panel = w.results_panel
    panel.show()
    panel.analysis_tabs.setCurrentWidget(panel.score_chart)
    # The panel is half the window now that the viewer sits beside it, so the table
    # gets the larger share of it: the scores are what this scene is about.
    panel.splitter.setSizes([520, 440])
    viewer.clear_box()
    _settle(app, pump, viewer)
    base = stable_view(pump, app, viewer)
    views = orbit_views(base, turns=0.35, frames=ctx.frames)

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_poses(ctx):
    """7. Pose review: reference locked, protein hidden, poses 1 to 5."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(2)
    w.category_bar.select(3)
    _only(w)
    w.results_panel.splitter.setSizes([640, 320])
    bar = w.results_panel.review_bar
    best = max(w.controller.outcomes, key=lambda o: len(o.poses))
    w.results_panel.select_pose(best, 0)
    bar.lock_reference.setChecked(True)
    bar.hide_protein.setChecked(True)
    bar.fit.click()
    _settle(app, pump, viewer, 40)
    n = min(NUM_MODES, len(best.poses))
    # Hold each pose for an equal share of the scene, then step to the next.
    hold = max(1, ctx.frames // n)

    def step(i):
        index = min(n - 1, i // hold)
        if i % hold == 0:
            w.results_panel.select_pose(best, index)
            app.processEvents()
        pump.js(viewer, "viewer.render(); true")
    return step


def _native(ctx):
    """Benzamidine's outcome: the native ligand, the one with a crystal pose to check."""
    outcomes = ctx.window.controller.outcomes
    return next((o for o in outcomes if o.name.startswith("benzamidine")),
                max(outcomes, key=lambda o: len(o.poses)))


def _classified(ctx):
    """The Interactions screen with the selected pose classified, contacts drawn in 3D."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(2)
    w.category_bar.select(3)
    _only(w)
    panel = w.results_panel
    # The pocket side chains are drawn on the receptor object, so hiding the protein
    # takes them with it. Thin the rest of the protein to lines instead: the pocket
    # keeps its sticks, and the cartoon stops standing between the camera and the
    # ligand it is supposed to be showing.
    panel.review_bar.hide_protein.setChecked(False)
    viewer.clear_box()
    rec = next((n for n in w.project_explorer.object_names("Proteins")
                if n.endswith("(prepared)")), None)
    if rec:
        viewer.set_representation(rec, "lines")
    panel.select_pose(_native(ctx), 0)
    panel.analysis_tabs.setCurrentWidget(panel.interactions_panel)
    tab = panel.interactions_panel
    tab.show_3d.setChecked(True)
    tab.labels.setChecked(True)
    if not tab._contacts:
        print("    classifying interactions")
        started = time.monotonic()
        tab.analyse_btn.click()
        pump.until(lambda: bool(tab._contacts), 900, "the interaction analysis")
        print(f"    {len(tab._contacts)} contacts in {time.monotonic() - started:.1f}s")
    # Van der Waals contacts are reported across most of the interface and would
    # bury the pose in labels; they stay in the table, off the picture.
    for kind in ("VdWContact",):
        if kind in tab.legend._boxes:
            tab.legend._boxes[kind].setChecked(False)
    panel.review_bar.fit.click()
    _settle(app, pump, viewer, 40)
    # Fit frames fifteen atoms, which leaves the camera inside the fold. Pull it
    # back from the settled view rather than calling zoom(): the fit animates, and
    # a zoom applied while it is still running is simply overwritten by its end.
    base = pulled_back(stable_view(pump, app, viewer), 0.87)
    pump.js(viewer, f"viewer.setView({json.dumps(base)}); viewer.render(); true")
    app.processEvents()
    return panel, tab, base


def scene_interactions(ctx):
    """7. One pose's contacts: dashed sticks in 3D, the same contacts listed and diagrammed."""
    pump, viewer = ctx.pump, ctx.viewer
    _panel, _tab, base = _classified(ctx)
    views = orbit_views(base, turns=0.3, frames=ctx.frames)

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_interaction_filter(ctx):
    """8. The legend as a filter: the hydrophobic contacts dropped, then brought back.

    Nothing is recomputed here. The chips decide what the 3D view draws, which is
    the difference between a picture of a pose and something a reviewer can read.
    """
    app, pump, viewer = ctx.app, ctx.pump, ctx.viewer
    _panel, tab, base = _classified(ctx)
    views = orbit_views(base, turns=0.2, frames=ctx.frames)
    # The contacts that survive the filter: everything a reviewer would quote first.
    weak = [kind for kind in tab.legend._boxes if kind == "Hydrophobic"]
    drop_at, restore_at = ctx.frames // 3, 2 * ctx.frames // 3

    def step(i):
        if i in (drop_at, restore_at):
            for kind in weak:
                tab.legend._boxes[kind].setChecked(i == restore_at)
            app.processEvents()
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def _ranked(ctx):
    """PoseLab with every docked pose measured against the co-crystal reference."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    w.workspace.select(3)
    w.category_bar.select(4)
    _only(w)
    # PoseLab asks how the pose sits against the reference, not what it touches, so
    # the receptor is taken out of the picture and the two molecules are left in it.
    w.results_panel.review_bar.hide_protein.setChecked(True)
    viewer.clear_box()
    lab = w.poselab_panel
    lab.tabs.setCurrentWidget(lab.consistency_panel)
    panel = lab.consistency_panel
    position = panel.reference.findData("crystal")
    if position >= 0:
        panel.reference.setCurrentIndex(position)
    if panel.table.rowCount() == 0:
        print("    comparing every pose against the reference")
        started = time.monotonic()
        panel.compare_btn.click()
        pump.until(lambda: panel.table.rowCount() > 0 and panel.compare_btn.isEnabled(), 1800,
                   "the pose comparison")
        print(f"    {panel.table.rowCount()} poses ranked in {time.monotonic() - started:.1f}s")
    # The contact sticks belong to the Interactions screen; here the question is
    # how the pose sits against the reference, so the view is left to say that.
    viewer.clear_interactions()
    _only(w)
    w.results_panel.review_bar.fit.click()
    _settle(app, pump, viewer, 40)
    base = pulled_back(stable_view(pump, app, viewer), 0.92)
    pump.js(viewer, f"viewer.setView({json.dumps(base)}); viewer.render(); true")
    w.repaint()
    app.processEvents()
    return panel, base


def scene_poselab(ctx):
    """9. PoseLab: every pose scored against the reference binding mode, ranked."""
    app, pump, viewer = ctx.app, ctx.pump, ctx.viewer
    panel, base = _ranked(ctx)
    panel.table.clearSelection()
    app.processEvents()
    views = orbit_views(base, turns=0.15, frames=ctx.frames)
    # The table is the subject, so the viewport only drifts behind it.

    def step(i):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


def scene_poselab_detail(ctx):
    """10. Stepping the ranked rows: the radar and the kept, lost and gained contacts."""
    w, app, pump, viewer = ctx.window, ctx.app, ctx.pump, ctx.viewer
    panel, base = _ranked(ctx)
    rows = min(3, panel.table.rowCount())
    hold = max(1, ctx.frames // max(1, rows))
    views = orbit_views(base, turns=0.15, frames=ctx.frames)

    def step(i):
        if i % hold == 0:
            panel.table.selectRow(min(rows - 1, i // hold))
            # Showing a pose touches the project explorer, which can bring its dock
            # back; this stage is meant to be the table and the view, nothing else.
            _only(w)
            app.processEvents()
            w.repaint()
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
    return step


#: The cut, in order. Scene 5 of the original outline (a progress bar during the
#: run) is deliberately absent: it was dead air, and it was the one scene that
#: could not be reproduced without docking again.
SCENES = (
    ("1-structure", scene_structure),
    ("2-receptor", scene_receptor),
    ("3-ligands", scene_ligands),
    ("4-box", scene_box),
    ("6-results", scene_results),
    ("7-poses", scene_poses),
    ("8-interactions", scene_interactions),
    ("9-interaction-filter", scene_interaction_filter),
    ("10-poselab", scene_poselab),
    ("11-poselab-detail", scene_poselab_detail),
)


@dataclass
class Ctx:
    app: object
    window: object
    viewer: object
    pump: Pump
    structure: str
    frames: int

    def hide_results(self) -> None:
        """Hide the docked poses, so the early scenes show the starting point.

        The project really does hold these results by the time the capture runs;
        they are hidden, not removed, so the scene that introduces them shows
        the engine's own output rather than a staged stand-in.
        """
        names = json.loads(self.pump.js(self.viewer, "JSON.stringify(Object.keys(objects))"))
        for name in names:
            if name.startswith("pose:") or name.endswith(": ok"):
                self.viewer.set_visible(name, False)


# ------------------------------------------------------------------- encoding
def ffmpeg_exe() -> str:
    import imageio_ffmpeg
    return imageio_ffmpeg.get_ffmpeg_exe()


def open_encoder(path: Path, fps: int = FPS):
    """An ffmpeg process taking raw RGB frames on stdin and writing H.264."""
    import subprocess
    argv = [ffmpeg_exe(), "-y", "-loglevel", "error",
            "-f", "rawvideo", "-pix_fmt", "rgb24",
            "-s", f"{WIDTH}x{HEIGHT}", "-r", str(fps), "-i", "-",
            "-an",                                   # no audio
            "-c:v", "libx264", "-preset", "slow", "-crf", "16",
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(path)]
    return subprocess.Popen(argv, stdin=subprocess.PIPE, stderr=subprocess.PIPE)


def frame_bytes(frame: QImage) -> bytes:
    """One composited frame as the raw RGB24 the encoder expects."""
    scaled = frame.scaled(WIDTH, HEIGHT, Qt.AspectRatioMode.IgnoreAspectRatio,
                          Qt.TransformationMode.SmoothTransformation)
    rgb = scaled.convertToFormat(QImage.Format.Format_RGB888)
    # Qt pads each row to a 4-byte boundary; copy row by row rather than trust
    # the buffer to be tightly packed.
    stride, width = rgb.bytesPerLine(), WIDTH * 3
    raw = bytes(rgb.constBits())
    if stride == width:
        return raw
    return b"".join(raw[y * stride:y * stride + width] for y in range(HEIGHT))


# -------------------------------------------------------------- caption overlay
DEFAULT_CAPTIONS = {
    "1-structure": ["Trypsin, straight from the PDB",
                    "3PTB, loaded and coloured by chain position"],
    "2-receptor": ["Prepare the receptor",
                   "Protonation at pH 7.4, waters dropped, metals kept"],
    "3-ligands": ["Four ligands in",
                  "benzamidine, aspirin, caffeine, ibuprofen"],
    "4-box": ["Box the real binding site",
              "Built from the BEN co-crystal ligand, 8 A padding"],
    "6-results": ["AutoDock Vina, run locally",
                  "Scores are predicted, not measured affinities"],
    "7-poses": ["Step the poses against a locked reference",
                "Benzamidine, the native ligand, scores best at -6.0 kcal/mol"],
    "8-interactions": ["See what the pose touches",
                       "Contacts classified by distance and angle, drawn in 3D and in 2D"],
    "9-interaction-filter": ["The legend is a filter",
                             "Drop the hydrophobic contacts, keep the hydrogen bonds"],
    "10-poselab": ["PoseLab: rank by binding mode, not by score",
                   "Every pose measured against the co-crystal reference"],
    "11-poselab-detail": ["Five axes behind one verdict",
                          "Geometry, contacts, features, shape, orientation"],
}


def caption_strip(title: str, subtitle: str) -> QImage:
    """One caption as a transparent overlay the encoder can lay over the video.

    Captions are drawn here rather than burned in during capture so the wording
    can be changed and the video re-cut without docking or capturing again.
    """
    from PySide6.QtGui import QColor, QFont, QFontMetrics, QLinearGradient

    image = QImage(WIDTH, HEIGHT, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(Qt.GlobalColor.transparent)
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)

    band = 190
    top = HEIGHT - band
    shade = QLinearGradient(0, top - 60, 0, HEIGHT)
    shade.setColorAt(0.0, QColor(10, 10, 12, 0))
    shade.setColorAt(0.45, QColor(10, 10, 12, 205))
    shade.setColorAt(1.0, QColor(10, 10, 12, 235))
    painter.fillRect(0, top - 60, WIDTH, band + 60, shade)

    painter.fillRect(96, top + 44, 6, 86, QColor("#064DFF"))

    title_font = QFont("Segoe UI", 34, QFont.Weight.DemiBold)
    sub_font = QFont("Segoe UI", 20)
    painter.setFont(title_font)
    painter.setPen(QColor("#FFFFFF"))
    painter.drawText(126, top + 44 + QFontMetrics(title_font).ascent(), title)
    painter.setFont(sub_font)
    painter.setPen(QColor("#C9CCD4"))
    painter.drawText(126, top + 104 + QFontMetrics(sub_font).ascent(), subtitle)
    painter.end()
    return image


def caption_pass(master: Path, target: Path, captions: dict, scenes: list) -> None:
    """Lay the captions over the caption-free master and re-encode."""
    import subprocess
    import tempfile

    holder = tempfile.TemporaryDirectory(prefix="wawedock-captions-")
    folder = Path(holder.name)
    inputs, filters, label = [], [], "[0:v]"
    for index, (name, start, end) in enumerate(scenes):
        text = captions.get(name)
        if not text:
            continue
        strip = folder / f"{index}.png"
        caption_strip(text[0], text[1] if len(text) > 1 else "").save(str(strip), "PNG")
        span = end - start
        # -loop 1 -t gives the still a timeline of its own; without it the image
        # is one frame at t=0, a fade that starts later never reaches it, and
        # the caption is overlaid while still fully transparent.
        inputs += ["-loop", "1", "-t", f"{span:.2f}", "-framerate", str(FPS), "-i", str(strip)]
        stream = len([a for a in inputs if a == "-i"])
        nxt = f"[v{index}]"
        filters.append(f"[{stream}:v]format=rgba,"
                       f"fade=t=in:st=0.25:d=0.4:alpha=1,"
                       f"fade=t=out:st={span - 1.1:.2f}:d=0.4:alpha=1,"
                       f"setpts=PTS+{start:.2f}/TB[c{index}];"
                       f"{label}[c{index}]overlay=0:0:enable='between(t,{start:.2f},{end:.2f})'{nxt}")
        label = nxt
    if not filters:
        raise SystemExit("No captions matched the scenes that were captured")
    argv = [ffmpeg_exe(), "-y", "-loglevel", "error", "-i", str(master), *inputs,
            "-filter_complex", ";".join(filters), "-map", label, "-an",
            "-c:v", "libx264", "-preset", "slow", "-crf", "16",
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(target)]
    done = subprocess.run(argv, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(f"Caption pass failed:\n{done.stderr[-2000:]}")
    holder.cleanup()


def probe_duration(path: Path) -> float:
    import subprocess
    out = subprocess.run([ffmpeg_exe(), "-i", str(path)], capture_output=True, text=True).stderr
    match = re.search(r"Duration: (\d+):(\d+):(\d+\.\d+)", out)
    if not match:
        return 0.0
    h, m, sec = match.groups()
    return int(h) * 3600 + int(m) * 60 + float(sec)


# ------------------------------------------------------------------- the stills
def stills(args) -> int:
    """Set up every scene and save one frame of each, without encoding anything.

    This is both the still-image deliverable and the cheap way to find out that a
    scene can still be set up: a scene that cannot is reported here in a minute
    rather than discovered part-way through a capture.
    """
    import tempfile

    OUT.mkdir(parents=True, exist_ok=True)
    holder = tempfile.TemporaryDirectory(prefix="wawedock-stills-")
    started_all = time.monotonic()

    print("Building the window")
    app, window, pump = build_window(Path(holder.name))
    ensure_state(window, pump, args.reuse_run)
    ensure_reference(window, pump)

    viewer = window.viewer
    structure = window.controller.source_pdb.stem if window.controller.source_pdb else "3PTB"
    comp = Composite(window, viewer, pump)
    comp.composite = True
    detected = False
    ctx = Ctx(app=app, window=window, viewer=viewer, pump=pump,
              structure=structure, frames=FPS * SCENE_SECONDS)

    failures, written = [], []
    for name, build in SCENES:
        print(f"Scene {name}")
        try:
            step = build(ctx)
            if not detected:
                comp.detect()
                detected = True
            step(0)
            frame = None
            for _ in range(40):
                try:
                    frame = comp.frame()
                    break
                except RuntimeError:
                    pump.js(viewer, "requestViewportSync(); true")
                    app.processEvents()
                    time.sleep(0.02)
            if frame is None:
                raise RuntimeError("the viewer canvas never matched its rectangle")
        except Exception as exc:                        # noqa: BLE001
            failures.append((name, f"{type(exc).__name__}: {exc}"))
            print(f"  FAILED: {type(exc).__name__}: {exc}")
            continue
        path = OUT / f"still-{name}.png"
        frame.save(str(path), "PNG")
        written.append(path)
        print(f"  -> {path.name}")

    window.close()
    app.processEvents()
    holder.cleanup()
    print("\n" + "=" * 68)
    print(f"{len(written)} still(s) in {time.monotonic() - started_all:.1f}s, {WIDTH}x{HEIGHT}")
    for path in written:
        print(f"  {path.name:<32} {path.stat().st_size / 1e6:.2f} MB")
    if failures:
        print("\nSCENES NOT CAPTURED:")
        for name, why in failures:
            print(f"  {name}: {why}")
    print("=" * 68)
    return 1 if failures else 0


# -------------------------------------------------------------------- the probe

def probe(args) -> int:
    """Do the real run, composite one frame, and time both capture paths."""
    import tempfile

    OUT.mkdir(parents=True, exist_ok=True)
    RUN_CACHE.mkdir(parents=True, exist_ok=True)
    holder = tempfile.TemporaryDirectory(prefix="wawedock-demo-")
    folder = Path(holder.name)

    print("Building the window")
    app, window, pump = build_window(folder)
    print(f"  device pixel ratio {window.devicePixelRatioF()}")
    print(f"  window {window.width()}x{window.height()} logical")

    summary_path = RUN_CACHE / "run.json"
    if args.reuse_run and summary_path.is_file():
        print("Reusing the cached run")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        for entry in summary["ligands"]:
            print(f"    {entry['name']}: {entry['status']}, best {entry['best_score']}")
    else:
        print("Running the real docking job")
        summary = do_run(window, pump)
        summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"  cached to {summary_path}")

    # Scene 1's state: the structure on its own, spectrum coloured.
    viewer = window.viewer
    name = window.controller.source_pdb.stem if window.controller.source_pdb else "3PTB"
    viewer.set_color_scheme(name, "spectrum")
    viewer.zoom_to(name)
    pump.until(lambda: True, 5)
    for _ in range(60):                      # let the GPU settle before measuring
        app.processEvents()
        time.sleep(0.01)

    comp = Composite(window, viewer, pump)
    print(f"  grab() includes the 3D viewport: {comp.detect()}")
    print(f"  viewport rect (x, y, w, h) = {comp.viewport_rect()}")

    base = stable_view(pump, app, viewer)
    print(f"  base camera: {[round(v, 3) for v in base]}")
    views = orbit_views(base, turns=1.0, frames=180)
    pump.js(viewer, f"viewer.setView({json.dumps(views[20])}); viewer.render(); true")

    print("Compositing one frame")
    frame = comp.frame()
    first = OUT / "probe-frame.png"
    frame.save(str(first), "PNG")
    print(f"  composite {frame.width()}x{frame.height()} -> {first}")
    expected = (round(LOGICAL_WIDTH * comp.ratio), round(LOGICAL_HEIGHT * comp.ratio))
    if (frame.width(), frame.height()) != expected:
        print(f"  WARNING: expected {expected[0]}x{expected[1]}; the window was clamped")
    delivered = frame.scaled(WIDTH, HEIGHT, Qt.AspectRatioMode.IgnoreAspectRatio,
                             Qt.TransformationMode.SmoothTransformation)
    delivered.save(str(OUT / "probe-frame-1080p.png"), "PNG")
    print(f"  downscaled to {delivered.width()}x{delivered.height()} for video")

    # Timing: the motion path, then the stills path, measured the same way.
    runs = 12
    t0 = time.monotonic()
    for i in range(runs):
        pump.js(viewer, f"viewer.setView({json.dumps(views[i])}); viewer.render(); true")
        comp.frame()
    motion_ms = (time.monotonic() - t0) * 1000.0 / runs

    t0 = time.monotonic()
    for _ in range(3):
        with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as fh:
            target = fh.name
        saved: list = []
        viewer.page().runJavaScript("exportPng(2)", saved.append)
        pump.until(lambda: bool(saved), 60, "exportPng")
        Path(target).unlink(missing_ok=True)
    still_ms = (time.monotonic() - t0) * 1000.0 / 3

    print(f"\n  composited frame (grab + toDataURL): {motion_ms:.0f} ms/frame")
    print(f"  exportPng(scale=2) alone:            {still_ms:.0f} ms/frame")
    budget = motion_ms * 30 * 6 * 6 / 1000.0
    print(f"  => 6 motion scenes x 6s x 30fps = {budget:.0f}s of capture")

    window.close()
    holder.cleanup()
    return 0


def capture(args) -> int:
    """Capture every scene, encode the master, then lay the captions over it."""
    import tempfile

    OUT.mkdir(parents=True, exist_ok=True)
    holder = tempfile.TemporaryDirectory(prefix="wawedock-demo-")
    started_all = time.monotonic()

    print("Building the window")
    app, window, pump = build_window(Path(holder.name))
    print(f"  device pixel ratio {window.devicePixelRatioF()}, "
          f"window {window.width()}x{window.height()} logical")

    summary = ensure_state(window, pump, args.reuse_run)
    docking_seconds = summary.get("docking_seconds", 0.0)
    ensure_reference(window, pump)

    viewer = window.viewer
    structure = window.controller.source_pdb.stem if window.controller.source_pdb else "3PTB"
    comp = Composite(window, viewer, pump)
    # Detection has to wait for a scene to be composed: an empty viewport is a
    # flat fill whether or not the grab captured it, so testing it before the
    # structure is on screen always reports that it was not captured.
    comp.composite = True
    detected = False
    frames = FPS * SCENE_SECONDS
    ctx = Ctx(app=app, window=window, viewer=viewer, pump=pump,
              structure=structure, frames=frames)

    master = OUT / "master.mp4"
    encoder = open_encoder(master)
    timeline, failures = [], []
    captured_frames = 0
    clock = 0.0
    capture_started = time.monotonic()

    for name, build in SCENES:
        print(f"Scene {name}")
        try:
            step = build(ctx)
        except Exception as exc:                        # noqa: BLE001
            failures.append((name, f"{type(exc).__name__}: {exc}"))
            print(f"  FAILED to set up: {type(exc).__name__}: {exc}")
            continue
        if not detected:
            direct = comp.detect()
            detected = True
            print(f"  grab() {'includes' if direct else 'does NOT include'} the 3D viewport"
                  f"{'' if direct else '; compositing the canvas in'}")
        scene_started = time.monotonic()
        last = None
        try:
            for i in range(frames):
                step(i)
                last = None
                for attempt in range(40):
                    try:
                        last = comp.frame()
                        break
                    except RuntimeError:
                        # The surface is still resizing; give it a moment.
                        pump.js(viewer, "requestViewportSync(); true")
                        app.processEvents()
                        time.sleep(0.02)
                if last is None:
                    raise RuntimeError(f"frame {i}: the viewer canvas never matched its rectangle")
                encoder.stdin.write(frame_bytes(last))
                captured_frames += 1
        except Exception as exc:                        # noqa: BLE001
            failures.append((name, f"{type(exc).__name__}: {exc}"))
            print(f"  FAILED while capturing: {type(exc).__name__}: {exc}")
            continue
        if last is not None:
            still = OUT / f"scene-{name}.png"
            last.save(str(still), "PNG")
        took = time.monotonic() - scene_started
        timeline.append((name, clock, clock + SCENE_SECONDS))
        clock += SCENE_SECONDS
        print(f"  {frames} frames in {took:.1f}s "
              f"({took * 1000 / frames:.0f} ms/frame), still -> {still.name}")

    encoder.stdin.close()
    encoder.wait()
    capture_seconds = time.monotonic() - capture_started
    if encoder.returncode != 0:
        raise SystemExit(f"Encoding failed:\n{encoder.stderr.read().decode(errors='replace')[-2000:]}")

    # The stills are exported through the viewer's own higher-resolution path.
    print("Exporting viewport stills at scale 2")
    still_started = time.monotonic()
    still_count = 0
    export = OUT / "viewport-2x.png"
    saved: list = []
    viewer.page().runJavaScript("exportPng(2)", saved.append)
    pump.until(lambda: bool(saved), 60, "exportPng")
    if isinstance(saved[0], str) and "," in saved[0]:
        export.write_bytes(base64.b64decode(saved[0].split(",", 1)[1]))
        still_count = 1
    still_ms = (time.monotonic() - still_started) * 1000 / max(1, still_count)

    captions_path = OUT / "captions.json"
    captions = DEFAULT_CAPTIONS
    if captions_path.is_file():
        captions = json.loads(captions_path.read_text(encoding="utf-8"))
    # A scene added since the file was written would otherwise be captionless, and the
    # file is the place the wording is edited, so fill the gaps rather than ignore them.
    missing = {name: words for name, words in DEFAULT_CAPTIONS.items() if name not in captions}
    if missing or not captions_path.is_file():
        captions = {**captions, **missing}
        captions_path.write_text(json.dumps(captions, indent=2), encoding="utf-8")
        if missing:
            print(f"  captions.json gained {len(missing)} new scene(s)")

    demo = OUT / "demo.mp4"
    print("Caption pass")
    caption_pass(master, demo, captions, timeline)

    window.close()
    app.processEvents()
    holder.cleanup()

    motion_ms = capture_seconds * 1000 / max(1, captured_frames)
    print("\n" + "=" * 68)
    print(f"docking wall time          {docking_seconds:.1f}s"
          f"{' (reused, not re-run)' if args.reuse_run else ''}")
    print(f"capture wall time          {capture_seconds:.1f}s for {captured_frames} frames")
    print(f"  composited frame path    {motion_ms:.0f} ms/frame (grab + toDataURL)")
    print(f"  exportPng(scale=2) path  {still_ms:.0f} ms/frame")
    print(f"total wall time            {time.monotonic() - started_all:.1f}s")
    for path in (master, demo):
        if path.is_file():
            print(f"{path.name:<26} {WIDTH}x{HEIGHT}  "
                  f"{probe_duration(path):.1f}s  {path.stat().st_size / 1e6:.1f} MB")
    if failures:
        print("\nSCENES NOT CAPTURED (nothing was substituted for them):")
        for name, why in failures:
            print(f"  {name}: {why}")
    print("=" * 68)
    return 1 if failures else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse-run", action="store_true",
                        help="use the cached docking results in docs/demo/run instead of docking again")
    parser.add_argument("--probe-frame", action="store_true",
                        help="composite a single frame, report timings, and stop")
    parser.add_argument("--captions-only", action="store_true",
                        help="re-cut docs/demo/demo.mp4 from the existing master and captions.json")
    parser.add_argument("--stills-only", action="store_true",
                        help="save one still per scene and stop, without encoding a video")
    args = parser.parse_args(argv)
    if args.probe_frame:
        return probe(args)
    if args.stills_only:
        return stills(args)
    if args.captions_only:
        master = OUT / "master.mp4"
        if not master.is_file():
            raise SystemExit(f"No master to re-cut: {master} does not exist")
        timeline = [(name, i * SCENE_SECONDS, (i + 1) * SCENE_SECONDS)
                    for i, (name, _build) in enumerate(SCENES)]
        captions = json.loads((OUT / "captions.json").read_text(encoding="utf-8"))
        caption_pass(master, OUT / "demo.mp4", captions, timeline)
        print(f"Re-cut {OUT / 'demo.mp4'}")
        return 0
    return capture(args)


if __name__ == "__main__":
    raise SystemExit(main())
