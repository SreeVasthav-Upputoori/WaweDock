"""Native molecular context menus driven by a snapshot of the viewer state."""
from __future__ import annotations

from PySide6.QtGui import QActionGroup, QColor
from PySide6.QtWidgets import QColorDialog, QMenu

REPRESENTATIONS = (
    ("Cartoon", "cartoon"), ("Ribbon", "ribbon"), ("Backbone", "backbone"),
    ("Sticks", "sticks"), ("Ball and Stick", "ball-and-stick"),
    ("Spheres", "spheres"), ("Lines", "lines"), ("Molecular Surface", "surface"),
)
LIGAND_PALETTE = (("Green", "#33cc66"), ("Cyan", "#00bfff"), ("Blue", "#3366ff"),
                  ("Orange", "#ff9933"), ("Magenta", "#cc33cc"), ("Yellow", "#ffff00"),
                  ("White", "#ffffff"), ("Grey", "#999999"))
COLORS = (("Chain", "chain"), ("Element", "element"), ("Residue", "residue"),
          ("Secondary Structure", "secondary structure"), ("Spectrum", "spectrum"))


def build_context_menu(viewer, state: dict) -> QMenu:
    """Build without executing, allowing action wiring to be tested without WebGL."""
    menu = QMenu(viewer)
    name = state.get("name")

    def choice(parent, text, checked, callback):
        action = parent.addAction(text)
        action.setCheckable(True)
        action.setChecked(checked)
        action.triggered.connect(callback)
        return action

    def pick_color(background=False):
        initial = state.get("background") if background else state.get("customColor")
        color = QColorDialog.getColor(QColor(initial or "#9aa5b1"), viewer,
                                      "Background Color" if background else "Molecular Color")
        if color.isValid():
            if background:
                viewer._call("setBackgroundColor", color.name())
            else:
                viewer._call("setCustomColor", name, color.name())

    def ligand_colors(parent):
        for title, carbon_only in (("Carbon Color", True), ("Solid Ligand Color", False)):
            palette = parent.addMenu(title)
            for label, value in LIGAND_PALETTE:
                palette.addAction(label, lambda _on=False, v=value, c=carbon_only:
                                  viewer._call("setLigandColor", name, v, c))
            def custom(_on=False, c=carbon_only):
                color = QColorDialog.getColor(QColor("#33cc66"), viewer,
                                              "Ligand Carbon Color" if c else "Solid Ligand Color")
                if color.isValid():
                    viewer._call("setLigandColor", name, color.name(), c)
            palette.addAction("Custom Color\u2026", custom)
        parent.addAction("Reset Ligand Colors", lambda: viewer._call("setLigandColor", name, None, True))

    if name:
        menu.addSection(str(state.get("target") or name))
        rep = menu.addMenu("Protein Representation" if state.get("kind") == "protein" else "Molecular Representation")
        group = QActionGroup(rep)
        for label, value in REPRESENTATIONS:
            if state.get("kind") != "protein" and value in {"cartoon", "ribbon", "backbone"}:
                continue
            action = choice(rep, label, state.get("representation") == value,
                            lambda _on=False, v=value: viewer.set_representation(name, v))
            group.addAction(action)
        rep.addSeparator()
        rep.addAction("Hide Representation", lambda: viewer.set_visible(name, False))
        colors = menu.addMenu("Color Options")
        group = QActionGroup(colors)
        for label, value in COLORS:
            action = choice(colors, "Color by " + label,
                            not state.get("customColor") and state.get("color") == value,
                            lambda _on=False, v=value: viewer.set_color_scheme(name, v))
            group.addAction(action)
        colors.addSeparator()
        colors.addAction("Custom Color…", pick_color)
        if state.get("kind") == "protein":
            ligand_colors(menu.addMenu("Ligand Color Options"))
        else:
            colors.addSeparator()
            ligand_colors(colors)
            if hasattr(viewer, "pose_reference_requested"):
                action = menu.addAction("Use as Pose Reference",
                                        lambda: viewer.pose_reference_requested.emit(name))
                action.setToolTip("Keep this ligand visible while browsing docking poses. "
                                  "Its coordinates are not changed.")
        operations = menu.addMenu("Molecular Operations")
        for label, value in (("Hydrogens", "hydrogens"), ("Waters", "waters"),
                             ("Ligands", "ligands"), ("Ions", "ions")):
            choice(operations, "Show " + label, state.get("components", {}).get(value, True),
                   lambda on, v=value: viewer._call("setComponentVisible", name, v, on))
        choice(operations, "Show Labels", state.get("labels", False),
               lambda on: viewer._call("setObjectLabels", name, on))
        operations.addSeparator()
        operations.addAction("Zoom to Selected Structure", lambda: viewer.zoom_to(name))
        if state.get("editable") and state.get("atomIndex") is not None:
            select = menu.addMenu("Select Clicked…")
            for label, mode in (("Atom", "atom"), ("Residue", "residue"),
                                ("Chain", "chain"), ("Component", "component")):
                select.addAction(label, lambda _on=False, m=mode: viewer._call(
                    "selectContextTarget", name, state["atomIndex"], m))
        else:
            menu.addSection("Read-only overlay. Edit the imported structure")

    background = menu.addMenu("Background Settings")
    group = QActionGroup(background)
    for label, value in (("Black", "#000000"), ("White", "#ffffff"), ("Dark Grey", "#1b1d21")):
        group.addAction(choice(background, label, state.get("background") == value,
                               lambda _on=False, v=value: viewer._call("setBackgroundColor", v)))
    background.addAction("Custom Background Color…", lambda: pick_color(True))
    objects = state.get("objects", [])
    if objects:
        visibility = menu.addMenu("Show / Hide Structures")
        for obj in objects:
            choice(visibility, obj["name"], obj["visible"],
                   lambda on, n=obj["name"]: viewer.set_visible(n, on))
    menu.addSeparator()
    selected = bool(state.get("selectionCount"))
    highlighted = bool(state.get("focusCount", state.get("selectionCount")))
    if selected and state.get("editable") and hasattr(viewer, "health_inspect_requested"):
        menu.addAction("Inspect Protein Issue", viewer.health_inspect_requested.emit)
        if hasattr(viewer,"health_repair_requested"):
            menu.addAction("Repair Missing Atoms...",viewer.health_repair_requested.emit)
    menu.addAction("Focus on Selection", lambda: viewer._call("focusSelection")).setEnabled(highlighted)
    menu.addAction("Clear Selection", viewer.clear_selection).setEnabled(highlighted)
    menu.addAction("Delete Selected Atoms / Residues",
                   lambda: viewer.edit_requested.emit("delete")).setEnabled(selected)
    menu.addAction("Reset Camera", lambda: viewer.zoom_to(None))
    menu.addSeparator()
    menu.addAction("Undo Structure Edit", lambda: viewer.edit_requested.emit("undo"))
    menu.addAction("Redo Structure Edit", lambda: viewer.edit_requested.emit("redo"))
    return menu
