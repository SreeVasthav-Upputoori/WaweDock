"""A 2D interaction diagram drawn from the classified contacts themselves.

The picture follows the convention most medicinal chemists read it in: the ligand as a flat
structural formula in the middle, one labelled bubble per contacting residue around it, and a
coloured line from the exact ligand atom the backend held responsible to that residue.

Why this is drawn here and not taken from a library
---------------------------------------------------
ProLIF ships its own diagram (``LigNetwork``), but it has two problems for this application.
It only exists for one of the three backends, so the picture would come and go depending on
what is installed; and it is built from ProLIF's own fingerprint object rather than from the
contacts this program shows in its table, so the two could disagree. Drawing from
:class:`~mds.chem.interactions.InteractionContact` removes both problems: whatever classified
the pose, the diagram shows exactly the contacts the table lists, atom for atom, and the
colours are the same ones the 3D view uses for the same interaction.

What is accurate here, and what is not
--------------------------------------
Accurate: which residue, which interaction type, which ligand atom each line starts from, and
the distance in each line's tooltip, which is measured between the two ends the backend
reported, in the pose's own coordinates.

Not a measurement: where a bubble sits. The ligand is drawn as a clean 2D formula, so there is
no faithful 2D position for a residue that lives in 3D. A bubble is placed on the side of the
ligand where its own contacts are, which is as much as a flat picture can honestly claim.
"""

from __future__ import annotations

import colorsys
import html
import math
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover - typing only
    from rdkit import Chem

    from mds.chem.interactions import InteractionContact

#: Which interaction a bubble takes its colour from when a residue makes several. Earliest
#: wins. Ordered by how much a reader cares: a salt bridge or a hydrogen bond is the finding,
#: a van der Waals contact is the background noise it sits in.
_BUBBLE_PRIORITY = (
    "Cationic", "Anionic", "MetalDonor", "MetalAcceptor",
    "HBDonor", "HBAcceptor", "WaterBridge",
    "XBDonor", "XBAcceptor",
    "PiStacking", "FaceToFace", "EdgeToFace", "PiCation", "CationPi",
    "Hydrophobic", "VdWContact",
)

#: Dash pattern per interaction, so the kinds stay apart in a greyscale print too.
_DASHES = {
    "HBDonor": "7,5", "HBAcceptor": "7,5", "WaterBridge": "2,4",
    "Cationic": "9,4", "Anionic": "9,4",
    "MetalDonor": "1,4", "MetalAcceptor": "1,4",
    "XBDonor": "10,4,2,4", "XBAcceptor": "10,4,2,4",
    "PiStacking": "6,4", "FaceToFace": "6,4", "EdgeToFace": "6,4",
    "PiCation": "6,4", "CationPi": "6,4",
    "Hydrophobic": "3,5", "VdWContact": "1,5",
}

#: What the key calls a group of kinds that share a colour and a dash, and so cannot be told
#: apart in the picture. Donating and accepting are the same bond drawn from the two sides;
#: which way round it is belongs in the line's tooltip, not in a second identical key entry.
_LEGEND_FAMILIES = {
    "HBDonor": "Hydrogen bond", "HBAcceptor": "Hydrogen bond",
    "XBDonor": "Halogen bond", "XBAcceptor": "Halogen bond",
    "MetalDonor": "Metal coordination", "MetalAcceptor": "Metal coordination",
    "PiStacking": "Pi-stacking", "FaceToFace": "Pi-stacking", "EdgeToFace": "Pi-stacking",
    "PiCation": "Cation-pi", "CationPi": "Cation-pi",
}

_FONT = "'Segoe UI',Inter,Arial,sans-serif"
_FONT_SIZE = 12.5
_CHAR_WIDTH = 7.4           # at that size, for the capitals and digits a residue label is made of
_LINE_HEIGHT = 14.5
_LABEL_PAD = 7.0            # clear space between the text and the circle it sits in
_MIN_RADIUS = 21.0
_GAP = 13.0                 # clear space between neighbouring bubbles on the ring
_MARGIN = 26.0
#: The canvas the ligand is drawn on. Large enough that even a glycoside the size of rutin
#: fits at the fixed bond length below; the finished picture is cropped to what was drawn,
#: so the spare room costs nothing.
_MOL_WIDTH, _MOL_HEIGHT = 940, 820
#: One bond, in pixels. Fixed rather than fitted, so a small ligand is drawn small instead of
#: being blown up to fill the canvas, and two ligands can be compared side by side.
_BOND_LENGTH = 40.0


def build_diagram_svg(pose: "Chem.Mol", contacts: "list[InteractionContact]") -> str | None:
    """Draw the contacts as one standalone SVG, or return ``None`` if there is nothing to draw.

    ``contacts`` must be the same list the residue table is built from, and its
    ``ligand_atoms`` must index ``pose``.
    """
    if not contacts:
        return None
    drawn, index_of = _depiction(pose)
    if drawn is None:
        return None
    inner, atom_xy = _render_molecule(drawn)

    anchors = {}
    for position, contact in enumerate(contacts):
        point = _anchor(contact, index_of, atom_xy)
        if point is not None:
            anchors[position] = point
    if not anchors:
        return None

    centre = _mean(list(atom_xy.values()))
    residues = _group(contacts, anchors)
    placed = _place(residues, centre, atom_xy)

    pieces = [_lines(contacts, anchors, residues, placed),
              f'<g transform="translate(0,0)">{inner}</g>',
              _bubbles(placed)]
    kinds = sorted({contact.interaction for index, contact in enumerate(contacts)
                    if index in anchors},
                   key=lambda k: _BUBBLE_PRIORITY.index(k) if k in _BUBBLE_PRIORITY else 99)
    return _assemble(pieces, placed, atom_xy, kinds)


def build_diagram_html(pose: "Chem.Mol", contacts: "list[InteractionContact]") -> str | None:
    """The diagram as a page the results panel can hand straight to a web view."""
    svg = build_diagram_svg(pose, contacts)
    if svg is None:
        return None
    return ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<style>html,body{margin:0;height:100%;background:#ffffff}"
            "svg{display:block;width:100%;height:100%}</style></head>"
            f"<body>{svg}</body></html>")


# --------------------------------------------------------------- the ligand's flat formula


def _depiction(pose: "Chem.Mol"):
    """A hydrogen-free 2D copy of the pose, and a map from pose atom index to its index there.

    Every atom carries its original index as a property through the copy, the hydrogen
    removal and RDKit's drawing preparation, so the map survives all three. A hydrogen is
    mapped to the heavy atom it hangs off: backends name the hydrogen as the donor's atom,
    and a diagram that does not draw hydrogens has to start that line somewhere real.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    if pose is None or pose.GetNumAtoms() == 0:
        return None, {}
    mol = Chem.Mol(pose)
    for atom in mol.GetAtoms():
        atom.SetIntProp("_poseIndex", atom.GetIdx())
    try:
        mol = Chem.RemoveHs(mol)
    except Exception:          # noqa: BLE001 - a pose that will not sanitise is still drawable
        pass
    mol.RemoveAllConformers()  # the 3D conformer would be drawn as a flattened projection
    try:
        rdDepictor.SetPreferCoordGen(True)
    except Exception:          # noqa: BLE001 - older RDKit without CoordGen; the default is fine
        pass
    rdDepictor.Compute2DCoords(mol)
    try:
        drawn = rdMolDraw2D.PrepareMolForDrawing(mol, addChiralHs=False)
    except Exception:          # noqa: BLE001 - kekulisation can fail on an odd pose
        drawn = mol

    index_of = {atom.GetIntProp("_poseIndex"): atom.GetIdx()
                for atom in drawn.GetAtoms() if atom.HasProp("_poseIndex")}
    for atom in pose.GetAtoms():                     # hydrogens, via their heavy neighbour
        if atom.GetAtomicNum() != 1 or atom.GetIdx() in index_of:
            continue
        for neighbour in atom.GetNeighbors():
            if neighbour.GetAtomicNum() != 1 and neighbour.GetIdx() in index_of:
                index_of[atom.GetIdx()] = index_of[neighbour.GetIdx()]
                break
    return drawn, index_of


def _render_molecule(drawn) -> tuple[str, dict[int, tuple[float, float]]]:
    """RDKit's drawing of the ligand, and where each of its atoms ended up on the canvas."""
    from rdkit.Chem.Draw import rdMolDraw2D

    drawer = rdMolDraw2D.MolDraw2DSVG(_MOL_WIDTH, _MOL_HEIGHT)
    options = drawer.drawOptions()
    options.clearBackground = False     # the page's own background shows through
    options.bondLineWidth = 2
    for name, value in (("fixedFontSize", 15), ("fixedBondLength", _BOND_LENGTH)):
        try:
            setattr(options, name, value)
        except Exception:               # noqa: BLE001 - not in every RDKit build
            pass
    try:
        drawer.DrawMolecule(drawn)
    except Exception:                   # noqa: BLE001 - fall back to an unprepared draw
        from rdkit import Chem
        drawer.DrawMolecule(Chem.Mol(drawn))
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    inner = svg[svg.index(">", svg.index("<svg")) + 1:svg.rindex("</svg>")]
    coords = {}
    for atom in drawn.GetAtoms():
        point = drawer.GetDrawCoords(atom.GetIdx())
        coords[atom.GetIdx()] = (float(point.x), float(point.y))
    return inner, coords


def _anchor(contact, index_of, atom_xy) -> tuple[float, float] | None:
    """Where on the drawing this contact's ligand end sits: the mean of its own atoms."""
    points = [atom_xy[index_of[i]] for i in contact.ligand_atoms
              if i in index_of and index_of[i] in atom_xy]
    return _mean(points) if points else None


# ------------------------------------------------------------------- placing the residues


def _group(contacts, anchors) -> dict[str, dict]:
    """One entry per residue: its contacts, the mean of their anchors, and its colour."""
    from mds.chem.interactions import INTERACTION_COLORS

    grouped: dict[str, dict] = {}
    for index, contact in enumerate(contacts):
        if index not in anchors:
            continue
        entry = grouped.setdefault(contact.residue, {"points": [], "kinds": []})
        entry["points"].append(anchors[index])
        entry["kinds"].append(contact.interaction)
    for residue, entry in grouped.items():
        entry["label"] = residue
        entry["centre"] = _mean(entry["points"])
        best = min(entry["kinds"],
                   key=lambda k: _BUBBLE_PRIORITY.index(k) if k in _BUBBLE_PRIORITY else 99)
        entry["color"] = INTERACTION_COLORS.get(best, "#5B6472")
        entry["lines"] = _label_lines(residue)
        entry["radius"] = _radius_for(entry["lines"])
    return grouped


def _label_lines(residue: str) -> tuple[str, ...]:
    """A residue label split over two lines, so it fits a circle rather than stretching it.

    ``ASP189:A`` becomes ``ASP`` over ``189:A``, which is how the name is read anyway. A label
    that is not a name followed by a number, such as a cofactor code, is left on one line.
    """
    match = re.match(r"^([A-Za-z]{1,4})(\d.*)$", residue)
    return (match.group(1), match.group(2)) if match else (residue,)


def _radius_for(lines: tuple[str, ...]) -> float:
    """The smallest circle the label fits inside: half its diagonal, plus breathing room."""
    widest = max(len(line) for line in lines) * _CHAR_WIDTH
    height = len(lines) * _LINE_HEIGHT
    return max(_MIN_RADIUS, math.hypot(widest, height) / 2 + _LABEL_PAD)


def _place(residues: dict[str, dict], centre, atom_xy) -> dict[str, dict]:
    """Put every bubble on a ring around the ligand, on the side its own contacts are on.

    The ring is wide enough to hold every label without overlap: its circumference is at
    least the total width of the labels plus a gap each. Labels then start at the angle
    their contacts point to and are pushed apart until none of them touch, which keeps each
    bubble as near as it can be to the part of the ligand it belongs to.
    """
    if not residues:
        return {}
    reach = max((math.dist(point, centre) for point in atom_xy.values()), default=60.0)
    total = sum(2 * entry["radius"] + _GAP for entry in residues.values())
    radius = max(reach + 96.0, total / (2 * math.pi), 150.0)

    ordered = sorted(residues.values(),
                     key=lambda e: math.atan2(e["centre"][1] - centre[1],
                                              e["centre"][0] - centre[0]))
    # Work in arc length rather than angle, so a long label takes the room it really needs.
    arc = [math.atan2(e["centre"][1] - centre[1], e["centre"][0] - centre[0]) * radius
           for e in ordered]
    span = 2 * math.pi * radius
    count = len(ordered)
    for _ in range(80):
        moved = False
        for i in range(count):
            j = (i + 1) % count
            need = ordered[i]["radius"] + ordered[j]["radius"] + _GAP
            gap = arc[j] - arc[i] + (span if j == 0 else 0.0)
            if gap < need - 1e-6:
                shift = (need - gap) / 2
                arc[i] -= shift
                arc[j] += shift
                moved = True
        if not moved:
            break

    placed = {}
    for entry, position in zip(ordered, arc):
        angle = position / radius
        entry = dict(entry)
        entry["xy"] = (centre[0] + radius * math.cos(angle), centre[1] + radius * math.sin(angle))
        placed[entry["label"]] = entry
    return placed


def _edge_point(bubble, towards) -> tuple[float, float]:
    """Where a line meets a bubble: the point on its circle facing the ligand atom."""
    cx, cy = bubble["xy"]
    dx, dy = towards[0] - cx, towards[1] - cy
    length = math.hypot(dx, dy)
    if length < 1e-6:
        return cx, cy
    reach = (bubble["radius"] + 1.5) / length
    return cx + dx * reach, cy + dy * reach


# ---------------------------------------------------------------------------- the drawing


def _lines(contacts, anchors, residues, placed) -> str:
    from mds.chem.interactions import INTERACTION_COLORS

    out = []
    for index, contact in enumerate(contacts):
        if index not in anchors or contact.residue not in placed:
            continue
        bubble = placed[contact.residue]
        start = anchors[index]
        end = _edge_point(bubble, start)
        colour = INTERACTION_COLORS.get(contact.interaction, "#5B6472")
        dash = _DASHES.get(contact.interaction, "6,4")
        distance = _distance(contact)
        tip = f"{contact.residue} | {contact.label}"
        if distance is not None:
            tip += f" | {distance:.2f} \u00c5"
        out.append(
            f'<line x1="{start[0]:.1f}" y1="{start[1]:.1f}" x2="{end[0]:.1f}" y2="{end[1]:.1f}" '
            f'stroke="{colour}" stroke-width="2.1" stroke-dasharray="{dash}" '
            f'stroke-linecap="round"><title>{html.escape(tip)}</title></line>')
    return '<g id="contacts">' + "".join(out) + "</g>"


def _bubbles(placed) -> str:
    out = []
    for entry in placed.values():
        x, y = entry["xy"]
        lines = entry["lines"]
        text = "".join(
            f'<text x="{x:.1f}" '
            f'y="{y + (i - (len(lines) - 1) / 2) * _LINE_HEIGHT + 4.4:.1f}" '
            f'text-anchor="middle" font-size="{_FONT_SIZE}" font-weight="600" '
            f'fill="#1C2430">{html.escape(line)}</text>'
            for i, line in enumerate(lines))
        out.append(
            f'<g><circle cx="{x:.1f}" cy="{y:.1f}" r="{entry["radius"]:.1f}" '
            f'fill="{_tint(entry["color"])}" stroke="{entry["color"]}" stroke-width="1.5"/>'
            f'{text}</g>')
    return '<g id="residues">' + "".join(out) + "</g>"


def _legend(kinds, x: float, y: float, width: float) -> tuple[str, float]:
    """A key for the kinds actually drawn, laid out in rows across the given width."""
    from mds.chem.interactions import INTERACTION_COLORS, _INTERACTION_LABELS

    out, column, row = [], x, 0
    row_height = 23.0
    seen: set[tuple[str, str]] = set()
    for kind in kinds:
        colour = INTERACTION_COLORS.get(kind, "#5B6472")
        dash = _DASHES.get(kind, "6,4")
        if (colour, dash) in seen:      # it would be the same sample line twice over
            continue
        seen.add((colour, dash))
        label = _LEGEND_FAMILIES.get(kind) or _INTERACTION_LABELS.get(kind, kind)
        entry_width = 46 + len(label) * 6.6 + 24
        if column > x and column + entry_width > x + width:
            column, row = x, row + 1
        top = y + row * row_height
        out.append(
            f'<line x1="{column:.1f}" y1="{top:.1f}" x2="{column + 36:.1f}" y2="{top:.1f}" '
            f'stroke="{colour}" stroke-width="2.4" '
            f'stroke-dasharray="{dash}" stroke-linecap="round"/>'
            f'<text x="{column + 46:.1f}" y="{top + 4.4:.1f}" font-family="{_FONT}" '
            f'font-size="12.5" fill="#39414E">{html.escape(label)}</text>')
        column += entry_width
    return '<g id="legend">' + "".join(out) + "</g>", (row + 1) * row_height


def _assemble(pieces, placed, atom_xy, kinds) -> str:
    """Fit a canvas around everything drawn, then put the legend underneath it."""
    xs, ys = [], []
    for x, y in atom_xy.values():
        xs.append(x); ys.append(y)
    for entry in placed.values():
        x, y = entry["xy"]
        xs += [x - entry["radius"], x + entry["radius"]]
        ys += [y - entry["radius"], y + entry["radius"]]
    left, right = min(xs) - _MARGIN, max(xs) + _MARGIN
    top, bottom = min(ys) - _MARGIN, max(ys) + _MARGIN

    width = right - left
    legend, legend_height = _legend(kinds, left + 4, bottom + 18, max(width - 8, 240))
    height = (bottom + 18 + legend_height + 10) - top
    body = "".join(pieces) + legend
    return (f'<svg xmlns="http://www.w3.org/2000/svg" version="1.1" '
            f'viewBox="{left:.1f} {top:.1f} {width:.1f} {height:.1f}" '
            f'width="100%" height="100%" preserveAspectRatio="xMidYMid meet" '
            f'font-family="{_FONT}">{body}</svg>')


# -------------------------------------------------------------------------------- helpers


def _mean(points):
    if not points:
        return None
    return (sum(p[0] for p in points) / len(points), sum(p[1] for p in points) / len(points))


def _distance(contact) -> float | None:
    """How far apart the two ends of this contact are, in the pose's own coordinates."""
    if not contact.ligand_xyz or not contact.protein_xyz:
        return None
    return math.dist(tuple(contact.ligand_xyz), tuple(contact.protein_xyz))


def _tint(colour: str) -> str:
    """A pale wash of an interaction colour, for a bubble that text has to stay readable on."""
    text = colour.lstrip("#")
    if len(text) != 6:
        return "#EFF2F6"
    r, g, b = (int(text[i:i + 2], 16) / 255 for i in (0, 2, 4))
    hue, lightness, saturation = colorsys.rgb_to_hls(r, g, b)
    r, g, b = colorsys.hls_to_rgb(hue, 0.90, min(saturation, 0.62))
    return "#" + "".join(f"{round(value * 255):02X}" for value in (r, g, b))
