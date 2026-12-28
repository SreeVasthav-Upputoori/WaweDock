"""The 2D interaction diagram.

What is tested here is the part a reader would be misled by if it were wrong: that every line
starts at the ligand atom the backend named, that the residue labels and interaction types are
the ones in the contact list and nothing else, and that the distance in a tooltip is the
distance between the two ends that were reported. The look of the picture is not tested; the
claims it makes are.
"""

import math
import re

import pytest

from mds.chem.diagram2d import (build_diagram_html, build_diagram_svg, _anchor, _depiction,
                                _render_molecule)
from mds.chem.interactions import INTERACTION_COLORS, InteractionContact

Chem = pytest.importorskip("rdkit.Chem")


def _pose(smiles="CC(=O)Oc1ccccc1C(=O)[O-]", add_hs=False):
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    mol = Chem.AddHs(mol) if add_hs else mol
    from rdkit.Chem import AllChem
    AllChem.EmbedMolecule(mol, randomSeed=0xC0FFEE)
    return mol


def _contact(residue, kind, atoms, *, ligand_xyz=(0.0, 0.0, 0.0), protein_xyz=(3.0, 0.0, 0.0)):
    return InteractionContact(residue, kind, kind, tuple(atoms), (0,), ligand_xyz, protein_xyz)


def _circles(svg):
    """Every residue bubble, as (centre x, centre y, radius)."""
    return [tuple(float(v) for v in m.groups()) for m in re.finditer(
        r'<circle cx="([-\d.]+)" cy="([-\d.]+)" r="([\d.]+)"', svg)]


def _lines(svg):
    """Every contact line in the drawing, as (x1, y1, x2, y2, stroke, title)."""
    block = svg[svg.index('<g id="contacts">'):svg.index('</g>', svg.index('<g id="contacts">'))]
    out = []
    for match in re.finditer(
            r'<line x1="([-\d.]+)" y1="([-\d.]+)" x2="([-\d.]+)" y2="([-\d.]+)" '
            r'stroke="([^"]+)"[^>]*><title>([^<]*)</title>', block):
        out.append((*(float(match.group(i)) for i in range(1, 5)),
                    match.group(5), match.group(6)))
    return out


# ------------------------------------------------------------------- what it refuses to draw


def test_no_contacts_means_no_diagram():
    assert build_diagram_svg(_pose(), []) is None
    assert build_diagram_html(_pose(), []) is None


def test_a_contact_naming_no_ligand_atom_is_left_out_rather_than_guessed():
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("ASP189:A", "HBDonor", ()),
                                   _contact("SER190:A", "HBDonor", (3,))])
    assert "SER190:A" in svg
    assert "ASP189:A" not in svg, "a line with no atom behind it would be invented"


# --------------------------------------------------------------------------- what it draws


def test_every_contact_becomes_one_line_in_its_own_colour():
    pose = _pose()
    contacts = [_contact("ASP189:A", "HBDonor", (3,)),
                _contact("ASP189:A", "Anionic", (12,)),
                _contact("VAL213:A", "Hydrophobic", (5,))]
    lines = _lines(build_diagram_svg(pose, contacts))
    assert len(lines) == 3
    assert [line[4] for line in lines] == [INTERACTION_COLORS["HBDonor"],
                                           INTERACTION_COLORS["Anionic"],
                                           INTERACTION_COLORS["Hydrophobic"]]


def test_each_line_starts_at_the_ligand_atom_the_backend_named():
    """The whole claim of the picture. A line from the wrong atom is a wrong finding."""
    pose = _pose()
    drawn, index_of = _depiction(pose)
    _inner, atom_xy = _render_molecule(drawn)
    for atom in (0, 3, 7, 12):
        [line] = _lines(build_diagram_svg(pose, [_contact("SER190:A", "HBDonor", (atom,))]))
        expected = atom_xy[index_of[atom]]
        assert math.isclose(line[0], expected[0], abs_tol=0.1)
        assert math.isclose(line[1], expected[1], abs_tol=0.1)


def test_a_contact_on_several_atoms_starts_from_their_centre():
    """Pi-stacking is reported against a whole ring, not one atom of it."""
    pose = _pose()
    drawn, index_of = _depiction(pose)
    _inner, atom_xy = _render_molecule(drawn)
    ring = tuple(pose.GetRingInfo().AtomRings()[0])
    [line] = _lines(build_diagram_svg(pose, [_contact("TRP215:A", "PiStacking", ring)]))
    centre = _anchor(_contact("TRP215:A", "PiStacking", ring), index_of, atom_xy)
    assert math.isclose(line[0], centre[0], abs_tol=0.1)
    assert math.isclose(line[1], centre[1], abs_tol=0.1)


def test_a_hydrogen_is_drawn_from_the_heavy_atom_it_hangs_off():
    """Backends name the hydrogen as the donor; a picture without hydrogens needs its parent."""
    pose = _pose(add_hs=True)
    hydrogen = next(a for a in pose.GetAtoms() if a.GetAtomicNum() == 1)
    parent = hydrogen.GetNeighbors()[0].GetIdx()
    drawn, index_of = _depiction(pose)
    assert index_of[hydrogen.GetIdx()] == index_of[parent]
    _inner, atom_xy = _render_molecule(drawn)
    [line] = _lines(build_diagram_svg(pose, [_contact("SER190:A", "HBDonor", (hydrogen.GetIdx(),))]))
    assert math.isclose(line[0], atom_xy[index_of[parent]][0], abs_tol=0.1)


def test_the_tooltip_carries_the_distance_between_the_two_reported_ends():
    pose = _pose()
    contact = _contact("ASP189:A", "HBDonor", (3,),
                       ligand_xyz=(1.0, 2.0, 3.0), protein_xyz=(1.0, 2.0, 5.85))
    [line] = _lines(build_diagram_svg(pose, [contact]))
    assert line[5] == "ASP189:A | HBDonor | 2.85 \u00c5"


def test_a_contact_with_no_coordinates_claims_no_distance():
    pose = _pose()
    contact = InteractionContact("ASP189:A", "HBDonor", "H-bond", (3,), (0,), None, None)
    [line] = _lines(build_diagram_svg(pose, [contact]))
    assert line[5] == "ASP189:A | H-bond"


# -------------------------------------------------------------------------------- the key


def test_the_key_names_every_kind_drawn_and_nothing_else():
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("ASP189:A", "Anionic", (12,)),
                                   _contact("VAL213:A", "Hydrophobic", (5,))])
    legend = svg[svg.index('<g id="legend">'):]
    assert "Salt bridge (ligand anion)" in legend
    assert "Hydrophobic contact" in legend
    assert "Pi-stacking" not in legend, "nothing in this pose stacks"


def test_kinds_that_are_drawn_the_same_share_one_key_entry():
    """Donating and accepting are one bond seen from two sides, and one line style."""
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("ASP189:A", "HBDonor", (3,)),
                                   _contact("SER190:A", "HBAcceptor", (12,))])
    legend = svg[svg.index('<g id="legend">'):]
    assert legend.count("Hydrogen bond") == 1
    assert "ligand donor" not in legend and "ligand acceptor" not in legend
    # ...but each line still says which way round it was, where it cannot be misread.
    assert {line[5] for line in _lines(svg)} == {"ASP189:A | HBDonor | 3.00 \u00c5",
                                                 "SER190:A | HBAcceptor | 3.00 \u00c5"}


# ------------------------------------------------------------------------------- the layout


def test_every_residue_gets_exactly_one_bubble_wherever_its_contacts_are():
    pose = _pose()
    contacts = [_contact("ASP189:A", "HBDonor", (3,)), _contact("ASP189:A", "Anionic", (12,)),
                _contact("VAL213:A", "Hydrophobic", (5,)),
                _contact("SER190:A", "HBAcceptor", (0,))]
    svg = build_diagram_svg(pose, contacts)
    bubbles = svg[svg.index('<g id="residues">'):]
    assert bubbles.count("<circle") == 3
    for name, number in (("ASP", "189:A"), ("VAL", "213:A"), ("SER", "190:A")):
        assert bubbles.count(f">{name}<") == 1 and bubbles.count(f">{number}<") == 1


def test_a_residue_label_is_stacked_inside_its_circle_rather_than_stretching_it():
    """A name over its number keeps the bubble round, which is how these are read."""
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("TRP215:A", "Hydrophobic", (5,))])
    bubbles = svg[svg.index('<g id="residues">'):]
    assert ">TRP<" in bubbles and ">215:A<" in bubbles
    assert ">TRP215:A<" not in bubbles


def test_a_label_that_is_not_a_name_and_number_stays_on_one_line():
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("HEM", "MetalAcceptor", (5,))])
    assert ">HEM<" in svg[svg.index('<g id="residues">'):]


def test_bubbles_do_not_sit_on_top_of_one_another():
    """Twenty residues on a small ligand is the case that crowds the ring."""
    pose = _pose()
    contacts = [_contact(f"ALA{100 + i}:A", "Hydrophobic", (i % pose.GetNumAtoms(),))
                for i in range(20)]
    circles = _circles(build_diagram_svg(pose, contacts))
    assert len(circles) == 20
    for i, (x1, y1, r1) in enumerate(circles):
        for x2, y2, r2 in circles[i + 1:]:
            assert math.dist((x1, y1), (x2, y2)) >= r1 + r2, \
                "two residue bubbles overlap and neither can be read"


def test_the_viewbox_holds_everything_that_was_drawn():
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact(f"ALA{100 + i}:A", "Hydrophobic", (i,))
                                   for i in range(6)])
    left, top, width, height = (float(v) for v in
                                re.search(r'viewBox="([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)"',
                                          svg).groups())
    for x, y, r in _circles(svg):
        assert left <= x - r and x + r <= left + width
        assert top <= y - r and y + r <= top + height


# ------------------------------------------------------------------------------- the page


def test_the_page_is_one_self_contained_svg():
    pose = _pose()
    page = build_diagram_html(pose, [_contact("ASP189:A", "HBDonor", (3,))])
    assert page.startswith("<!DOCTYPE html>") and "<svg" in page
    assert "<script" not in page, "nothing to execute"
    assert "unpkg" not in page and "src=" not in page, "nothing to fetch"


def test_a_residue_label_is_escaped_rather_than_injected():
    pose = _pose()
    svg = build_diagram_svg(pose, [_contact("<b>X</b>:A", "HBDonor", (3,))])
    assert "<b>" not in svg and "&lt;b&gt;X&lt;/b&gt;:A" in svg
