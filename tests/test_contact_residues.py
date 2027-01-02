"""Drawing the residues a classified contact touches.

A dashed contact on its own ends in mid-air against a cartoon ribbon: the residue at the far
end is the finding, and it was not being drawn. These tests pin that exactly the residues in
the contact list are drawn and no others, because a side chain drawn in the wrong place reads
as evidence, and that switching the overlay off puts the structure back as it was.
"""

from __future__ import annotations

import json
import math

import pytest
from conftest import wait_until

from mds.chem.interactions import InteractionContact
from mds.render.mol3d import _RESIDUE_LABEL, _pushed_out


def _contact(residue, protein_xyz=(3.0, 0.0, 0.0), ligand_xyz=(0.0, 0.0, 0.0),
             interaction="HBDonor"):
    return InteractionContact(residue, interaction, "H-bond", (1,), (10,),
                              ligand_xyz, protein_xyz)


# ------------------------------------------------------------------ reading the label


@pytest.mark.parametrize("label,expected", [
    ("ASP189:A", ("ASP", "189", "", "A")),
    ("CYX191:A", ("CYX", "191", "", "A")),      # a PDB2PQR protonation variant
    ("HIP57:A", ("HIP", "57", "", "A")),
    ("LYS25A:A", ("LYS", "25", "A", "A")),      # an insertion code
    ("HOH501:B", ("HOH", "501", "", "B")),      # a water, for a water-mediated bond
])
def test_a_residue_label_is_read_into_a_selection(label, expected):
    assert _RESIDUE_LABEL.match(label).groups() == expected


@pytest.mark.parametrize("label", ["LIG", "ASP189", "", "189:A"])
def test_a_label_that_is_not_a_residue_is_not_forced_into_one(label):
    assert _RESIDUE_LABEL.match(label) is None


def test_the_name_is_written_beyond_the_contact_not_on_it():
    """At the contact end it lands on the interaction label already at the stick's middle."""
    anchor = (3.0, 0.0, 0.0)
    moved = _pushed_out(anchor, [((3.0, 0.0, 0.0), (0.0, 0.0, 0.0))])
    assert moved[0] > anchor[0], "pushed away from the ligand, not towards it"
    assert math.isclose(math.dist(moved, anchor), 1.6, abs_tol=1e-6)
    assert math.isclose(moved[1], 0.0) and math.isclose(moved[2], 0.0)


def test_a_contact_with_no_ligand_end_leaves_the_name_where_it_is():
    anchor = (3.0, 0.0, 0.0)
    assert _pushed_out(anchor, [((3.0, 0.0, 0.0), None)]) == anchor


# --------------------------------------------------------- what is handed to the viewer


class _Spy:
    """A viewer that records the calls instead of running them."""

    def __init__(self):
        self.calls = []

    def _call(self, name, *args):
        self.calls.append((name, args))


def _sent(contacts, labelled=True, object_name="3PTB (prepared)"):
    from mds.render.mol3d import Mol3DViewer
    spy = _Spy()
    Mol3DViewer.show_contact_residues(spy, object_name, contacts, labelled)
    name, args = spy.calls[-1]
    assert name == "showContactResidues"
    return args


def test_one_entry_per_residue_however_many_contacts_it_makes():
    residues = _sent([_contact("ASP189:A"), _contact("ASP189:A", (3.0, 2.0, 0.0)),
                      _contact("SER190:A", (0.0, 4.0, 0.0))])[1]
    assert [r["label"] for r in residues] == ["ASP189:A", "SER190:A"]
    assert [(r["chain"], r["resi"], r["icode"]) for r in residues] == [("A", 189, ""),
                                                                      ("A", 190, "")]


def test_only_the_residues_in_the_contacts_are_drawn():
    residues = _sent([_contact("ASP189:A")])[1]
    assert len(residues) == 1 and residues[0]["resi"] == 189


def test_a_contact_with_no_protein_end_is_left_out_rather_than_placed_by_guess():
    residues = _sent([_contact("ASP189:A", protein_xyz=None), _contact("SER190:A")])[1]
    assert [r["label"] for r in residues] == ["SER190:A"]


def test_a_label_that_cannot_be_read_draws_nothing_rather_than_the_wrong_residue():
    assert _sent([_contact("LIG"), _contact("unknown")])[1] == []


def test_an_insertion_code_is_carried_through_so_it_is_not_confused_with_its_neighbour():
    residues = _sent([_contact("LYS25A:A")])[1]
    assert (residues[0]["resi"], residues[0]["icode"]) == (25, "A")


def test_the_object_and_the_label_switch_are_passed_on():
    object_name, residues, labelled = _sent([_contact("ASP189:A")], labelled=False)
    assert object_name == "3PTB (prepared)" and labelled is False
    assert residues, "the residues are still drawn; only their names are off"


# ------------------------------------------------------------------ in the real viewer


_PROTEIN = "\n".join([
    # Three residues of a chain, far enough apart that nothing is ambiguous.
    "ATOM      1  N   ASP A 189      10.000   0.000   0.000  1.00 20.00           N",
    "ATOM      2  CA  ASP A 189      11.400   0.000   0.000  1.00 20.00           C",
    "ATOM      3  CB  ASP A 189      12.000   1.400   0.000  1.00 20.00           C",
    "ATOM      4  N   SER A 190      14.800   0.000   0.000  1.00 20.00           N",
    "ATOM      5  CA  SER A 190      16.200   0.000   0.000  1.00 20.00           C",
    "ATOM      6  N   TRP A 215      20.000   0.000   0.000  1.00 20.00           N",
    "ATOM      7  CA  TRP A 215      21.400   0.000   0.000  1.00 20.00           C",
    "END", ""])


@pytest.fixture
def viewer(qapp):
    from mds.render.mol3d import Mol3DViewer
    widget = Mol3DViewer()
    widget.resize(420, 340)
    widget.show()
    assert wait_until(lambda: widget._ready, 20)
    widget.add_object("3PTB (prepared)", _PROTEIN, "pdb", "protein")
    assert wait_until(lambda: _probe(widget, "JSON.stringify(Object.keys(objects).length)") == 1, 10)
    yield widget
    widget.close()


def _probe(widget, script):
    results = []
    widget.page().runJavaScript(script, results.append)
    assert wait_until(lambda: bool(results), 10)
    return json.loads(results[0])


def _styled(widget):
    """Which residues have stick styles on them, and how many atoms of each."""
    return _probe(widget, """JSON.stringify((() => {
      const out = {};
      objects['3PTB (prepared)'].model.selectedAtoms({}).forEach(a => {
        if (a.style && a.style.stick) { const k = a.resn + a.resi + ':' + a.chain;
                                        out[k] = (out[k] || 0) + 1; }});
      return out; })())""")


def test_exactly_the_contacting_residues_get_atoms_and_the_rest_do_not(viewer):
    assert _styled(viewer) == {}, "a cartoon protein starts with no sticks"
    viewer.show_contact_residues("3PTB (prepared)",
                                 [_contact("ASP189:A", (12.0, 1.4, 0.0)),
                                  _contact("TRP215:A", (21.4, 0.0, 0.0))], True)
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A", "TRP215:A"}, 10)
    assert _styled(viewer) == {"ASP189:A": 3, "TRP215:A": 2}, "whole residues, every atom"


def test_each_drawn_residue_is_named(viewer):
    viewer.show_contact_residues("3PTB (prepared)",
                                 [_contact("ASP189:A", (12.0, 1.4, 0.0)),
                                  _contact("SER190:A", (16.2, 0.0, 0.0))], True)
    assert wait_until(lambda: _probe(viewer, "JSON.stringify(contactResidueLabels.length)") == 2, 10)


def test_turning_the_names_off_keeps_the_atoms(viewer):
    viewer.show_contact_residues("3PTB (prepared)", [_contact("ASP189:A", (12.0, 1.4, 0.0))], False)
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A"}, 10)
    assert _probe(viewer, "JSON.stringify(contactResidueLabels.length)") == 0


def test_clearing_puts_the_structure_back_as_it_was(viewer):
    viewer.show_contact_residues("3PTB (prepared)", [_contact("ASP189:A", (12.0, 1.4, 0.0))], True)
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A"}, 10)
    viewer.clear_contact_residues()
    assert wait_until(lambda: _styled(viewer) == {}, 10)
    assert _probe(viewer, "JSON.stringify(contactResidues === null)") is True
    assert _probe(viewer, "JSON.stringify(contactResidueLabels.length)") == 0


def test_the_overlay_survives_a_change_of_representation(viewer):
    """Restyling repaints the whole object, which would otherwise wipe the residues off."""
    viewer.show_contact_residues("3PTB (prepared)", [_contact("ASP189:A", (12.0, 1.4, 0.0))], True)
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A"}, 10)
    viewer.set_color_scheme("3PTB (prepared)", "chain")
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A"}, 10)
    assert _probe(viewer, "JSON.stringify(contactResidueLabels.length)") == 1


def test_an_unknown_object_falls_back_to_the_protein_on_screen(viewer):
    """The receptor can be renamed or replaced between the analysis and the drawing."""
    viewer.show_contact_residues("no such object", [_contact("ASP189:A", (12.0, 1.4, 0.0))], True)
    assert wait_until(lambda: set(_styled(viewer)) == {"ASP189:A"}, 10)


def test_a_residue_the_displayed_structure_does_not_have_draws_nothing(viewer):
    viewer.show_contact_residues("3PTB (prepared)", [_contact("PHE999:Z", (0.0, 0.0, 0.0))], True)
    assert wait_until(lambda: _probe(viewer, "JSON.stringify(contactResidues !== null)") is True, 10)
    assert _styled(viewer) == {}, "no residue invented to stand in for the missing one"


# ------------------------------------------------------- which object the window draws on


@pytest.fixture
def window(qapp, settings):
    from mds.gui.main_window import MainWindow
    widget = MainWindow(settings, use_viewer=False)
    yield widget
    widget.close()


def test_the_window_draws_on_the_receptor_the_analysis_ran_against(window):
    """Interactions are classified on the prepared receptor, so that is what to draw on."""
    window._source_object = "3PTB"
    assert window._interaction_protein() == "3PTB", "before preparation, the source"
    window._receptor_objects = ["3PTB (prepared)", "BEN (crystal)"]
    assert window._interaction_protein() == "3PTB (prepared)"


def test_the_panel_asking_for_residues_reaches_the_viewer(window):
    calls = []
    window.viewer = type("V", (), {
        "show_contact_residues": lambda self, name, contacts, labelled: calls.append(
            ("show", name, len(contacts), labelled)),
        "clear_contact_residues": lambda self: calls.append(("clear",)),
    })()
    window._source_object = "3PTB"
    window._show_contact_residues([_contact("ASP189:A")], True)
    window._show_contact_residues([], False)
    assert calls == [("show", "3PTB", 1, True), ("clear",)]
