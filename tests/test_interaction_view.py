"""The Interactions screen: see one pose's contacts, in 3D and in 2D, and save them.

This screen inspects. It never ranks poses and never scores a binding mode;
that is PoseLab's work, and these tests hold the line between them.
"""

from __future__ import annotations

import pytest
from conftest import review_screens

from mds.chem.contacts import DISTANCE_CAVEAT
from mds.chem.interactions import CAVEAT as INTERACTION_CAVEAT
from mds.chem.interactions import (INTERACTION_COLORS, InteractionContact, InteractionResult,
                                   ResidueInteractions)
from mds.gui.controller import Controller
from mds.jobs import JobRunner
from mds.project import Project


def _contacts():
    return [
        InteractionContact("ASP189:A", "HBDonor", "H-bond (ligand donor)", (1,), (10,),
                           (0.0, 0.0, 0.0), (3.0, 0.0, 0.0)),
        InteractionContact("TRP215:A", "Hydrophobic", "Hydrophobic contact", (2,), (11,),
                           (1.0, 0.0, 0.0), (1.0, 4.0, 0.0)),
        InteractionContact("GLY216:A", "VdWContact", "Van der Waals contact", (3,), (12,),
                           None, None),
    ]


def _result(backend: str = "prolif", caveat: str | None = None):
    contacts = _contacts()
    return InteractionResult(
        residues=[ResidueInteractions(c.residue, [c.label]) for c in contacts],
        network_html=None, n_interactions=len(contacts), contacts=contacts,
        backend=backend, caveat=INTERACTION_CAVEAT if caveat is None else caveat)


@pytest.fixture
def panel(qapp, tmp_path):
    controller = Controller(JobRunner())
    controller.set_project(Project.create(tmp_path / "project"))
    screens = review_screens(controller)
    yield screens.interactions_panel
    screens.poselab.close()
    screens.close()


class _Outcome:
    name = "ligand A"

    class _Pose:
        rank = 1
    poses = [_Pose()]


def _deliver(panel, result=None):
    outcome = _Outcome()
    panel.set_pose(outcome, 0)
    panel._ready(outcome, 0, _result() if result is None else result)
    return outcome


def test_each_kind_of_interaction_gets_a_chip_in_its_own_colour(panel):
    _deliver(panel)
    assert set(panel.legend._boxes) == {"HBDonor", "Hydrophobic", "VdWContact"}
    for name, box in panel.legend._boxes.items():
        assert INTERACTION_COLORS[name] in box.styleSheet()


def test_switching_a_kind_off_removes_it_from_the_3d_view(panel):
    drawn = []
    panel.display_requested.connect(lambda contacts, labelled: drawn.append(contacts))
    _deliver(panel)
    assert {c.interaction for c in drawn[-1]} == {"HBDonor", "Hydrophobic", "VdWContact"}
    panel.legend._boxes["VdWContact"].setChecked(False)
    assert {c.interaction for c in drawn[-1]} == {"HBDonor", "Hydrophobic"}
    panel.legend._boxes["VdWContact"].setChecked(True)
    assert "VdWContact" in {c.interaction for c in drawn[-1]}


def test_the_residues_switch_draws_the_residues_without_touching_the_contacts(panel):
    """A dashed contact ending in mid-air against a ribbon is the thing this fixes."""
    residues, contacts = [], []
    panel.residues_requested.connect(lambda c, labelled: residues.append(c))
    panel.display_requested.connect(lambda c, labelled: contacts.append(c))
    _deliver(panel)
    assert panel.residues.isChecked(), "on by default: the far end is the finding"
    assert {c.residue for c in residues[-1]} == {"ASP189:A", "TRP215:A", "GLY216:A"}

    panel.residues.setChecked(False)
    assert residues[-1] == [], "residues off"
    assert len(contacts[-1]) == 3, "and the dashed contacts stay"

    panel.residues.setChecked(True)
    assert len(residues[-1]) == 3


def test_hiding_a_kind_hides_its_residues_too(panel):
    residues = []
    panel.residues_requested.connect(lambda c, labelled: residues.append(c))
    _deliver(panel)
    panel.legend._boxes["Hydrophobic"].setChecked(False)
    assert "TRP215:A" not in {c.residue for c in residues[-1]}, \
        "a residue drawn for a contact that is no longer shown is a claim with nothing behind it"


def test_clearing_the_pose_clears_the_residues(panel):
    residues = []
    panel.residues_requested.connect(lambda c, labelled: residues.append(c))
    _deliver(panel)
    panel.clear_pose()
    assert residues[-1] == []


def test_the_3d_switch_clears_the_view_without_losing_the_result(panel):
    _deliver(panel)
    panel.show_3d.setChecked(False)
    assert panel.visible_contacts() == []
    assert panel.table.rowCount() == 3, "the table keeps what was found"
    panel.show_3d.setChecked(True)
    assert len(panel.visible_contacts()) == 3


def test_choosing_another_pose_clears_the_old_sticks(panel):
    drawn = []
    panel.display_requested.connect(lambda contacts, labelled: drawn.append(contacts))
    _deliver(panel)
    assert drawn[-1]
    panel.set_pose(_Outcome(), 0)
    assert drawn[-1] == [], "sticks from the previous pose must not linger"


def test_a_contact_missing_an_end_is_not_drawn(qapp):
    """A stick drawn from a guessed position reads as evidence, so it is skipped."""
    from mds.render.mol3d import Mol3DViewer

    calls = []
    viewer = Mol3DViewer.__new__(Mol3DViewer)
    viewer._call = lambda fn, *args: calls.append((fn, args))
    viewer.show_interactions(_contacts(), True)
    fn, (drawn, labelled) = calls[0]
    assert fn == "showInteractions" and labelled is True
    assert len(drawn) == 2, "the contact with no coordinates is left out"
    assert drawn[0]["color"] == INTERACTION_COLORS["HBDonor"]
    assert "3.00" in drawn[0]["label"], "the distance is written on the stick"


def test_the_interaction_colours_cover_every_kind_the_analysis_reports():
    from mds.chem.interactions import _INTERACTION_LABELS

    missing = set(_INTERACTION_LABELS) - set(INTERACTION_COLORS)
    assert not missing, f"no colour for {sorted(missing)}"


def test_a_distance_based_classification_is_never_mistaken_for_a_prolif_one(panel):
    """The packaged build falls back to distances, and the screen has to say so.

    Without this the two backends look alike, and a user would read an over-reported
    distance candidate as a pose that passed ProLIF's angle rules.
    """
    _deliver(panel, _result(backend="distance", caveat=DISTANCE_CAVEAT))

    assert panel.caveat.text() == DISTANCE_CAVEAT
    assert "(distance-based)" in panel.status.text()
    # The diagram is drawn from the contacts, so every backend gets one: a missing diagram
    # must not be blamed on the backend any more.
    assert "ProLIF" not in panel._placeholder.text()


def test_a_prolif_classification_keeps_the_prolif_caveat(panel):
    _deliver(panel)

    assert panel.caveat.text() == INTERACTION_CAVEAT
    assert "distance-based" not in panel.status.text()
