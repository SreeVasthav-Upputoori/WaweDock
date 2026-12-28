"""PoseLab: give it a reference and a pile of docked compounds, get a ranking.

The point of the screen is that it works on poses this program did not produce,
because that is the case where ranking by binding-mode agreement is worth doing
and nobody can do it by eye. These tests drive it that way.
"""

from __future__ import annotations

import pytest
from conftest import review_screens, wait_until

from mds.chem.pose_consistency import CONSERVED, PARTIAL
from mds.gui.controller import Controller
from mds.jobs import JobRunner
from mds.project import Project


def _pose_file(path, entries, seed=0xC0FFEE):
    """Write a multi-pose SDF whose poses really differ in space."""
    from rdkit import Chem
    from rdkit.Chem import rdDistGeom, rdMolTransforms

    writer = Chem.SDWriter(str(path))
    for name, shift, props in entries:
        mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1C(=O)O"))
        rdDistGeom.EmbedMolecule(mol, randomSeed=seed)
        conformer = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            p = conformer.GetAtomPosition(i)
            conformer.SetAtomPosition(i, (p.x + shift, p.y, p.z))
        mol.SetProp("_Name", name)
        for tag, value in props.items():
            mol.SetProp(tag, str(value))
        writer.write(mol)
    writer.close()
    return path


@pytest.fixture
def poselab(qapp, tmp_path, monkeypatch):
    controller = Controller(JobRunner())
    controller.set_project(Project.create(tmp_path / "project"))
    monkeypatch.setattr(controller, "_require_chemistry", lambda: True)
    screens = review_screens(controller)
    yield screens.poselab
    screens.poselab.close()
    screens.close()


@pytest.fixture
def files(tmp_path):
    reference = _pose_file(tmp_path / "reference.sdf", [("BEN", 0.0, {})])
    poses = _pose_file(tmp_path / "docked.sdf", [
        ("compound A_pose_1", 0.0, {"minimizedAffinity": -8.1}),    # on the reference
        ("compound A_pose_2", 6.0, {"minimizedAffinity": -7.4}),    # well away from it
        ("compound B_pose_1", 0.2, {"minimizedAffinity": -7.9}),
    ])
    return reference, poses


def _load(panel, reference, poses):
    """Load as the buttons do, without putting a modal file dialog on screen."""
    tab = panel.consistency_panel
    tab.source.setCurrentIndex(tab.source.findData("files"))
    assert tab.load_poses([poses])
    assert tab.load_reference(reference)
    return tab


def test_poses_and_a_reference_can_come_from_files(poselab, files):
    tab = _load(poselab, *files)
    assert tab._imported is not None
    assert tab._imported.compounds == ["compound A", "compound B"]
    assert tab.reference.currentData() == "file"
    assert tab.compare_btn.isEnabled(), "with poses and a reference, it can run"


def test_the_run_ranks_them_and_says_how_many_compounds_landed(poselab, files):
    tab = _load(poselab, *files)
    tab.compare_btn.click()
    assert wait_until(lambda: tab.table.rowCount() > 0, 120), tab.status.text()
    assert tab.table.rowCount() == 3
    assert tab.export_btn.isEnabled()
    assert "of 2 compound(s)" in tab.headline.text(), tab.headline.text()
    # The pose sitting on the reference must beat the one 6 A away.
    labels = [tab.table.item(r, 0).text() for r in range(tab.table.rowCount())]
    assert labels[0] != "compound A #2", "the displaced pose must not rank first"


def test_without_loaded_poses_the_run_button_stays_off(poselab):
    tab = poselab.consistency_panel
    tab.source.setCurrentIndex(tab.source.findData("files"))
    assert not tab.compare_btn.isEnabled()
    assert "Load the docked poses" in tab.status.text()


def test_the_import_caveat_is_shown_only_for_imported_poses(poselab):
    tab = poselab.consistency_panel
    assert not tab.import_caveat.isVisible() or tab.source.currentData() == "files"
    tab.source.setCurrentIndex(tab.source.findData("files"))
    assert tab.import_caveat.isVisibleTo(tab)
    tab.source.setCurrentIndex(tab.source.findData("run"))
    assert not tab.import_caveat.isVisibleTo(tab)


def test_selecting_an_imported_row_offers_it_to_the_viewer(poselab, files):
    shown = []
    poselab.imported_pose_requested.connect(lambda name, block: shown.append((name, block)))
    tab = _load(poselab, *files)
    tab.compare_btn.click()
    assert wait_until(lambda: tab.table.rowCount() > 0, 120), tab.status.text()
    tab.table.selectRow(0)
    assert shown, "an imported pose has no run to look it up in, so it is sent as coordinates"
    name, block = shown[-1]
    assert name.startswith("compound ")
    assert "M  END" in block, "the viewer is handed a real mol block"


def test_the_headline_counts_compounds_not_poses(poselab):
    """Ten poses of one compound is one compound, however many of them land."""
    class _Row:
        def __init__(self, compound):
            self.compound = compound

    class _Result:
        def __init__(self, verdict):
            self.verdict = verdict

    tab = poselab.consistency_panel
    tab._rows = [_Row("A"), _Row("A"), _Row("B"), _Row("C")]
    tab._results = [_Result(CONSERVED), _Result("Different"), _Result(PARTIAL),
                    _Result("Outlier")]
    assert tab._headline() == "2 of 3 compound(s) reproduce the reference binding mode"


# ------------------------------------------------------------------ worked example
def test_the_example_loads_real_data_in_one_press(poselab):
    """The example exists so the screen can be tried by someone with no data of their own."""
    tab = poselab.consistency_panel
    assert tab.load_example(), tab.status.text()
    assert tab._imported.compounds == ["aspirin", "benzamidine", "caffeine", "ibuprofen"]
    assert len(tab._imported.poses) == 20
    assert tab.reference.currentData() == "file"
    assert tab.compare_btn.isEnabled()


def test_the_example_carries_the_scores_the_run_actually_produced(poselab):
    """Nothing in the example is invented, so the numbers must be the real ones."""
    tab = poselab.consistency_panel
    assert tab.load_example()
    best = {p.compound: p.score for p in tab._imported.poses if p.rank == 1}
    assert best["benzamidine"] == pytest.approx(-6.017, abs=1e-3)
    assert best["aspirin"] == pytest.approx(-5.422, abs=1e-3)


def test_the_example_can_be_compared_end_to_end(poselab):
    tab = poselab.consistency_panel
    assert tab.load_example()
    tab.compare_btn.click()
    assert wait_until(lambda: tab.table.rowCount() > 0, 180), tab.status.text()
    assert tab.table.rowCount() == 20
    assert "of 4 compound(s)" in tab.headline.text(), tab.headline.text()
    # Benzamidine IS the reference ligand, so its best pose has to come out on top.
    assert tab.table.item(0, 0).text().startswith("benzamidine"), tab.table.item(0, 0).text()


def test_picking_a_ranked_pose_shows_it_without_leaving_poselab(qapp, tmp_path, monkeypatch):
    """Clicking a row must not throw the user off the ranked table.

    At twenty thousand poses the table is the work; a row is picked to look at a
    pose beside it, not to be moved to another screen and have to navigate back.
    """
    from PySide6.QtCore import QSettings
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from mds.chem.workflow import LigandOutcome
    from mds.engines.base import Pose
    from mds.gui.main_window import MainWindow

    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    settings = QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)
    window = MainWindow(settings, use_viewer=False, restore_session=False)
    try:
        outcomes = [LigandOutcome("phenol", "ok", poses=[Pose(1, -7.5, 0, 0, "")],
                                  mols=[mol], reference_rmsd=[None])]
        window.controller.outcomes = outcomes
        window.results_panel.show_outcomes(outcomes)
        window.workspace.select(3)
        assert window.workspace.tabs.currentIndex() == 3

        window.poselab_panel.pose_requested.emit(outcomes[0], 0)
        qapp.processEvents()

        assert window.workspace.tabs.currentIndex() == 3, "PoseLab was left behind"
        assert window.results_panel.review_bar.position.text().startswith("Pose 1")
    finally:
        window.close()
