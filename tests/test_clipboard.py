"""Moving structures in and out of WaweDock on the clipboard and on a drag."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QMimeData, QUrl
from PySide6.QtWidgets import QApplication

from mds.gui import clipboard, windows
from mds.gui.main_window import MainWindow
from mds.project import Project

DATA = Path(__file__).parent / "data"


@pytest.fixture
def opened(qapp, settings):
    """Windows opened through the registry, all closed again afterwards."""
    made: list[MainWindow] = []

    def open_one() -> MainWindow:
        window = windows.open_window(settings, use_viewer=False)
        made.append(window)
        return window

    yield open_one
    for window in reversed(made):
        window.close()
    for window in list(windows.windows()):
        windows.forget(window)


def test_a_copied_object_travels_as_both_wavedock_and_plain_text():
    mime = clipboard.payload("ligand", "benzamidine", "sdf", "MOL BLOCK\nM  END\n",
                             {"Type": "Ligand"})
    assert mime.hasText() and "M  END" in mime.text(), \
        "pasting into a text editor or another program must give usable text"
    back = clipboard.read_payload(mime)
    assert back["kind"] == "ligand" and back["name"] == "benzamidine"
    assert back["format"] == "sdf" and back["properties"] == {"Type": "Ligand"}


def test_a_clipboard_without_our_payload_reads_as_nothing():
    plain = QMimeData()
    plain.setText("just some words")
    assert clipboard.read_payload(plain) is None
    broken = QMimeData()
    broken.setData(clipboard.MIME, b"{not json")
    assert clipboard.read_payload(broken) is None, "another process can write anything"
    empty = QMimeData()
    empty.setData(clipboard.MIME, b'{"format": "sdf", "data": "   "}')
    assert clipboard.read_payload(empty) is None


def test_an_object_we_cannot_write_is_refused_rather_than_mangled():
    with pytest.raises(ValueError):
        clipboard.payload("protein", "x", "pdbqt", "data")


@pytest.mark.parametrize("text, expected", [
    ("ATOM      1  N   ALA A   1      11.1  22.2  33.3  1.00  0.00           N", "pdb"),
    ("data_1ABC\n_atom_site.group_PDB", "cif"),
    ("benzamidine\n  RDKit\n\n  9  9  0  0\nM  END", "sdf"),
    ("c1ccccc1C(=N)N", "smiles"),
    ("", ""),
    ("Dear colleague, please find the results attached.", ""),
])
def test_pasted_text_is_recognised_by_shape(text, expected):
    assert clipboard.sniff(text) == expected


def test_copying_a_ligand_puts_it_on_the_clipboard(opened, tmp_path):
    from rdkit import Chem
    window = opened()
    window.controller.set_project(Project.create(tmp_path / "copyproj"))
    assert window.controller.add_smiles("c1ccccc1C(=N)N", "benzamidine")
    window.project_explorer.upsert_object("Ligands", "benzamidine", {"Type": "Ligand"},
                                          kind="ligand")
    window.project_explorer.select_object("benzamidine")
    window._copy_object()
    obj = clipboard.read_payload(QApplication.clipboard().mimeData())
    assert obj is not None and obj["format"] == "sdf"
    assert Chem.MolFromMolBlock(obj["data"]) is not None

    window._copy_smiles()
    assert Chem.MolFromSmiles(QApplication.clipboard().text()) is not None


def test_a_ligand_copied_in_one_window_pastes_into_another(opened, tmp_path):
    source, target = opened(), opened()
    source.controller.set_project(Project.create(tmp_path / "from"))
    target.controller.set_project(Project.create(tmp_path / "to"))
    assert source.controller.add_smiles("c1ccccc1C(=N)N", "benzamidine")
    source.project_explorer.upsert_object("Ligands", "benzamidine", {"Type": "Ligand"},
                                          kind="ligand")
    source.project_explorer.select_object("benzamidine")
    source._copy_object()
    # On a real platform this is the desktop's clipboard, which anything else
    # running can take. Say so here, so a clobbered clipboard does not read as
    # a paste that failed.
    assert clipboard.read_payload(QApplication.clipboard().mimeData()) is not None, \
        "the copy did not reach the clipboard, or something else replaced it"

    assert not target.controller.entries
    target._paste()
    assert [e.name for e in target.controller.entries] == ["benzamidine"], \
        "the ligand must arrive in the other window under the name it was copied from"


def test_pasting_a_smiles_string_builds_a_ligand(opened, tmp_path):
    window = opened()
    window.controller.set_project(Project.create(tmp_path / "smi"))
    mime = QMimeData()
    mime.setText("c1ccccc1C(=N)N")
    assert window._accept_mime(mime, source="clipboard")
    assert len(window.controller.entries) == 1


def test_pasting_a_structure_block_opens_it(opened, tmp_path):
    window = opened()
    window.controller.set_project(Project.create(tmp_path / "pdb"))
    mime = QMimeData()
    mime.setText((DATA / "3PTB.pdb").read_text(encoding="utf-8"))
    assert window._accept_mime(mime, source="clipboard")
    assert window.controller.source_pdb is not None


def test_pasting_copied_files_opens_them(opened, tmp_path):
    window = opened()
    window.controller.set_project(Project.create(tmp_path / "files"))
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(DATA / "3PTB.pdb"))])
    assert window._accept_mime(mime, source="clipboard")
    assert window.controller.source_pdb is not None


def test_a_paste_of_nothing_useful_says_so_rather_than_failing(opened, tmp_path):
    window = opened()
    window.controller.set_project(Project.create(tmp_path / "junk"))
    mime = QMimeData()
    mime.setText("Dear colleague, please find the results attached.")
    assert window._accept_mime(mime, source="clipboard") is False
    assert "Nothing WaweDock can open" in window.status.currentMessage()


def test_a_pasted_name_cannot_escape_the_project_folder(opened, tmp_path):
    window = opened()
    project = Project.create(tmp_path / "safe")
    window.controller.set_project(project)
    window._accept_text((DATA / "3PTB.pdb").read_text(encoding="utf-8"), "pdb",
                        "../../evil name")
    written = list((project.root / "originals").glob("*.pdb"))
    assert written, "the paste must land inside the project"
    assert all(".." not in p.name for p in written)
