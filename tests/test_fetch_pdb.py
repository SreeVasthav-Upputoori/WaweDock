"""Fetching an entry from the PDB, including the entries that have no PDB file.

The RCSB answers 404 for the ``.pdb`` of any entry too large or too complex for the
fixed-width format, which is a growing share of what people want to dock against. The job
has to notice that, take the mmCIF, and convert it without asking; these tests pin what it
does in each case, and what it tells the user when the file it loads is not quite the file
they asked for.
"""

import urllib.error
import urllib.request

import gemmi
import pytest

from mds.jobs.runner import UNKNOWN_PROGRESS, JobCancelled
from mds.jobs.science_jobs import FetchPdbJob, _convert_to_pdb


class _Ctx:
    """A JobContext that records the steps instead of emitting them."""

    def __init__(self, cancel_after: int | None = None) -> None:
        self.steps: list[tuple[float, str]] = []
        self._cancel_after = cancel_after

    def progress(self, percent, message=""):
        self.steps.append((percent, message))

    def check_cancelled(self):
        if self._cancel_after is not None and len(self.steps) >= self._cancel_after:
            raise JobCancelled()

    @property
    def messages(self) -> str:
        return " | ".join(message for _p, message in self.steps)


class _Response:
    def __init__(self, data: bytes, length: bool = True) -> None:
        self._data = data
        self._at = 0
        #: files.rcsb.org sends everything chunked, so no length is the real-world case.
        self.headers = {"Content-Length": str(len(data))} if length else {}

    def read(self, size=None):
        chunk = self._data[self._at:] if size is None else self._data[self._at:self._at + size]
        self._at += len(chunk)
        return chunk

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        return False


def _serve(monkeypatch, files: dict[str, bytes], length: bool = True):
    """Stand in for files.rcsb.org, serving only the extensions in ``files``."""
    asked: list[str] = []

    def opener(url, timeout=0):
        asked.append(url)
        for extension, data in files.items():
            if url.endswith("." + extension):
                return _Response(data, length)
        raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)

    monkeypatch.setattr(urllib.request, "urlopen", opener)
    return asked


#: A two-atom structure, enough for gemmi to read and write back.
_PDB = (b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C  \n"
        b"ATOM      2  CA  ALA A   2       3.800   0.000   0.000  1.00 20.00           C  \n"
        b"END\n")


def _mmcif_of(pdb_bytes: bytes, tmp_path) -> bytes:
    source = tmp_path / "source.pdb"
    source.write_bytes(pdb_bytes)
    structure = gemmi.read_structure(str(source))
    structure.setup_entities()
    return structure.make_mmcif_document().as_string().encode()


# ---------------------------------------------------------------- the ordinary entry


def test_a_legacy_pdb_file_is_used_as_it_is(tmp_path, monkeypatch):
    asked = _serve(monkeypatch, {"pdb": _PDB})
    result = FetchPdbJob("1hsg", tmp_path).run(_Ctx())

    assert result.fmt == "pdb" and result.converted is False and result.note == ""
    assert result.path == tmp_path / "1HSG.pdb" and result.path.read_bytes() == _PDB
    assert asked == ["https://files.rcsb.org/download/1HSG.pdb"], "no mmCIF asked for"


def test_the_id_is_checked_before_anything_is_downloaded(tmp_path, monkeypatch):
    asked = _serve(monkeypatch, {"pdb": _PDB})
    for bad in ("1HS", "1HSGG", "1H G"):
        with pytest.raises(ValueError, match="not a valid"):
            FetchPdbJob(bad, tmp_path).run(_Ctx())
    assert asked == []


# ------------------------------------------------------- the entry with no PDB file


def test_an_entry_with_no_pdb_file_is_taken_as_mmcif_and_converted(tmp_path, monkeypatch):
    cif = _mmcif_of(_PDB, tmp_path)
    asked = _serve(monkeypatch, {"cif": cif})
    ctx = _Ctx()

    result = FetchPdbJob("6qz9", tmp_path).run(ctx)

    assert [url.rsplit(".", 1)[1] for url in asked] == ["pdb", "cif"], "legacy format tried first"
    assert result.fmt == "pdb" and result.converted is True
    assert result.path == tmp_path / "6QZ9.pdb"
    assert (tmp_path / "6QZ9.cif").exists(), "the mmCIF is kept beside it"
    # The converted file is a real structure, not a copy of the mmCIF under a .pdb name.
    converted = gemmi.read_structure(str(result.path))
    assert sum(len(residue) for chain in converted[0] for residue in chain) == 2
    assert "no legacy pdb file" in ctx.messages.lower()
    assert "converting" in ctx.messages.lower(), "the user is told what is happening"


def test_the_download_reports_how_far_it_has_got(tmp_path, monkeypatch):
    """A 200 MB mmCIF with no progress reads as a hung application."""
    _serve(monkeypatch, {"cif": _mmcif_of(_PDB, tmp_path) + b"#" * (1 << 20)})
    ctx = _Ctx()
    FetchPdbJob("6qz9", tmp_path).run(ctx)
    downloads = [p for p, m in ctx.steps if "Downloading" in m]
    assert len(downloads) > 1 and downloads == sorted(downloads), "rises as bytes arrive"
    assert any("MB" in m for _p, m in ctx.steps)


def test_a_download_with_no_length_says_it_cannot_say_how_far(tmp_path, monkeypatch):
    """The RCSB sends every file chunked, so this is the path that runs in practice."""
    _serve(monkeypatch, {"pdb": _PDB * 400}, length=False)
    ctx = _Ctx()
    FetchPdbJob("1hsg", tmp_path).run(ctx)
    downloads = [(p, m) for p, m in ctx.steps if "Downloading" in m]
    assert downloads, "the download still reports itself"
    assert all(p == UNKNOWN_PROGRESS for p, _m in downloads), \
        "a bar parked at one number for minutes reads as a stuck job"
    assert all("MB" in m for _p, m in downloads), "the megabyte count carries the news instead"
    assert "of" not in downloads[-1][1], "no total to compare against, so none is claimed"


def test_a_cancelled_download_stops_rather_than_finishing(tmp_path, monkeypatch):
    _serve(monkeypatch, {"pdb": _PDB})
    with pytest.raises(JobCancelled):
        FetchPdbJob("1hsg", tmp_path).run(_Ctx(cancel_after=1))
    assert not (tmp_path / "1HSG.pdb").exists()


def test_neither_format_present_says_so_rather_than_failing_obscurely(tmp_path, monkeypatch):
    _serve(monkeypatch, {})
    with pytest.raises(RuntimeError, match="neither a PDB nor an mmCIF"):
        FetchPdbJob("9zzz", tmp_path).run(_Ctx())


def test_a_download_error_that_is_not_404_is_not_mistaken_for_a_missing_format(tmp_path,
                                                                               monkeypatch):
    def opener(url, timeout=0):
        raise urllib.error.HTTPError(url, 503, "Service Unavailable", {}, None)
    monkeypatch.setattr(urllib.request, "urlopen", opener)
    with pytest.raises(RuntimeError, match="Download failed"):
        FetchPdbJob("1hsg", tmp_path).run(_Ctx())


# -------------------------------------------------------------- the conversion itself


def test_conversion_renames_chains_only_when_it_has_to_and_says_when_it_did(tmp_path):
    source = tmp_path / "in.pdb"
    source.write_bytes(_PDB)
    structure = gemmi.read_structure(str(source))
    structure.setup_entities()
    cif = tmp_path / "long.cif"
    structure[0][0].name = "LongChainName"
    cif.write_text(structure.make_mmcif_document().as_string())

    note = _convert_to_pdb(cif, tmp_path / "out.pdb")

    assert note and "renamed" in note, "a silent rename would make residue labels a lie"
    assert (tmp_path / "out.pdb").exists()
    assert len(gemmi.read_structure(str(tmp_path / "out.pdb"))[0][0].name) == 1


def test_a_plain_conversion_reports_nothing_to_tell(tmp_path):
    source = tmp_path / "in.pdb"
    source.write_bytes(_PDB)
    structure = gemmi.read_structure(str(source))
    structure.setup_entities()
    cif = tmp_path / "plain.cif"
    cif.write_text(structure.make_mmcif_document().as_string())

    assert _convert_to_pdb(cif, tmp_path / "out.pdb") == ""


def test_an_entry_the_format_cannot_hold_keeps_its_mmcif(tmp_path, monkeypatch):
    """Renaming chains does not rescue every entry, and half a PDB file is worse than none."""
    cif = _mmcif_of(_PDB, tmp_path)
    _serve(monkeypatch, {"cif": cif})
    monkeypatch.setattr("mds.jobs.science_jobs._convert_to_pdb", lambda *_a: None)

    result = FetchPdbJob("3j3q", tmp_path).run(_Ctx())

    assert result.fmt == "mmcif" and result.path == tmp_path / "3J3Q.cif"
    assert result.converted is False
    assert "could not be converted" in result.note
    assert "mmCIF file has been loaded instead" in result.note


def test_a_failed_conversion_leaves_no_half_written_pdb_behind(tmp_path):
    source = tmp_path / "in.pdb"
    source.write_bytes(_PDB)
    structure = gemmi.read_structure(str(source))
    structure.setup_entities()
    cif = tmp_path / "x.cif"
    cif.write_text(structure.make_mmcif_document().as_string())
    out = tmp_path / "out.pdb"

    def explode(_self, _path):
        out.write_text("half a file")
        raise RuntimeError("chain name too long for the PDB format")

    monkeypatch_target = gemmi.Structure.write_pdb
    try:
        gemmi.Structure.write_pdb = explode
        assert _convert_to_pdb(cif, out) is None
    finally:
        gemmi.Structure.write_pdb = monkeypatch_target
    assert not out.exists()
