"""Locations of bundled resources, valid both from source and in a PyInstaller build."""

from __future__ import annotations

import sys
from pathlib import Path


def package_root() -> Path:
    """Directory that contains the ``mds`` package data (``mds/``)."""
    if getattr(sys, "frozen", False):
        return Path(getattr(sys, "_MEIPASS", Path(sys.executable).parent)) / "mds"
    return Path(__file__).resolve().parent.parent


def data_dir() -> Path:
    return package_root() / "data"


def monomer_library_dir() -> Path:
    return data_dir() / "monomers"


def vina_executable() -> Path:
    return data_dir() / "vina" / "vina.exe"


def assets_dir() -> Path:
    return package_root() / "assets"


#: Suffixes :func:`revision_path` adds, so a chain of revisions keeps one base
#: name instead of growing a tail of them.
_REVISION_KINDS = ("edit", "repair")


def revision_base(stem: str) -> str:
    """The original structure name behind a revision stem.

    ``1HVR_edit2`` and ``1HVR_repair1`` both come back as ``1HVR``, so editing a
    revision names the result after the structure rather than after its history.
    """
    base = stem
    while True:
        head, sep, tail = base.rpartition("_")
        if not sep:
            return base
        for kind in _REVISION_KINDS:
            if tail.startswith(kind) and tail[len(kind):].isdigit():
                base = head
                break
        else:
            return base


def revision_path(directory: Path, source_stem: str, kind: str, suffix: str) -> Path:
    """A free, readable path for the next revision of ``source_stem``.

    Revisions are immutable, so each needs a name of its own. Numbering them
    after the structure (``1HVR_edit2.pdb``) says what the file is; the random
    hex the names used to carry did not, and the name is on screen whenever the
    structure is.
    """
    base = revision_base(source_stem) or "structure"
    n = 1
    while True:
        candidate = directory / f"{base}_{kind}{n}{suffix}"
        if not candidate.exists():
            return candidate
        n += 1


def build_edition() -> str:
    """Source installs default to Full; frozen builds declare their installed features."""
    import json
    path=package_root()/'build-info.json'
    if not path.exists(): return 'Full'
    data=json.loads(path.read_text(encoding='utf-8'))
    edition=data.get('edition')
    if edition not in ('Full','Protein'): raise ValueError('Invalid application build edition.')
    return edition
