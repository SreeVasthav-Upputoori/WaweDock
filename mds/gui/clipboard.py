"""Carrying molecular objects on the clipboard and on a drag.

An object copied in WaweDock travels two ways at once.  The private payload
carries the structure text together with what the object is, so pasting into
another WaweDock window restores it exactly.  The same data also goes on as
plain text, so pasting into a text editor, a modelling program or a web form
gives something usable there.

Pasted text is untrusted: :func:`sniff` only says what a block looks like, and
the chemistry readers that already handle files decide whether it really parses.
"""

from __future__ import annotations

import json

from PySide6.QtCore import QMimeData

#: Our own clipboard and drag format. The name is ours, so nothing else writes it.
MIME = "application/x-wawedock-object"

#: What :func:`sniff` can recognise, and the file suffix each one is written as.
SUFFIX = {"pdb": ".pdb", "cif": ".cif", "sdf": ".sdf", "smiles": ".smi"}


def payload(kind: str, name: str, fmt: str, data: str,
            properties: dict | None = None) -> QMimeData:
    """Clipboard data for one object, in both the private and the text form."""
    if fmt not in SUFFIX:
        raise ValueError(f"Cannot put a {fmt!r} object on the clipboard")
    mime = QMimeData()
    mime.setData(MIME, json.dumps({"kind": kind, "name": name, "format": fmt,
                                   "data": data, "properties": properties or {}},
                                  ensure_ascii=False).encode("utf-8"))
    mime.setText(data)
    return mime


def read_payload(mime: QMimeData) -> dict | None:
    """The object in ``mime``, or None if it carries none of ours.

    The payload comes from another process in the general case, so a truncated
    or hand-written one must read as "nothing here" rather than raise.
    """
    if not mime.hasFormat(MIME):
        return None
    try:
        obj = json.loads(bytes(mime.data(MIME)).decode("utf-8"))
    except (UnicodeDecodeError, ValueError):
        return None
    if not isinstance(obj, dict) or obj.get("format") not in SUFFIX:
        return None
    if not isinstance(obj.get("data"), str) or not obj["data"].strip():
        return None
    obj.setdefault("kind", "")
    obj["name"] = str(obj.get("name") or "pasted")
    if not isinstance(obj.get("properties"), dict):
        obj["properties"] = {}
    return obj


def sniff(text: str) -> str:
    """What a pasted block looks like: ``pdb``, ``cif``, ``sdf``, ``smiles`` or ``""``.

    This reads the shape of the text only. Whether it is valid chemistry is for
    the readers to say, the same ones that read the equivalent file.
    """
    body = text.strip()
    if not body:
        return ""
    lines = body.splitlines()
    starts = tuple(line[:6] for line in lines)
    if any(s.startswith(("ATOM  ", "HETATM")) for s in starts):
        return "pdb"
    if body.startswith("data_") or any(line.startswith("_atom_site.") for line in lines):
        return "cif"
    # An SDF/MOL counts atoms and bonds on its fourth line and ends its first
    # record with M  END; either mark alone is enough to route it to the reader.
    if any(line.strip() == "M  END" for line in lines) or "$$$$" in body:
        return "sdf"
    if len(lines) >= 4 and lines[3][:6].strip().isdigit() and lines[3][6:9].strip().isdigit():
        return "sdf"
    if len(lines) == 1 and " " not in body.strip() and len(body) <= 600:
        return "smiles"
    return ""
