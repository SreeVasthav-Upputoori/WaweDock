"""The user guide: one source, images that exist, and a shipped page built from it.

The guide used to exist twice, as Markdown in docs/ and as hand-written HTML in
mds/assets/, and the two drifted until they disagreed about panel names and about which
backend draws the 2D diagram. The HTML is now generated, so these tests are what stops
the generated copy from being left behind after an edit, and what stops a picture the
guide points at from going missing.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GUIDE = ROOT / "docs" / "help-guide.md"
PAGE = ROOT / "mds" / "assets" / "help-guide.html"
IMAGES = ROOT / "mds" / "assets" / "help-images"

sys.path.insert(0, str(ROOT / "tools"))


def _markdown() -> str:
    return GUIDE.read_text(encoding="utf-8")


def test_every_picture_the_guide_points_at_is_in_the_repository():
    missing = [target for target in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", _markdown())
               if not (GUIDE.parent / target).resolve().is_file()]
    assert not missing, f"the guide links pictures that do not exist: {missing}"


def test_every_picture_has_text_describing_it():
    """The alt text is also the caption on the generated page, so it cannot be empty."""
    empty = re.findall(r"!\[\s*\]\(([^)]+)\)", _markdown())
    assert not empty, f"these pictures have no description: {empty}"


def test_no_picture_in_the_shipped_folder_is_unused():
    used = {Path(target).name for target in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", _markdown())}
    stale = sorted(p.name for p in IMAGES.glob("*.png") if p.name not in used)
    assert not stale, f"these pictures are shipped but no longer used: {stale}"


def test_the_page_the_application_opens_is_built_from_the_guide():
    import build_help_guide

    assert build_help_guide.main(["--check"]) == 0, (
        "mds/assets/help-guide.html is out of date; run tools/build_help_guide.py")


def test_the_page_shows_the_pictures_beside_it():
    page = PAGE.read_text(encoding="utf-8")
    for source in re.findall(r'<img src="([^"]+)"', page):
        assert (PAGE.parent / source).is_file(), f"the page links a missing picture: {source}"


def test_neither_guide_uses_an_em_or_en_dash():
    """A house rule for everything the user reads, and these are read the most."""
    for path in (GUIDE, PAGE):
        text = path.read_text(encoding="utf-8")
        assert "\u2014" not in text and "\u2013" not in text, f"{path.name} contains a long dash"
