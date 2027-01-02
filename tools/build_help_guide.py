"""Render ``docs/help-guide.md`` into the guide the application opens.

Help > User Guide opens ``mds/assets/help-guide.html``. That page used to be written by
hand beside the Markdown one, and the two drifted apart: by the time this tool was
written they disagreed about the number of workspaces, the name of a panel and which
backend draws the 2D diagram. There is now one source, the Markdown file, and this tool
renders it, so a correction has one place to be made.

The renderer is deliberately small. It handles exactly the Markdown the guide uses:
headings, paragraphs, bullet and numbered lists, tables, fenced code, block quotes and
standalone images, with bold, italic, inline code and links inside them. Anything else
is left as text rather than silently half-rendered, and an unknown construct is reported
instead of being dropped.

Run it after editing the guide::

    .\\.venv\\Scripts\\python.exe tools\\build_help_guide.py
"""

from __future__ import annotations

import html
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "docs" / "help-guide.md"
TARGET = ROOT / "mds" / "assets" / "help-guide.html"

#: The Markdown reaches the images from docs/, the page from mds/assets/. Only the part
#: that differs is removed, so the page keeps the help-images/ folder in its own links.
IMAGE_PREFIX = "../mds/assets/"

#: Sections the page renders its own way. The table of contents becomes the sidebar.
SKIP_SECTIONS = {"Contents"}

STYLE = """
    :root {
      --navy: #17324d;
      --blue: #246bce;
      --blue-soft: #eef5ff;
      --amber: #fff4d6;
      --amber-border: #d3a62b;
      --text: #263746;
      --muted: #667784;
      --line: #dbe4ec;
      --paper: #ffffff;
      --page: #f4f7fa;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      color: var(--text);
      background: var(--page);
      font-family: "Segoe UI", Arial, sans-serif;
      line-height: 1.55;
    }
    .shell { max-width: 1180px; margin: 28px auto; display: grid; grid-template-columns: 250px 1fr; gap: 24px; }
    nav {
      position: sticky;
      top: 28px;
      align-self: start;
      max-height: calc(100vh - 56px);
      overflow-y: auto;
      background: var(--paper);
      border: 1px solid var(--line);
      border-radius: 10px;
      padding: 18px;
    }
    nav strong { display: block; color: var(--navy); margin-bottom: 8px; }
    nav a { display: block; color: var(--blue); text-decoration: none; padding: 5px 0; font-size: 14px; }
    nav a:hover { text-decoration: underline; }
    main {
      background: var(--paper);
      border: 1px solid var(--line);
      border-radius: 10px;
      padding: 36px 44px 50px;
    }
    h1, h2, h3 { color: var(--navy); line-height: 1.22; }
    h1 { font-size: 34px; margin: 0 0 8px; }
    h2 { font-size: 24px; margin-top: 42px; padding-top: 18px; border-top: 1px solid var(--line); }
    h3 { font-size: 18px; margin-top: 26px; }
    .subtitle { color: var(--muted); font-size: 18px; margin: 0 0 24px; }
    .callout {
      border-left: 4px solid var(--blue);
      background: var(--blue-soft);
      border-radius: 4px;
      padding: 14px 16px;
      margin: 18px 0;
    }
    .callout p { margin: 0; }
    .warning {
      border-left-color: var(--amber-border);
      background: var(--amber);
    }
    ol.steps { counter-reset: step; padding: 0; list-style: none; }
    ol.steps > li { position: relative; margin: 10px 0; padding-left: 38px; }
    ol.steps > li::before {
      counter-increment: step;
      content: counter(step);
      position: absolute; left: 0; top: -1px;
      width: 28px; height: 28px;
      border-radius: 50%;
      background: var(--navy);
      color: white;
      text-align: center;
      line-height: 28px;
      font-weight: 700;
    }
    ul { padding-left: 22px; }
    ul li { margin: 7px 0; }
    figure {
      margin: 22px 0 30px;
      border: 1px solid var(--line);
      border-radius: 8px;
      overflow: hidden;
      background: #fafdff;
    }
    /* Never blown up past its own pixels: the fetch window is a small dialog, and
       stretching it to the column width only made it blurry. */
    figure img { display: block; max-width: 100%; height: auto; margin: 0 auto; }
    figcaption { padding: 10px 14px; color: var(--muted); font-size: 13px; border-top: 1px solid var(--line); }
    table { width: 100%; border-collapse: collapse; margin: 14px 0 22px; }
    th, td { border: 1px solid var(--line); padding: 9px 11px; text-align: left; vertical-align: top; }
    th { background: #edf3f8; color: var(--navy); }
    code { background: #edf2f5; border-radius: 4px; padding: 2px 5px; font-size: 92%; }
    pre { background: #172330; color: #f3f7fa; padding: 14px; border-radius: 6px; overflow-x: auto; }
    pre code { background: none; color: inherit; padding: 0; }
    hr { border: 0; border-top: 1px solid var(--line); margin: 30px 0; }
    .footer { margin-top: 44px; border-top: 1px solid var(--line); padding-top: 18px; color: var(--muted); font-size: 13px; }
    @media (max-width: 900px) {
      .shell { display: block; margin: 0; }
      nav { position: static; border-radius: 0; max-height: none; }
      main { border-radius: 0; padding: 28px 20px 40px; }
    }
"""


def slug(text: str) -> str:
    """The anchor GitHub would give this heading, so both guides link alike."""
    text = re.sub(r"[^\w\s-]", "", text.lower())
    return re.sub(r"[\s_]+", "-", text).strip("-")


def inline(text: str) -> str:
    """Bold, italic, inline code and links, with everything else escaped."""
    pieces: list[str] = []

    def keep(markup: str) -> str:
        pieces.append(markup)
        return f"\x00{len(pieces) - 1}\x00"

    # Code first: nothing inside a code span is markup.
    text = re.sub(r"`([^`]+)`", lambda m: keep(f"<code>{html.escape(m.group(1))}</code>"), text)
    text = re.sub(r"!\[([^\]]*)\]\(([^)]+)\)",
                  lambda m: keep(f'<img src="{html.escape(image_src(m.group(2)))}" '
                                 f'alt="{html.escape(m.group(1))}">'), text)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)",
                  lambda m: keep(f'<a href="{html.escape(m.group(2))}">{inline(m.group(1))}</a>'), text)
    text = html.escape(text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<![*\w])\*([^*]+)\*(?!\w)", r"<em>\1</em>", text)
    return re.sub(r"\x00(\d+)\x00", lambda m: pieces[int(m.group(1))], text)


def image_src(path: str) -> str:
    return path[len(IMAGE_PREFIX):] if path.startswith(IMAGE_PREFIX) else path


class Renderer:
    """Markdown lines in, HTML blocks out."""

    def __init__(self, lines: list[str]) -> None:
        self.lines = lines
        self.i = 0
        self.out: list[str] = []
        self.sections: list[tuple[str, str]] = []   # (anchor, title) for the sidebar
        self.title = ""
        self.subtitle = ""
        self.open_section = False
        self.unknown: list[str] = []

    # ------------------------------------------------------------- small helpers
    def peek(self, ahead: int = 0) -> str | None:
        position = self.i + ahead
        return self.lines[position] if position < len(self.lines) else None

    def emit(self, markup: str) -> None:
        self.out.append(markup)

    def close_section(self) -> None:
        if self.open_section:
            self.emit("      </section>")
            self.open_section = False

    # ------------------------------------------------------------------ the loop
    def run(self) -> None:
        skipping = False
        while self.i < len(self.lines):
            line = self.lines[self.i]
            stripped = line.strip()
            if not stripped:
                self.i += 1
                continue
            if stripped.startswith("## "):
                heading = stripped[3:].strip()
                skipping = re.sub(r"^\d+\.\s*", "", heading) in SKIP_SECTIONS
                self.i += 1
                if not skipping:
                    self.section(heading)
                continue
            if skipping:
                self.i += 1
                continue
            self.block(stripped)

        self.close_section()
        if self.unknown:
            raise SystemExit("These lines are not Markdown this renderer understands:\n  "
                             + "\n  ".join(self.unknown))

    def section(self, heading: str) -> None:
        self.close_section()
        anchor = slug(heading)
        # The sidebar drops the leading number: it is a list, and it numbers itself.
        self.sections.append((anchor, re.sub(r"^\d+\.\s*", "", heading)))
        self.emit(f'      <section id="{anchor}">')
        self.emit(f"        <h2>{inline(heading)}</h2>")
        self.open_section = True

    def block(self, stripped: str) -> None:
        line = self.lines[self.i]
        if stripped.startswith("# "):
            self.title = stripped[2:].strip()
            self.i += 1
            return
        if stripped.startswith("### "):
            self.emit(f"        <h3>{inline(stripped[4:].strip())}</h3>")
            self.i += 1
            return
        if stripped == "---":
            self.i += 1
            return
        if stripped.startswith("```"):
            return self.code()
        if stripped.startswith("> "):
            return self.quote()
        if stripped.startswith("|"):
            return self.table()
        if re.match(r"^!\[[^\]]*\]\([^)]+\)$", stripped):
            return self.figure(stripped)
        if stripped.startswith("- "):
            return self.bullets()
        if re.match(r"^\d+\.\s", stripped):
            return self.numbers()
        if line.startswith(" ") and self.out:
            # A continuation line outside a list is a mistake worth reporting.
            self.unknown.append(stripped)
            self.i += 1
            return
        return self.paragraph()

    # ----------------------------------------------------------------- the blocks
    def gather(self, test) -> list[str]:
        block: list[str] = []
        while self.i < len(self.lines) and test(self.lines[self.i]):
            block.append(self.lines[self.i])
            self.i += 1
        return block

    def paragraph(self) -> None:
        body = self.gather(lambda l: bool(l.strip()) and not re.match(
            r"^\s*(#{1,3} |[-*] |\d+\.\s|\||>|```|!\[)", l))
        text = " ".join(part.strip() for part in body)
        if text == "---":
            return
        if not self.title:
            self.title = text
            return
        if not self.subtitle and text.startswith("**") and text.endswith("**"):
            self.subtitle = text.strip("*")
            return
        self.emit(f"        <p>{inline(text)}</p>")

    def code(self) -> None:
        self.i += 1                       # the opening fence
        body = self.gather(lambda l: not l.strip().startswith("```"))
        self.i += 1                       # the closing fence
        self.emit("        <pre><code>" + html.escape("\n".join(body)) + "</code></pre>")

    def quote(self) -> None:
        body = self.gather(lambda l: l.strip().startswith(">"))
        text = " ".join(part.strip().lstrip(">").strip() for part in body)
        # "Important" is the one that stops a reader; it gets the amber callout.
        kind = "callout warning" if text.startswith("**Important") else "callout"
        self.emit(f'        <div class="{kind}"><p>{inline(text)}</p></div>')

    def figure(self, stripped: str) -> None:
        match = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
        alt, source = match.group(1), image_src(match.group(2))
        self.i += 1
        self.emit("        <figure>")
        self.emit(f'          <img src="{html.escape(source)}" alt="{html.escape(alt)}">')
        self.emit(f"          <figcaption>{inline(alt)}</figcaption>")
        self.emit("        </figure>")

    def table(self) -> None:
        rows = [r.strip() for r in self.gather(lambda l: l.strip().startswith("|"))]
        cells = [[c.strip() for c in row.strip("|").split("|")] for row in rows]
        if len(cells) < 2 or not all(set(c) <= set("-: ") for c in cells[1]):
            self.unknown.append(rows[0])
            return
        self.emit("        <table>")
        self.emit("          <tr>" + "".join(f"<th>{inline(c)}</th>" for c in cells[0]) + "</tr>")
        for row in cells[2:]:
            self.emit("          <tr>" + "".join(f"<td>{inline(c)}</td>" for c in row) + "</tr>")
        self.emit("        </table>")

    def items(self, marker: re.Pattern) -> list[str]:
        """One list: each item is its first line plus the lines indented under it."""
        items: list[str] = []
        while self.i < len(self.lines):
            line = self.lines[self.i]
            if marker.match(line):
                items.append(marker.sub("", line).strip())
                self.i += 1
            elif line.startswith("  ") and line.strip() and items:
                items[-1] += " " + line.strip()
                self.i += 1
            else:
                break
        return items

    def bullets(self) -> None:
        items = self.items(re.compile(r"^- "))
        self.emit("        <ul>")
        for item in items:
            self.emit(f"          <li>{inline(item)}</li>")
        self.emit("        </ul>")

    def numbers(self) -> None:
        items = self.items(re.compile(r"^\d+\.\s+"))
        self.emit('        <ol class="steps">')
        for item in items:
            self.emit(f"          <li>{inline(item)}</li>")
        self.emit("        </ol>")


def render(markdown: str) -> str:
    renderer = Renderer(markdown.replace("\r\n", "\n").split("\n"))
    renderer.run()
    nav = "\n".join(f'      <a href="#{anchor}">{html.escape(title)}</a>'
                    for anchor, title in renderer.sections)
    subtitle = (f'      <p class="subtitle">{inline(renderer.subtitle)}</p>\n'
                if renderer.subtitle else "")
    return (
        "<!doctype html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="utf-8">\n'
        '  <meta name="viewport" content="width=device-width, initial-scale=1">\n'
        f"  <title>{html.escape(renderer.title)}</title>\n"
        "  <!-- Generated by tools/build_help_guide.py from docs/help-guide.md. Edit that file. -->\n"
        f"  <style>{STYLE}  </style>\n"
        "</head>\n"
        "<body>\n"
        '  <div class="shell">\n'
        "    <nav>\n"
        "      <strong>WaweDock Guide</strong>\n"
        f"{nav}\n"
        "    </nav>\n"
        "    <main>\n"
        f"      <h1>{html.escape(renderer.title)}</h1>\n"
        f"{subtitle}"
        + "\n".join(renderer.out) + "\n"
        '      <div class="footer">WaweDock User Guide. Use Help &gt; Scientific Interpretation '
        "Notice for the short reminder, and Help &gt; About WaweDock for versions.</div>\n"
        "    </main>\n"
        "  </div>\n"
        "</body>\n"
        "</html>\n"
    )


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    check = "--check" in argv
    page = render(SOURCE.read_text(encoding="utf-8"))
    if check:
        current = TARGET.read_text(encoding="utf-8") if TARGET.is_file() else ""
        if current != page:
            print(f"{TARGET.relative_to(ROOT)} is out of date; run tools/build_help_guide.py")
            return 1
        print(f"{TARGET.relative_to(ROOT)} is up to date")
        return 0
    TARGET.write_text(page, encoding="utf-8", newline="\n")
    print(f"{TARGET.relative_to(ROOT)}  {len(page) / 1000:.1f} kB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
