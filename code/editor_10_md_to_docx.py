"""Rebuild manuscript/CT_MERGED_MANUSCRIPT.docx from the Markdown source.

Deterministic converter so that the .docx never drifts from the .md that the
compliance checks in editor_02_p0_compliance.py actually read.

Mapping
    # / ## / ###        -> Heading 1 / 2 / 3
    - item             -> List Bullet
    1. item            -> List Number
    > quote            -> Normal (marker kept verbatim)
    | a | b |          -> Table Grid, first row treated as header
    ---                -> skipped (horizontal rule)
    everything else     -> Normal
Inline **bold** and *italic* are converted to runs.
"""

from __future__ import annotations

import re
import pathlib

import docx
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
DST = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.docx"

INLINE = re.compile(r"(\*\*\*.+?\*\*\*|\*\*.+?\*\*|\*[^*\n]+?\*)")


def add_runs(par, text):
    """Append inline-formatted runs to a paragraph."""
    for piece in INLINE.split(text):
        if not piece:
            continue
        if piece.startswith("***") and piece.endswith("***") and len(piece) > 6:
            r = par.add_run(piece[3:-3])
            r.bold = True
            r.italic = True
        elif piece.startswith("**") and piece.endswith("**") and len(piece) > 4:
            r = par.add_run(piece[2:-2])
            r.bold = True
        elif piece.startswith("*") and piece.endswith("*") and len(piece) > 2:
            r = par.add_run(piece[1:-1])
            r.italic = True
        else:
            par.add_run(piece)


def split_row(line):
    """Split a Markdown table row on unescaped pipes."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells, buf, i = [], "", 0
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            buf += "|"
            i += 2
            continue
        if s[i] == "|":
            cells.append(buf.strip())
            buf = ""
            i += 1
            continue
        buf += s[i]
        i += 1
    cells.append(buf.strip())
    return cells


def is_separator(line):
    s = line.strip()
    return bool(s) and set(s) <= set("|-: ") and "-" in s


def main():
    text = SRC.read_text(encoding="utf-8")
    lines = text.split("\n")

    doc = docx.Document()
    sec = doc.sections[0]
    sec.page_width = docx.shared.Emu(7772400)
    sec.page_height = docx.shared.Emu(10058400)
    for attr in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
        setattr(sec, attr, Cm(2.5))

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)

    n_par = n_tab = 0
    i = 0
    while i < len(lines):
        raw = lines[i]
        s = raw.strip()

        if not s:
            i += 1
            continue
        if re.fullmatch(r"-{3,}", s):
            i += 1
            continue

        # ---- table block
        if s.startswith("|"):
            block = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                block.append(lines[i])
                i += 1
            rows = [r for r in block if not is_separator(r)]
            grid = [split_row(r) for r in rows]
            ncol = max(len(r) for r in grid)
            grid = [r + [""] * (ncol - len(r)) for r in grid]
            table = doc.add_table(rows=len(grid), cols=ncol)
            table.style = "Table Grid"
            for ri, row in enumerate(grid):
                for ci, cell in enumerate(row):
                    par = table.cell(ri, ci).paragraphs[0]
                    par.paragraph_format.space_after = Pt(0)
                    add_runs(par, cell)
                    if ri == 0:
                        for r in par.runs:
                            r.bold = True
            n_tab += 1
            continue

        # ---- headings
        if s.startswith("### "):
            doc.add_heading(s[4:], level=3)
            n_par += 1
        elif s.startswith("## "):
            doc.add_heading(s[3:], level=2)
            n_par += 1
        elif s.startswith("# "):
            doc.add_heading(s[2:], level=1)
            n_par += 1
        elif re.match(r"^[-*] ", s):
            par = doc.add_paragraph(style="List Bullet")
            add_runs(par, s[2:])
            n_par += 1
        elif re.match(r"^\d+\. ", s):
            par = doc.add_paragraph(style="List Number")
            add_runs(par, re.sub(r"^\d+\.\s*", "", s))
            n_par += 1
        else:
            par = doc.add_paragraph(style="Normal")
            par.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            add_runs(par, s)
            n_par += 1
        i += 1

    doc.save(DST)
    print("  source      : %s" % SRC.relative_to(ROOT))
    print("  written     : %s" % DST.relative_to(ROOT))
    print("  paragraphs  : %d" % n_par)
    print("  tables      : %d" % n_tab)
    print("  bytes       : %d" % DST.stat().st_size)


if __name__ == "__main__":
    main()
