#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_19_md_to_docx.py -- convert the manuscript Markdown into a .docx.

Only the subset of Markdown used in manuscript/MANUSCRIPT.md is supported:
  # / ## / ### headings, paragraphs, bullet lists, pipe tables, **bold**,
  *italic*, and --- rules.

The point is to give the authors an editable Word file without hand-copying
numbers from the Markdown, so that the two can never drift apart.

usage
  python -X utf8 audit/scripts/md50_19_md_to_docx.py \
      --md manuscript/MANUSCRIPT.md --out manuscript/MANUSCRIPT.docx
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt, Cm

ROOT = Path(__file__).resolve().parents[2]

ap = argparse.ArgumentParser()
ap.add_argument("--md", default="manuscript/MANUSCRIPT.md")
ap.add_argument("--out", default="manuscript/MANUSCRIPT.docx")
args = ap.parse_args()
src = (ROOT / args.md)
if not src.exists():
    sys.exit(f"FATAL: {src} not found")
dst = ROOT / args.out

INLINE = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)")


def add_runs(par, text: str) -> None:
    """render **bold**, *italic* and `code` inline"""
    for piece in INLINE.split(text):
        if not piece:
            continue
        if piece.startswith("**") and piece.endswith("**"):
            r = par.add_run(piece[2:-2]); r.bold = True
        elif piece.startswith("`") and piece.endswith("`"):
            r = par.add_run(piece[1:-1]); r.font.name = "Consolas"
            r.font.size = Pt(9)
        elif piece.startswith("*") and piece.endswith("*") and len(piece) > 2:
            r = par.add_run(piece[1:-1]); r.italic = True
        else:
            par.add_run(piece)


doc = Document()

# page + base style
sec = doc.sections[0]
sec.left_margin = sec.right_margin = Cm(2.5)
sec.top_margin = sec.bottom_margin = Cm(2.5)
normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(11)
normal.paragraph_format.space_after = Pt(6)
normal.paragraph_format.line_spacing = 1.5

lines = src.read_text(encoding="utf-8").splitlines()
i = 0
n_tab = n_fig = 0
while i < len(lines):
    ln = lines[i]
    s = ln.strip()

    if not s:
        i += 1
        continue

    if s.startswith("---") and set(s) <= {"-"}:
        i += 1
        continue

    # table: a block of lines starting with |
    if s.startswith("|"):
        block = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            block.append(lines[i].strip())
            i += 1
        rows = []
        for r in block:
            if re.fullmatch(r"\|[\s\-:|]+\|", r):
                continue
            cells = [c.strip() for c in r.strip("|").split("|")]
            rows.append(cells)
        if not rows:
            continue
        ncol = max(len(r) for r in rows)
        t = doc.add_table(rows=0, cols=ncol)
        t.style = "Table Grid"
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        for ridx, cells in enumerate(rows):
            cells = cells + [""] * (ncol - len(cells))
            row = t.add_row().cells
            for cidx, cell in enumerate(cells):
                p = row[cidx].paragraphs[0]
                p.paragraph_format.space_after = Pt(2)
                p.paragraph_format.line_spacing = 1.0
                add_runs(p, cell)
                for run in p.runs:
                    run.font.size = Pt(9)
                    if ridx == 0:
                        run.bold = True
        doc.add_paragraph()
        continue

    # headings
    m = re.match(r"^(#{1,4})\s+(.*)$", s)
    if m:
        level = len(m.group(1))
        text = m.group(2)
        h = doc.add_heading("", level=min(level, 4))
        add_runs(h, text)
        for run in h.runs:
            run.font.name = "Times New Roman"
        if level == 1:
            for run in h.runs:
                run.font.size = Pt(15)
            h.alignment = WD_ALIGN_PARAGRAPH.CENTER
        i += 1
        continue

    # bullet list
    if s.startswith(("* ", "- ")):
        while i < len(lines) and lines[i].strip().startswith(("* ", "- ")):
            text = lines[i].strip()[2:]
            p = doc.add_paragraph(style="List Bullet")
            p.paragraph_format.space_after = Pt(2)
            add_runs(p, text)
            i += 1
        continue

    # numbered list
    m = re.match(r"^(\d+)\.\s+(.*)$", s)
    if m:
        p = doc.add_paragraph(style="List Number")
        p.paragraph_format.space_after = Pt(2)
        add_runs(p, m.group(2))
        i += 1
        continue

    # plain paragraph (possibly several source lines)
    para = [s]
    i += 1
    while i < len(lines):
        nxt = lines[i].strip()
        if (not nxt or nxt.startswith(("#", "|", "* ", "- ", "---"))
                or re.match(r"^\d+\.\s", nxt)):
            break
        para.append(nxt)
        i += 1
    text = " ".join(para)
    p = doc.add_paragraph()
    if text.startswith("**Keywords:**"):
        add_runs(p, text)
        for run in p.runs:
            run.font.size = Pt(10)
    else:
        add_runs(p, text)

doc.save(str(dst))
print(f"wrote {dst}  ({dst.stat().st_size:,} B)")
print(f"  {len(doc.paragraphs)} paragraphs, {len(doc.tables)} tables")
