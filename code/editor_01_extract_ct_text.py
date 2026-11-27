#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_01_extract_ct_text.py -- flatten the corrected CT manuscript build script.

The CT manuscript exists only as a docx-generating JavaScript file
(audit/corrected/build_ct_manuscript.corrected.js).  Its body is a sequence of
    children.push(headingN("..."))
    children.push(p("..."))
    children.push(p([ "text", supRef(12), "text", ... ]))
calls.  This walks those calls in file order, concatenating the string literals
and turning supRef(N) into [N], and writes
audit/reports/_ct_manuscript_text.txt as "<LEVEL>\t<text>" lines.  That file is
the ground truth for what the CT manuscript actually says, which the merged
manuscript must not contradict.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "audit" / "corrected" / "build_ct_manuscript.corrected.js"
OUT = ROOT / "audit" / "reports" / "_ct_manuscript_text.txt"

src = SRC.read_text(encoding="utf-8", errors="replace")

HEAD = re.compile(r"children\.push\(\s*(heading[123]|p)\s*\(\s*")
LEVEL = {"heading1": "H1", "heading2": "H2", "heading3": "H3", "p": "P"}


def unescape(s: str) -> str:
    r = s.replace('\\"', '"').replace("\\'", "'")
    r = re.sub(r"\\u([0-9a-fA-F]{4})", lambda m: chr(int(m.group(1), 16)), r)
    return r.replace("\\n", " ").replace("\\\\", "\\")


def scan_call(i: int) -> tuple[int, list[tuple[str, str]]]:
    """from just after 'p(' , return (end_index, [(kind, payload), ...])"""
    depth = 1
    items: list[tuple[str, str]] = []
    buf: list[str] = []
    while i < len(src):
        c = src[i]
        if c == '"':
            j = i + 1
            chunk = []
            while j < len(src):
                if src[j] == "\\":
                    chunk.append(src[j:j + 2]); j += 2; continue
                if src[j] == '"':
                    break
                chunk.append(src[j]); j += 1
            buf.append(unescape("".join(chunk)))
            i = j + 1
            continue
        if src.startswith("supRef", i):
            m = re.match(r"supRef\(\s*(\d+)\s*\)", src[i:])
            if m:
                if buf:
                    items.append(("text", "".join(buf))); buf = []
                items.append(("ref", m.group(1)))
                i += m.end()
                continue
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
            if depth == 0:
                if buf:
                    items.append(("text", "".join(buf)))
                return i + 1, items
        elif c == "," and depth == 1 and buf:
            items.append(("text", "".join(buf))); buf = []
        i += 1
    if buf:
        items.append(("text", "".join(buf)))
    return i, items


lines: list[str] = []
pos = 0
while True:
    m = HEAD.search(src, pos)
    if not m:
        break
    kind = m.group(1)
    end, items = scan_call(m.end())
    parts = []
    for k, v in items:
        parts.append(f"[{v}]" if k == "ref" else v)
    text = re.sub(r"\s+", " ", "".join(parts)).strip()
    if text:
        lines.append(f"{LEVEL[kind]}\t{text}")
    pos = end

OUT.write_text("\n".join(lines), encoding="utf-8")
kinds: dict[str, int] = {}
for ln in lines:
    k = ln.split("\t")[0]
    kinds[k] = kinds.get(k, 0) + 1
print(f"  wrote {OUT} ({len(lines)} blocks, {OUT.stat().st_size} bytes)  {kinds}")
for ln in lines[:6]:
    print("   ", ln[:120])
