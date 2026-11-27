#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""check_encoding.py — verify the figure script's non-ASCII characters survived.

Writes the result to a file because this console cannot print Å (GBK codepage).
"""
from pathlib import Path

P = Path("audit/scripts/make_figures.py")
OUT = Path("audit/results/encoding_check.txt")
raw = P.read_bytes()

lines = []
lines.append(f"file size: {len(raw):,} B")
lines.append(f"starts with BOM: {raw[:3] == bytes([0xEF, 0xBB, 0xBF])}")

txt = raw.decode("utf-8", errors="replace")
checks = {
    "Angstrom U+00C5": "\u00c5",
    "alpha U+03B1": "\u03b1",
    "greater-equal U+2265": "\u2265",
    "en-dash U+2013": "\u2013",
    "replacement char U+FFFD": "\ufffd",
}
for name, ch in checks.items():
    lines.append(f"  {name:26} count = {txt.count(ch)}")

lines.append("")
lines.append("unit-bearing lines:")
for ln in txt.splitlines():
    s = ln.strip()
    if any(k in s for k in ("RMSD (", "distance (", "3.5 ", "displacement (")):
        lines.append("  " + s[:100])

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"wrote {OUT}")
