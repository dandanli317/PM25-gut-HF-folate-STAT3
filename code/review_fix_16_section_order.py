#!/usr/bin/env python -X utf8
"""review_fix_16_section_order.py -- recast the manuscript into journal order.

The draft carries a working-document layout: the declarations are buried inside
"## 6. Data and code availability", and then Tables, Figure legends and
References are numbered 7-9, so tables and legends sit *after* the reference
list has already been announced as section 9. A copy editor will ask for the
order journals actually use:

    1 Introduction
    2 Materials and methods
    3 Results
    4 Discussion
    5 Conclusion
    6 Declarations            (funding ... acknowledgements, incl. data availability)
    7 References
    8 Tables
    9 Figure legends

This script moves the References block ahead of Tables and Figure legends, gives
the declarations their own numbered section, and renumbers accordingly. Content
is not otherwise touched.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"

# heading prefix -> new heading
RELETTER = {
    "## 6. Data and code availability": "## 6. Declarations",
    "## 7. Tables": "## 8. Tables",
    "## 8. Figure legends": "## 9. Figure legends",
    "## 9. References": "## 7. References",
}


def split_sections(text: str) -> tuple[str, list[tuple[str, str]]]:
    """Return (preamble, [(heading, body), ...]) for every '## ' section."""
    parts = re.split(r"^(## .*)$", text, flags=re.M)
    preamble = parts[0]
    sections = []
    for i in range(1, len(parts), 2):
        sections.append((parts[i].strip(), parts[i + 1]))
    return preamble, sections


def main() -> None:
    text = MS.read_text(encoding="utf-8")
    preamble, sections = split_sections(text)
    names = [h for h, _ in sections]
    print("current order:")
    for h in names:
        print("   ", h)

    body = {h: b for h, b in sections}
    for old in RELETTER:
        if old not in body:
            raise SystemExit(f"missing heading: {old}")

    order = []
    for h, b in sections:
        if h in RELETTER:
            continue
        order.append((h, b))
    # declarations stay where section 6 was; references move before tables
    decl = body["## 6. Data and code availability"]
    # the heading now says "Declarations", so the bold lead-in is redundant
    decl = re.sub(r"^\s*\*\*Declarations\.\*\*\s*\n", "", decl)
    order.append(("## 6. Declarations", decl))
    order.append(("## 7. References", body["## 9. References"]))
    order.append(("## 8. Tables", body["## 7. Tables"]))
    order.append(("## 9. Figure legends", body["## 8. Figure legends"]))

    out = [preamble.rstrip("\n")]
    for h, b in order:
        out.append(h)
        out.append(b.strip("\n"))
    MS.write_text("\n\n".join(out) + "\n", encoding="utf-8")

    print("\nnew order:")
    for h, _ in order:
        print("   ", h)


if __name__ == "__main__":
    main()
