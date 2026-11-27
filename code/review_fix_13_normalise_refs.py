#!/usr/bin/env python -X utf8
"""review_fix_13_normalise_refs.py -- make the reference list typographically uniform.

The list was assembled from two sources: the inherited 1-39 came in as plain text
with the journal in roman type ("N Engl J Med. 2021;385:..."), while the MD
references added later used markdown italics ("*J Comput Chem* 2010;...").  The
result is a list where 15 entries italicise the journal and 37 do not, which any
copy editor will flag.

This script rewrites every entry to one form:

    Authors. Title. *Journal Abbrev* Year;Volume:Pages.

Run with --dry-run to see all 52 rebuilt lines before anything is written.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"
MARK = "## 9. References"


def rebuild(entry: str) -> str:
    body = entry.rstrip()
    if not body.endswith("."):
        return body
    body = body[:-1]                       # drop the terminal full stop
    m = re.search(r"(?P<year>(?:19|20)\d{2});(?P<rest>[0-9A-Za-z\u2013\-]+"
                  r"(?:\([^)]*\))?:[0-9A-Za-z\u2013\-]+)$", body)
    if not m:
        return entry                       # no standard tail (e.g. the HEI report)
    head = body[: m.start()].rstrip().rstrip(".")
    chunks = [c.strip() for c in re.split(r"\.\s+", head) if c.strip()]
    if len(chunks) < 2:
        return entry
    journal = chunks[-1].strip("*").strip().rstrip(".")
    authors_title = ". ".join(chunks[:-1])
    return f"{authors_title}. *{journal}* {m.group('year')};{m.group('rest')}."


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    text = MS.read_text(encoding="utf-8")
    body, refs = text.split(MARK, 1)
    lines = refs.split("\n")
    out, changed = [], 0
    for ln in lines:
        m = re.match(r"^(\d+)\.\s+(.*)$", ln)
        if not m:
            out.append(ln)
            continue
        new = f"{m.group(1)}. {rebuild(m.group(2))}"
        if new != ln:
            changed += 1
            if args.dry_run:
                print(f"[{m.group(1)}] OLD {ln[:118]}")
                print(f"     NEW {new[:118]}")
        out.append(new)

    print(f"\nentries rewritten: {changed}")
    if args.dry_run:
        return
    MS.write_text(body + MARK + "\n".join(out), encoding="utf-8")
    print("manuscript updated")


if __name__ == "__main__":
    main()
