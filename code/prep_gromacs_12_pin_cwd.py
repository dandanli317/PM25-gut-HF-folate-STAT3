#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_12_pin_cwd.py -- make every step script write into scripts/

Each step script creates its outputs in the current directory (grompp, mdrun,
acpype all write where they are called).  If a user runs
`bash /path/to/gromacs_50ns/scripts/01_ligand_param.sh` from their home
directory - which is the natural thing to do - the pipeline silently scatters
its results there and the next step cannot find them.

Rather than documenting the requirement, the scripts now cd to their own
directory, so the run directory is always gromacs_50ns/scripts/ no matter where
they are invoked from.  Idempotent: the marker line is only inserted once.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gromacs_50ns" / "scripts"

MARK = 'cd "${here}"                                   # outputs land here'
ANCHOR = 'source "${here}/config.sh"'

changed = 0
for sh in sorted(SCRIPTS.glob("*.sh")):
    if sh.name == "config.sh":
        continue
    txt = sh.read_text(encoding="utf-8")
    if MARK in txt:
        print(f"  already pinned: {sh.name}")
        continue
    if ANCHOR not in txt:
        print(f"  SKIP (no anchor): {sh.name}")
        continue
    txt = txt.replace(ANCHOR, ANCHOR + "\n" + MARK, 1)
    with open(sh, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(txt)
    changed += 1
    print(f"  pinned cwd: {sh.name}")

print(f"\n{changed} script(s) updated")
