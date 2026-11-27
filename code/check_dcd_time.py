#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
check_dcd_time.py — resolve the time-axis discrepancy.

The log runs to 5,200 ps, but MDTraj reports 500 frames spanning 0-499 ps with a
1 ps spacing.  A CHARMM DCD stores the saved-frame interval in its header; if
that field is absent or zero, MDTraj falls back to 1 ps per frame, which would
badly understate the real span.

This reads the raw DCD header and cross-checks against the log.
"""
from __future__ import annotations

import re
import shutil
import struct
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
STAGE = Path(tempfile.gettempdir()) / "dcd_hdr"
STAGE.mkdir(parents=True, exist_ok=True)
shutil.copy2(SRC / "trajectory.dcd", STAGE / "t.dcd")

raw = (STAGE / "t.dcd").read_bytes()
print(f"file size: {len(raw):,} B")

# ---- parse the CHARMM DCD header ----------------------------------------
pos = 0


def read_int():
    global pos
    n = struct.unpack(">i", raw[pos:pos + 4])[0]     # Fortran record length
    pos += 4
    return n


try:
    hdr_size = read_int()
    if raw[pos:pos + 4] == b"CORD":
        print(f"  magic: CORD (Fortran-recorded DCD)")
    else:
        print(f"  magic bytes: {raw[pos:pos+4]}")

    # standard layout (after the "CORD" magic)
    p = pos + 4
    icntrl = struct.unpack(">20i", raw[p:p + 80])
    p += 80
    p += 4                      # record marker
    namnt = struct.unpack(">i", raw[p:p + 4])[0]
    p += 4
    p += 4 * (namnt + 1)        # title
    p += 4                      # record marker
    p += 4                      # NATOM record marker
    natom = struct.unpack(">i", raw[p:p + 4])[0]
    p += 4
    p += 4                      # record marker

    print(f"\n  NATOM (from header) : {natom:,}")
    print(f"  NSET  (frames)      : {icntrl[0]}")
    print(f"  ISTART              : {icntrl[1]}")
    print(f"  NSAVC (save every N steps): {icntrl[2]}")
    print(f"  DELTA (integration timestep, AKMA units): {icntrl[9]}")
except Exception as e:
    print(f"  header parse failed: {type(e).__name__}: {e}")
    icntrl = None

# ---- cross-check against the log ----------------------------------------
print("\n" + "=" * 84)
print("cross-check with log.txt")
print("=" * 84)
txt = (SRC / "log.txt").read_text(encoding="utf-8", errors="replace").splitlines()
rows = []
for ln in txt:
    if ln.startswith("#"):
        continue
    f = ln.split("\t")
    if len(f) >= 2:
        try:
            rows.append((int(f[0]), float(f[1])))
        except ValueError:
            pass
rows = [r for r in rows if r[0] > 0]
if rows:
    print(f"  log steps : {rows[0][0]:,} -> {rows[-1][0]:,}")
    print(f"  log time  : {rows[0][1]:,.0f} -> {rows[-1][1]:,.0f} ps")
    span_ps = rows[-1][1] - rows[0][1]
    print(f"  log span  : {span_ps:,.0f} ps")
    n_frames = 500
    print(f"  frames    : {n_frames}")
    print(f"  implied frame spacing from the log: {span_ps/n_frames:.2f} ps")

print("""
  If the DCD header's NSAVC > 1, the frames are NOT 1 ps apart and MDTraj's
  default 1 ps spacing understates the real span.  The figures should use the
  spacing implied by the log rather than the MDTraj default.""")
