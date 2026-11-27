#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
truncate_to_checkpoint.py — align the trajectory with the checkpoint before resuming.

Why this is needed
------------------
The reporter appends to production.dcd.  The checkpoint was written at step
350,000 but the process kept running to 373,000 before being killed, so the DCD
contains 374 frames while the checkpoint only covers 350.  Resuming naively would
append frames 351.. onward to the end of a file that already contains them,
producing duplicated, out-of-order time points.

This keeps only the frames the checkpoint covers, after backing up the original.
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

import mdtraj as md

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_docked"
DCD = RUN / "production.dcd"
CSV = RUN / "production.csv"
STAGE = Path(tempfile.gettempdir()) / "trunc"
STAGE.mkdir(parents=True, exist_ok=True)

# the checkpoint was written at 350,000 steps; reporters write every 1,000 steps,
# so frame k corresponds to step (k+1)*1000 and the checkpoint covers frames 0..350
CHECKPOINT_STEP = 350_000
KEEP_FRAMES = CHECKPOINT_STEP // 1000 + 1          # 351 frames: t = 0 .. 350 ps

shutil.copy2(DCD, STAGE / "t.dcd")
shutil.copy2(RUN / "start.pdb", STAGE / "t.pdb")
traj = md.load_dcd(str(STAGE / "t.dcd"), top=str(STAGE / "t.pdb"))
print(f"current trajectory : {traj.n_frames} frames, "
      f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps")
print(f"checkpoint covers  : up to step {CHECKPOINT_STEP:,} "
      f"({CHECKPOINT_STEP/1000:.0f} ps) -> keep {KEEP_FRAMES} frames")

if traj.n_frames <= KEEP_FRAMES:
    print("nothing to truncate")
    sys.exit(0)

# back up both files before touching them
backup_dir = RUN / "backup_before_resume"
backup_dir.mkdir(exist_ok=True)
shutil.copy2(DCD, backup_dir / "production.dcd.bak")
if CSV.exists():
    shutil.copy2(CSV, backup_dir / "production.csv.bak")
print(f"backed up to {backup_dir.relative_to(ROOT)}")

kept = traj.slice(range(KEEP_FRAMES))
# MDTraj cannot write to a non-ASCII path, so save to the staging dir and copy
tmp_out = STAGE / "kept.dcd"
kept.save_dcd(str(tmp_out))
shutil.copy2(tmp_out, DCD)
print(f"truncated trajectory: {kept.n_frames} frames, "
      f"{kept.time[0]:.0f}-{kept.time[-1]:.0f} ps")

# truncate the CSV log to the same step
if CSV.exists():
    lines = CSV.read_text(encoding="utf-8", errors="replace").splitlines()
    out = []
    for ln in lines:
        if ln.startswith("#"):
            out.append(ln)
            continue
        try:
            step = int(ln.split(",")[0])
        except (ValueError, IndexError):
            continue
        if step <= CHECKPOINT_STEP:
            out.append(ln)
    CSV.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"truncated CSV log to {len(out)-1} rows (step <= {CHECKPOINT_STEP:,})")

print("\nready to resume from step", f"{CHECKPOINT_STEP:,}")
