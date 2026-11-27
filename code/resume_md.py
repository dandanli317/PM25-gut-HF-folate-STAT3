#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
resume_md.py — one command to align the trajectory and resume the MD run.

Automates what had to be done by hand each time the session killed the job:
  1. read the last completed step from md_progress.log (the checkpoint cadence);
  2. truncate production.dcd / production.csv to that step so the appended
     frames follow on without duplication;
  3. back up the pre-truncation files;
  4. report the remaining work.

Run it, then start the simulation with --resume (or pass --launch to do both).
"""
from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import mdtraj as md

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_docked"
LOG = RUN / "md_progress.log"
DCD = RUN / "production.dcd"
CSV = RUN / "production.csv"
BACKUP = RUN / "backup_before_resume"
STAGE = Path(tempfile.gettempdir()) / "resume_md"
STAGE.mkdir(parents=True, exist_ok=True)

TOTAL = 5_000_000
STEP_PER_FRAME = 1000          # reporters write every 1,000 steps


def last_checkpoint_step() -> int | None:
    """Highest completed step recorded in the progress log."""
    if not LOG.exists():
        return None
    steps = []
    for ln in LOG.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.search(r"([\d,]+)\s*/\s*([\d,]+)\s+steps", ln)
        if m:
            steps.append(int(m.group(1).replace(",", "")))
    return max(steps) if steps else None


def main() -> int:
    ckpt_step = last_checkpoint_step()
    if ckpt_step is None:
        print("no completed-step record found in md_progress.log")
        ckpt_step = 0
    print(f"last checkpointed step : {ckpt_step:,} "
          f"({100*ckpt_step/TOTAL:.1f}% of {TOTAL:,})")

    # frames the checkpoint covers (frame k is step (k+1)*1000)
    keep = ckpt_step // STEP_PER_FRAME + 1

    if DCD.exists():
        shutil.copy2(DCD, STAGE / "t.dcd")
        shutil.copy2(RUN / "start.pdb", STAGE / "t.pdb")
        traj = md.load_dcd(str(STAGE / "t.dcd"), top=str(STAGE / "t.pdb"))
        print(f"trajectory on disk     : {traj.n_frames} frames, "
              f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps")
        if traj.n_frames > keep:
            BACKUP.mkdir(exist_ok=True)
            shutil.copy2(DCD, BACKUP / "production.dcd.bak")
            if CSV.exists():
                shutil.copy2(CSV, BACKUP / "production.csv.bak")
            kept = traj.slice(range(keep))
            out = STAGE / "kept.dcd"
            kept.save_dcd(str(out))          # MDTraj needs an ASCII path
            shutil.copy2(out, DCD)
            print(f"truncated              : {kept.n_frames} frames "
                  f"(0-{kept.time[-1]:.0f} ps), backup in "
                  f"{BACKUP.name}/")
        else:
            print("no truncation needed")

    if CSV.exists():
        lines = CSV.read_text(encoding="utf-8", errors="replace").splitlines()
        kept_rows = [ln for ln in lines if ln.startswith("#")]
        for ln in lines:
            if ln.startswith("#"):
                continue
            try:
                step = int(ln.split(",")[0])
            except (ValueError, IndexError):
                continue
            if step <= ckpt_step:
                kept_rows.append(ln)
        CSV.write_text("\n".join(kept_rows) + "\n", encoding="utf-8")
        print(f"csv log truncated      : {len(kept_rows)-1} rows")

    remaining = TOTAL - ckpt_step
    print(f"\nremaining              : {remaining:,} steps "
          f"({remaining/1e6:.2f} ns)")
    print(f"at 33 steps/s          : {remaining/33/3600:.1f} h")
    print(f"\nresume with:\n"
          f'  python audit/scripts/md_rerun_docked.py --resume')

    if "--launch" in sys.argv:
        print("\nlaunching ...")
        subprocess.Popen(
            [sys.executable, str(ROOT / "audit" / "scripts" / "md_rerun_docked.py"),
             "--resume"],
            cwd=str(ROOT),
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
