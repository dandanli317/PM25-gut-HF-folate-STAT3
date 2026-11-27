#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_resume_steps.py — resuming must continue from the checkpoint's step count.

Bug
---
`done` was initialised to 0 on every start.  After loadCheckpoint() the context
is already at step N, but the loop still aimed to add a further `total` steps, so
resuming from step 350,000 of a 5 ns run would execute 5,350,000 steps -- 5.35 ns
instead of 5 ns -- and the progress percentages would be wrong.

Fix
---
Seed `done` from the context's step counter when a checkpoint was loaded, so
`total` remains an absolute target and the progress reporting is correct.
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

old = """    t0, done = time.time(), 0
    try:
        while done < total:"""

new = """    # Seed the step counter from the context so that resuming continues from the
    # checkpoint instead of adding a further `total` steps on top of it.
    t0 = time.time()
    done = int(sim.context.getStepCount()) if resumed else 0
    if resumed:
        _log(f"  resuming at step {done:,} of {total:,} "
             f"({100*done/total:.1f}%); {total-done:,} steps remaining")
        if done >= total:
            _log("  checkpoint already at or beyond the target; nothing to do")
            return 0
    try:
        while done < total:"""

assert old in t, "step-counter block not found"
t = t.replace(old, new)

p.write_text(t, encoding="utf-8")
print("fixed: resumed runs now continue from the checkpoint step count")
