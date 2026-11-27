#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_reporter_append.py — two resume defects.

DEFECT A: the trajectory is overwritten on resume
    DCDReporter defaults to append=False, so resuming TRUNCATES production.dcd
    and only the new frames survive.  All earlier production was lost.
    -> pass append=resumed (and the same for StateDataReporter, whose CSV header
       would otherwise be rewritten).

DEFECT B: the step counter includes the equilibration
    `sim.context.getStepCount()` counts the 100,000 equilibration steps as well,
    so a checkpoint written after 350,000 production steps reports 450,000.
    Using it directly would end production 100,000 steps early (4.55 ns instead
    of 5 ns).
    -> subtract the equilibration steps to obtain the true production count.
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

# ---- A: append instead of overwrite --------------------------------------
old_rep = """    sim.reporters.append(DCDReporter(str(traj), 1000, enforcePeriodicBox=False))
    sim.reporters.append(StateDataReporter(
        str(log), 1000, step=True, time=True, potentialEnergy=True,
        temperature=True, speed=True, separator=","))"""
new_rep = """    # DEFECT A fix: append=resumed.  DCDReporter defaults to append=False, so a
    # resumed run used to TRUNCATE the existing trajectory and keep only the new
    # frames.  StateDataReporter would likewise rewrite the CSV header.
    sim.reporters.append(DCDReporter(str(traj), 1000, append=resumed,
                                     enforcePeriodicBox=False))
    sim.reporters.append(StateDataReporter(
        str(log), 1000, append=resumed, step=True, time=True,
        potentialEnergy=True, temperature=True, speed=True, separator=","))"""
assert old_rep in t, "reporter block not found"
t = t.replace(old_rep, new_rep)

# ---- B: subtract the equilibration from the step counter -----------------
old_done = """    t0 = time.time()
    done = int(sim.context.getStepCount()) if resumed else 0"""
new_done = """    t0 = time.time()
    # DEFECT B fix: the context step counter also counts the equilibration
    # (EQUIL_PS * 1000 / TIMESTEP_FS steps).  Subtract it so `done` is the number
    # of PRODUCTION steps actually completed.
    EQUIL_STEPS = int(EQUIL_PS * 1000 / TIMESTEP_FS)
    raw_steps = int(sim.context.getStepCount()) if resumed else 0
    done = max(0, raw_steps - EQUIL_STEPS) if resumed else 0
    if resumed:
        _log(f"  context step counter {raw_steps:,} - equilibration "
             f"{EQUIL_STEPS:,} = {done:,} production steps completed")"""
assert old_done in t, "step counter block not found"
t = t.replace(old_done, new_done)

p.write_text(t, encoding="utf-8")
print("fixed DEFECT A (append on resume) and DEFECT B (equilibration offset)")
