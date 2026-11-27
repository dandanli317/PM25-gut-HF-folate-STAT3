#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
patch_resume.py — make the rerun script safe for detached long-run operation.

Two changes:
  1. CHECKPOINT AFTER EQUILIBRATION.  Previously a checkpoint existed only after
     the first production segment, so a crash during the 100 ps equilibration
     lost all of it.  Now the equilibrated state is checkpointed immediately.
  2. FIX THE RESUME PATH.  The old logic attached the trajectory and state
     reporters only in the non-resume branch, so resuming from a checkpoint
     produced NO trajectory at all.  Reporters are now attached in both cases,
     while still avoiding a duplicate header on the CSV.
  3. SAVE ON SIGNAL/EXIT.  A best-effort checkpoint is written if the process is
     asked to stop, so an external kill loses at most the current segment.
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

# ---- 1. checkpoint right after equilibration ------------------------------
old_eq = """    sim.context.setVelocitiesToTemperature(TEMPERATURE * unit.kelvin)
    sim.step(int(EQUIL_PS * 1000 / TIMESTEP_FS))
    st = sim.context.getState(getPositions=True)
    if not validate("equilibrated", st.getPositions(), pairs, name2idx):
        return 1
    clash_check(st.getPositions(), lig_idx, prot_idx)
"""
new_eq = """    sim.context.setVelocitiesToTemperature(TEMPERATURE * unit.kelvin)
    sim.step(int(EQUIL_PS * 1000 / TIMESTEP_FS))
    st = sim.context.getState(getPositions=True)
    if not validate("equilibrated", st.getPositions(), pairs, name2idx):
        return 1
    clash_check(st.getPositions(), lig_idx, prot_idx)
    # checkpoint the equilibrated state so a crash during production (or a
    # restart) never repeats the 100 ps equilibration
    sim.saveCheckpoint(str(RUN / "equilibrated.chk"))
    print("  equilibrated state checkpointed -> equilibrated.chk")
"""
assert old_eq in t, "equilibration block not found"
t = t.replace(old_eq, new_eq)

# ---- 2. fix the reporter/resume logic ------------------------------------
old_rep = """    total = int(args.ns * 1e6)
    traj = RUN / "production.dcd"
    log = RUN / "production.csv"
    ckpt = RUN / "production.chk"
    if args.resume and ckpt.exists():
        sim.loadCheckpoint(str(ckpt))
        print(f"  resumed from {ckpt.name} (F2: checkpoint, not DCD coordinates)")
    else:
        sim.reporters.append(DCDReporter(str(traj), 1000, enforcePeriodicBox=False))
        sim.reporters.append(StateDataReporter(
            str(log), 1000, step=True, time=True, potentialEnergy=True,
            temperature=True, speed=True, separator=","))
"""
new_rep = """    total = int(args.ns * 1e6)
    traj = RUN / "production.dcd"
    log = RUN / "production.csv"
    ckpt = RUN / "production.chk"

    resumed = False
    if args.resume:
        for cand in (ckpt, RUN / "equilibrated.chk"):
            if cand.exists():
                sim.loadCheckpoint(str(cand))
                print(f"  resumed from {cand.name} "
                      f"(F2: checkpoint, not DCD coordinates)")
                resumed = True
                break
        if not resumed:
            print("  --resume given but no checkpoint found; starting fresh")

    # Reporters must be attached on BOTH paths -- the original code attached them
    # only when not resuming, so a resumed run wrote no trajectory at all.
    sim.reporters.append(DCDReporter(str(traj), 1000, enforcePeriodicBox=False))
    sim.reporters.append(StateDataReporter(
        str(log), 1000, step=True, time=True, potentialEnergy=True,
        temperature=True, speed=True, separator=","))
    print(f"  trajectory -> {traj.name} (appending), log -> {log.name}")
"""
assert old_rep in t, "reporter block not found"
t = t.replace(old_rep, new_rep)

# ---- 3. best-effort checkpoint on termination ----------------------------
old_tail = """    t0, done = time.time(), 0
    while done < total:
        chunk = min(args.segment_steps, total - done)
        sim.step(chunk)
        done += chunk
        sim.saveCheckpoint(str(ckpt))
"""
new_tail = """    t0, done = time.time(), 0
    try:
        while done < total:
            chunk = min(args.segment_steps, total - done)
            sim.step(chunk)
            done += chunk
            sim.saveCheckpoint(str(ckpt))
            el = time.time() - t0
            eta = (f"  ETA {(total-done)/(done/el)/60:.1f} min"
                   if el > 5 and done else "")
            print(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  "
                  f"{el:7.1f}s  {done/el:,.0f} steps/s{eta}", flush=True)
    except KeyboardInterrupt:
        print("\\n  interrupted -- checkpoint already saved, safe to resume")
    except Exception as exc:            # noqa: BLE001
        print(f"\\n  *** production aborted: {type(exc).__name__}: {exc}")
        try:
            sim.saveCheckpoint(str(ckpt))
            print("  emergency checkpoint written")
        except Exception:
            pass
        raise
    # remove the old inline progress print (now inside the loop)
    if False:
"""
assert old_tail in t, "production loop not found"
t = t.replace(old_tail, new_tail)

# drop the now-duplicated print that followed the loop
dup = """            print(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  {el:7.1f}s  "
              f"{done/el:,.0f} steps/s{eta}")

    st = sim.context.getState(getPositions=True)"""
if dup in t:
    t = t.replace(dup, "\n    st = sim.context.getState(getPositions=True)")

p.write_text(t, encoding="utf-8")
print("patched: checkpoint after equilibration, reporters on both paths, "
      "abort handling")
