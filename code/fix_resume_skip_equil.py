#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_resume_skip_equil.py — do not redo minimisation/equilibration on resume.

Problem
-------
`main()` always ran STEP 3 (staged minimisation + 100 ps equilibration) before
looking for a checkpoint.  On this CPU that is ~2.5 h of pure waste on every
resume, and a checkpoint already encodes exactly that state.

Change
------
* the Simulation is created once, before STEP 3;
* the checkpoint is probed first -- if found it is loaded and STEP 3 is skipped;
* STEP 4 no longer loads the checkpoint itself (it is already loaded).
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

start_marker = ('    print("\\n" + "=" * 94)\n'
                '    print("STEP 3  minimise and equilibrate (100 ps)")')
end_marker = '    print("  equilibrated state checkpointed -> equilibrated.chk")\n'

i = t.index(start_marker)
j = t.index(end_marker) + len(end_marker)
step3 = t[i:j]

# re-indent STEP 3 by four spaces and guard it
indented = "\n".join(("    " + ln) if ln.strip() else ln
                     for ln in step3.splitlines()) + "\n"

prelude = '''    # ---- create the Simulation once (both paths need it) -----------------
    sim = Simulation(prot.topology, system,
                     LangevinMiddleIntegrator(TEMPERATURE * unit.kelvin,
                                              1.0 / unit.picosecond,
                                              TIMESTEP_FS * unit.femtoseconds),
                     Platform.getPlatformByName("CPU"))

    # ---- resume shortcut -------------------------------------------------
    # A checkpoint restores the complete state (positions, velocities and the
    # step counter), so rebuilding it by re-running the staged minimisation and
    # the 100 ps equilibration is pure waste -- roughly 2.5 h on this CPU.  The
    # checkpoint is therefore probed first and STEP 3 is skipped when resuming.
    resumed = False
    if args.resume:
        for cand in (RUN / "production.chk", RUN / "equilibrated.chk"):
            if cand.exists():
                sim.loadCheckpoint(str(cand))
                resumed = True
                _log(f"  RESUME: loaded {cand.name}; skipping minimisation and "
                     f"equilibration")
                _log(f"  checkpoint step count = "
                     f"{int(sim.context.getStepCount()):,}")
                break
        if not resumed:
            _log("  --resume given but no checkpoint found; running from scratch")

    if not resumed:
'''

t = t[:i] + prelude + indented + t[j:]

# STEP 4: drop the now-redundant checkpoint load
old4 = """    resumed = False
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

"""
assert old4 in t, "STEP 4 resume block not found"
t = t.replace(old4, "    # (checkpoint already loaded above, before STEP 3)\n")

p.write_text(t, encoding="utf-8")
print("restructured: resume now skips minimisation and equilibration")
