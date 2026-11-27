#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""probe_platforms.py — can OpenCL actually run, and is it faster than CPU?"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import LangevinMiddleIntegrator, Platform, Vec3, unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile, Simulation

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
FOLATE = ROOT / "audit" / "md_run_fixed" / "folate_gaff2_corrected.xml"
PROT = ORIG / "md_results" / "STAT3_folate_md_final.pdb"

prot = PDBFile(str(PROT))
ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML), str(FOLATE))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)

prop = {}
for name in ("Reference", "CPU", "OpenCL"):
    try:
        plat = Platform.getPlatformByName(name)
    except Exception as e:
        print(f"  {name:10} platform unavailable: {e}")
        continue
    try:
        t0 = time.time()
        sim = Simulation(prot.topology, system,
                         LangevinMiddleIntegrator(310 * unit.kelvin,
                                                  1 / unit.picosecond,
                                                  1 * unit.femtosecond),
                         plat, prop)
        sim.context.setPositions(prot.positions)
        sim.minimizeEnergy(maxIterations=50)
        t_build = time.time() - t0
        # timed run
        sim.step(50)
        t0 = time.time()
        sim.step(500)
        dt = time.time() - t0
        rate = 500 / dt
        print(f"  {name:10} OK   build {t_build:6.1f}s   "
              f"{rate:9,.0f} steps/s   -> full 5 ns = {5_000_000/rate/3600:7.1f} h")
    except Exception as e:
        print(f"  {name:10} FAILED: {type(e).__name__}: {str(e)[:110]}")

print("""
  5 ns = 5,000,000 steps at 1 fs.  The original run's own log recorded
  1.6 ns/day, i.e. ~5,000,000/1.6/86400*... -> about 3 days on this CPU.
  If OpenCL is genuinely usable here it would cut that substantially.""")
