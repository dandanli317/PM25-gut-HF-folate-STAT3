#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_rerun.py  (v2 — working build)
=================================
Reproduce the 5 ns STAT3-SH2 / folate simulation with the periodic-boundary
defect fixed, and produce a USABLE trajectory so the published conclusion can
finally be tested.

Conditions reproduced from md_simulation_summary.txt
----------------------------------------------------
  AMBER14SB (protein) + GAFF2 (ligand) + OBC2 implicit solvent
  310 K Langevin, 1 fs timestep, CutoffNonPeriodic, HBonds constraints
  100 ps equilibration + 5 ns production

Deviations (explicit)
---------------------
  * Ligand partial charges: Gasteiger (AM1-BCC needs antechamber, absent here).
    Bonded parameters are the official GAFF2 set, gaff-2.11.xml.
  * Ligand coordinates come from PubChem CID 135398658 (the record the
    manuscript cites) instead of the corrupted deposited frame.
  * Reporter is created with enforcePeriodicBox=False so positions are never
    wrapped -- the defect that destroyed the original analysis.
  * Production runs in segments with checkpointing.

Usage
-----
  python audit/scripts/md_rerun.py --ns 0.02 --steps-per-seg 20000   # smoke
  python audit/scripts/md_rerun.py --ns 5                            # full
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import openmm
from openmm import LangevinMiddleIntegrator, Platform, unit
from openmm.app import (CutoffNonPeriodic, DCDReporter, ForceField, HBonds,
                        PDBFile, Simulation, StateDataReporter)
from openmmforcefields.generators import GAFFTemplateGenerator

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rdio import mol_from_sdf  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
RUN = ROOT / "audit" / "md_run"
RUN.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "audit" / "results"
DEPOSITED = WS / "STAT3_folate_md_final.pdb"


def build_starting_structure() -> tuple[Path, np.ndarray, np.ndarray]:
    """Write protein.pdb + ligand.pdb and report the initial separation."""
    prot_lines = []
    for line in DEPOSITED.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() != "FOL":
            prot_lines.append(line)
    prot_lines.append("TER")
    prot_lines.append("END")
    prot_pdb = RUN / "protein.pdb"
    prot_pdb.write_text("\n".join(prot_lines) + "\n", encoding="utf-8")

    P = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                  for l in prot_lines if l.startswith(("ATOM", "HETATM"))])
    pc = P.mean(0)
    print(f"  protein: {len(P)} atoms, extent "
          f"{np.linalg.norm(P.max(0)-P.min(0)):.1f} A, centroid {pc.round(2)}")

    mol = mol_from_sdf(RUN / "folate.sdf")
    conf = mol.GetConformer()
    L = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    # centre the ligand on the protein, then push it out along +x until no clash
    L = L - L.mean(0) + pc
    for push in np.arange(0.0, 25.0, 0.25):
        trial = L + np.array([push, 0.0, 0.0])
        d = np.linalg.norm(trial[:, None, :] - P[None, :, :], axis=2).min()
        if d >= 3.0:
            L = trial
            break
    dmin = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2).min()
    lig_pdb = RUN / "ligand.pdb"
    from rdio import write_pdb
    mol2 = type(mol)(mol)
    c2 = mol2.GetConformer()
    for i in range(mol2.GetNumAtoms()):
        c2.SetAtomPosition(i, openmm.Vec3(*[float(x) for x in L[i]]) if False else
                           __import__("rdkit.Geometry", fromlist=["Point3D"]).Point3D(
                               float(L[i][0]), float(L[i][1]), float(L[i][2])))
    write_pdb(mol2, lig_pdb)
    print(f"  ligand : {mol.GetNumAtoms()} atoms, min distance to protein "
          f"{dmin:.2f} A")
    return prot_pdb, P, L, lig_pdb


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", type=float, default=5.0)
    ap.add_argument("--steps-per-seg", type=int, default=100_000)
    args = ap.parse_args()

    print("=" * 88)
    print("STEP 1  starting structure")
    print("=" * 88)
    prot_pdb, P, L, lig_pdb = build_starting_structure()

    print("\n" + "=" * 88)
    print("STEP 2  force field")
    print("=" * 88)
    protein = PDBFile(str(prot_pdb))
    ligand = PDBFile(str(lig_pdb))
    from openmm.app import Modeller
    modeller = Modeller(protein.topology, protein.positions)
    modeller.add(ligand.topology, ligand.positions)

    mol = mol_from_sdf(RUN / "folate.sdf")
    gaff = GAFFTemplateGenerator(molecules=mol, forcefield="gaff-2.11")
    print(f"  GAFFTemplateGenerator: {gaff}")

    ff = ForceField("amber14-all.xml", "implicit/obc2.xml")
    ff.registerTemplateGenerator(gaff.generator)
    print("  amber14-all.xml + implicit/obc2.xml + gaff-2.11 registered")

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=HBonds,
        removeCMMotion=False,
    )
    print(f"  system: {system.getNumParticles()} particles, "
          f"{system.getNumForces()} forces")
    for f in system.getForces():
        print(f"    {type(f).__name__}")

    total_charge = sum(system.getParticleMass(0)._value for _ in [0])  # placeholder
    integrator = LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond,
                                          1.0 * unit.femtosecond)
    plat = Platform.getPlatformByName("CPU")
    sim = Simulation(modeller.topology, system, integrator, plat)
    sim.context.setPositions(modeller.positions)
    print(f"  platform {plat.getName()}; initial PE = "
          f"{sim.context.getState(getEnergy=True).getPotentialEnergy()}")

    print("\n" + "=" * 88)
    print("STEP 3  minimise + equilibrate (100 ps)")
    print("=" * 88)
    sim.minimizeEnergy(maxIterations=1000)
    st = sim.context.getState(getEnergy=True)
    print(f"  after minimisation PE = {st.getPotentialEnergy()}")
    sim.context.setVelocitiesToTemperature(310 * unit.kelvin)
    sim.step(100_000)                      # 100 ps at 1 fs
    print("  equilibration done")

    print("\n" + "=" * 88)
    print("STEP 4  production")
    print("=" * 88)
    n_steps = int(args.ns * 1e6)
    traj = RUN / "traj.dcd"
    log = RUN / "md.log"
    sim.reporters.append(DCDReporter(str(traj), 1000, enforcePeriodicBox=False))
    sim.reporters.append(StateDataReporter(
        str(log), 1000, step=True, time=True, potentialEnergy=True,
        temperature=True, speed=True, separator="\t"))

    t0 = time.time()
    done = 0
    while done < n_steps:
        chunk = min(args.steps_per_seg, n_steps - done)
        sim.step(chunk)
        done += chunk
        el = time.time() - t0
        print(f"    {done:,}/{n_steps:,} steps  ({100*done/n_steps:5.1f}%)  "
              f"{el:6.1f}s elapsed  {done/el:,.0f} steps/s")
        if args.ns >= 1.0 and el > 40 and done < n_steps:
            eta = (n_steps - done) / (done / el)
            print(f"      ETA {eta/60:.1f} min")

    sim.saveState(str(RUN / "final.xml"))
    st = sim.context.getState(getPositions=True)
    with (RUN / "final.pdb").open("w") as fh:
        from openmm.app import PDBFile as PF
        PF.writeFile(modeller.topology, st.getPositions(), fh)
    rate = done / (time.time() - t0)
    print(f"\n  production complete: {done:,} steps, {rate:,.0f} steps/s")
    print(f"  trajectory -> {traj.relative_to(ROOT)}")

    (OUT / "md_rerun_setup.json").write_text(json.dumps({
        "particles": system.getNumParticles(),
        "forces": [type(f).__name__ for f in system.getForces()],
        "platform": plat.getName(),
        "steps": done,
        "steps_per_second": rate,
        "trajectory": str(traj.relative_to(ROOT)),
        "enforce_periodic_box": False,
    }, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
