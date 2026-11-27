#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_staged.py — identify the stretching bonds and test a staged minimisation.

Staged protocol:
  stage 1  heavy atoms of the ligand restrained; relax the protein + hydrogens
  stage 2  all restraints released; full minimisation
This is the standard way to seat a ligand without letting an initial clash tear
either molecule apart.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import CustomExternalForce, LangevinMiddleIntegrator, Platform, Vec3, unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile, Simulation

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
FOLATE_XML = ORIG / "md_simulation" / "folate_gaff2.xml"
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"
CSV_POSE = ROOT / "workspace_split" / "md_5ns_results" / "ligand_displacement.csv"

prot = PDBFile(str(PROT_PDB))
atoms = list(prot.topology.atoms())
lig_idx = [a.index for a in atoms if a.residue.name == "FOL"]
prot_idx = [a.index for a in atoms if a.residue.name != "FOL"]
element = {a.name: a.element.symbol for a in atoms if a.index in set(lig_idx)}
name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}

xml = FOLATE_XML.read_text(encoding="utf-8", errors="replace")
pairs = [(a, b) for a, b in re.findall(
    r'atomName1="(L\d+)"\s+atomName2="(L\d+)"', xml) if a in name2idx and b in name2idx]

rows = list(csv.DictReader(CSV_POSE.open(encoding="utf-8")))
L = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
X = np.array([[p.x, p.y, p.z] for p in prot.positions])
P = X[prot_idx]
pc = P.mean(0)

ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML), str(FOLATE_XML))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)


def bonds(pos):
    return np.array([np.linalg.norm(pos[name2idx[a]] - pos[name2idx[b]])
                     for a, b in pairs])


def show(label, pos, topn=4):
    d = bonds(pos)
    dmin = float(np.linalg.norm(pos[lig_idx][:, None, :] - pos[prot_idx][None, :, :],
                                axis=2).min())
    print(f"  [{label}] min ligand-protein {dmin:.3f} nm; "
          f"bonds min {d.min():.4f} median {np.median(d):.4f} max {d.max():.4f} nm")
    for k in np.argsort(-d)[:topn]:
        a, b = pairs[k]
        mark = "  <-- BAD" if d[k] > 0.20 else ""
        print(f"       {a}({element.get(a,'?')})-{b}({element.get(b,'?')}) "
              f"{d[k]:.4f} nm ({d[k]*10:.2f} A){mark}")


# place the ligand at a clean contact distance
base = L - L.mean(0) + pc
best = None
for dist in np.arange(1.0, 4.01, 0.05):
    for ax in np.eye(3):
        t = base + ax * dist
        dm = float(np.linalg.norm(t[:, None, :] - P[None, :, :], axis=2).min())
        if best is None or abs(dm - 0.35) < abs(best[0] - 0.35):
            best = (dm, t.copy(), dist, tuple(ax))
dm, Lp, dist, ax = best
print("=" * 88)
print(f"ligand placed at offset {dist:.2f} nm along {ax}, min distance {dm:.3f} nm")
print("=" * 88)

pos = X.copy()
for k, i in enumerate(lig_idx):
    pos[i] = Lp[k]
show("initial", pos)

# ---------------------------------------------------------------------------
# staged minimisation
# ---------------------------------------------------------------------------
sim = Simulation(prot.topology, system,
                 LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond,
                                          1.0 * unit.femtosecond),
                 Platform.getPlatformByName("CPU"))
sim.context.setPositions([Vec3(*map(float, p)) for p in pos])

# stage 1: restrain the ligand's heavy atoms, relax everything else
restraint = CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
restraint.addGlobalParameter("k", 10000.0)
for pname in ("x0", "y0", "z0"):
    restraint.addPerParticleParameter(pname)
heavy = [i for i in lig_idx if element[atoms[i].name] != "H"]
for i in heavy:
    restraint.addParticle(i, [float(v) for v in pos[i]])
system.addForce(restraint)
sim.context.reinitialize(preserveState=True)
sim.minimizeEnergy(maxIterations=3000)
st = sim.context.getState(getPositions=True)
show("stage 1 (ligand restrained)", np.array([[q.x, q.y, q.z] for q in st.getPositions()]))

# stage 2: release and minimise fully
system.removeForce(system.getNumForces() - 1)
sim.context.reinitialize(preserveState=True)
sim.minimizeEnergy(maxIterations=5000)
st = sim.context.getState(getPositions=True)
p2 = np.array([[q.x, q.y, q.z] for q in st.getPositions()])
show("stage 2 (released)", p2)

print(f"\n  final PE = {sim.context.getState(getEnergy=True).getPotentialEnergy()}")
d = bonds(p2)
bad = [(pairs[k], d[k]) for k in np.argsort(-d)[:3] if d[k] > 0.20]
print(f"  bonds still >2.0 A: {len([1 for x in d if x > 0.20])}"
      + (f" -> {[(a,b,round(v,4)) for (a,b),v in bad]}" if bad else ""))
