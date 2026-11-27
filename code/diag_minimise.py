#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_minimise.py — why do two folate bonds stretch during minimisation?

Runs the same build as md_rerun_fixed.py but reports, after each stage, exactly
which bonds are out of range and how the ligand-protein contact evolves.
"""
from __future__ import annotations

import csv
import re
import sys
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
FOLATE_XML = ORIG / "md_simulation" / "folate_gaff2.xml"
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"
CSV_POSE = ROOT / "workspace_split" / "md_5ns_results" / "ligand_displacement.csv"

prot = PDBFile(str(PROT_PDB))
lig_idx = [a.index for a in prot.topology.atoms() if a.residue.name == "FOL"]
prot_idx = [a.index for a in prot.topology.atoms() if a.residue.name != "FOL"]
names = [a.name for a in prot.topology.atoms()]
name2idx = {n: i for i, n in enumerate(names) if i in set(lig_idx)}
elements = {a.name: a.element.symbol for a in prot.topology.atoms()
            if a.index in set(lig_idx)}

xml = FOLATE_XML.read_text(encoding="utf-8", errors="replace")
pairs = [(a, b) for a, b in re.findall(
    r'atomName1="(L\d+)"\s+atomName2="(L\d+)"', xml) if a in name2idx and b in name2idx]

rows = list(csv.DictReader(CSV_POSE.open(encoding="utf-8")))
L = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
X = np.array([[p.x, p.y, p.z] for p in prot.positions])
P = X[prot_idx]
pc = P.mean(0)

ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML),
                str(FOLATE_XML))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)
def new_integrator():
    return LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond,
                                    1.0 * unit.femtosecond)


def report(label, xyz):
    pos = np.array([[p.x, p.y, p.z] for p in xyz])
    d = np.array([np.linalg.norm(pos[name2idx[a]] - pos[name2idx[b]])
                  for a, b in pairs])
    bad = [(pairs[k], d[k]) for k in np.argsort(-d)[:6]]
    dmin = float(np.linalg.norm(pos[lig_idx][:, None, :] - pos[prot_idx][None, :, :],
                                axis=2).min())
    nclose = int((np.linalg.norm(pos[lig_idx][:, None, :] - pos[prot_idx][None, :, :],
                                 axis=2).min(0) < 0.25).sum())
    print(f"\n  [{label}]")
    print(f"    worst bonds:")
    for (a, b), dd in bad:
        flag = "  <-- BAD" if dd > 0.20 else ""
        print(f"      {a}({elements.get(a,'?')})-{b}({elements.get(b,'?')}): "
              f"{dd:.4f} nm ({dd*10:.2f} A){flag}")
    print(f"    min ligand-protein distance {dmin:.3f} nm; "
          f"protein atoms within 2.5 A of ligand: {nclose}")


print("=" * 88)
print("effect of ligand placement distance on induced strain")
print("=" * 88)
for off in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
    trial = (L - L.mean(0) + pc) + np.array([0.0, 0.0, off])
    pos = X.copy()
    for k, i in enumerate(lig_idx):
        pos[i] = trial[k]
    sim = Simulation(prot.topology, system, new_integrator(),
                     Platform.getPlatformByName("CPU"))
    sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
    dmin0 = float(np.linalg.norm(
        trial[:, None, :] - P[None, :, :], axis=2).min())
    sim.minimizeEnergy(maxIterations=3000)
    st = sim.context.getState(getPositions=True)
    p2 = np.array([[q.x, q.y, q.z] for q in st.getPositions()])
    d = np.array([np.linalg.norm(p2[name2idx[a]] - p2[name2idx[b]])
                  for a, b in pairs])
    nbad = int((d > 0.20).sum())
    dmin1 = float(np.linalg.norm(p2[lig_idx][:, None, :] - p2[prot_idx][None, :, :],
                                 axis=2).min())
    print(f"  offset {off:4.1f} nm: start dmin {dmin0:.3f}  ->  after minimisation "
          f"max bond {d.max():.4f} nm, {nbad}/53 bad, final dmin {dmin1:.3f} nm")

print("""
  If every placement leaves 2 bad bonds, the strain is intrinsic to the ligand
  template (e.g. the two O-H bonds of the carboxyl groups), not to the protein
  contact.  In that case those bonds should be relaxed by a short restrained
  minimisation rather than treated as a fatal error.""")
