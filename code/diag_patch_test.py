#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_patch_test.py — verify ff_patch restores the two missing O-H bonds, then
minimise to confirm the ligand is now mechanically stable.

This is the decisive test: if the O-H bonds carry a force constant, the two
hydrogens that the authors' run flung to 385-708 A should stay put.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import LangevinMiddleIntegrator, Platform, Vec3, unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile, Simulation

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ff_patch import audit_and_patch, ligand_bond_report, parse_template  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
FOLATE_SRC = ORIG / "md_simulation" / "folate_gaff2.xml"
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"
CSV_POSE = ROOT / "workspace_split" / "md_5ns_results" / "ligand_displacement.csv"

# ---------------------------------------------------------------- retype
import re
xml = FOLATE_SRC.read_text(encoding="utf-8", errors="replace")
fixed = xml
for nm in ("L15", "L18"):
    fixed, _ = re.subn(rf'(<Atom\s+name="{nm}"\s+type=")os(")', r"\1oh\2", fixed)
tmp = ROOT / "audit" / "md_run_fixed"
tmp.mkdir(parents=True, exist_ok=True)
FOLATE_FIXED = tmp / "folate_gaff2_corrected.xml"
FOLATE_FIXED.write_text(fixed, encoding="utf-8")

print("=" * 92)
print("1. types and bonds declared by the CORRECTED template")
print("=" * 92)
types, charges, bonds = parse_template(FOLATE_FIXED)
print(f"  {len(types)} atoms, {len(bonds)} bonds")
for nm in ("L15", "L18", "L43", "L44"):
    print(f"    {nm}: type={types[nm]}  charge={charges[nm]:+.4f}")
print(f"  O-H bonds declared: "
      f"{[b for b in bonds if b in (('L15','L43'),('L43','L15'),('L18','L44'),('L44','L18'))]}")

# ---------------------------------------------------------------- build
prot = PDBFile(str(PROT_PDB))
atoms = list(prot.topology.atoms())
lig_atoms = [a for a in atoms if a.residue.name == "FOL"]
lig_idx = [a.index for a in lig_atoms]
prot_idx = [a.index for a in atoms if a.residue.name != "FOL"]

ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML),
                str(FOLATE_FIXED))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)

print("\n" + "=" * 92)
print("2. audit the System and patch missing ligand bonds")
print("=" * 92)
report = audit_and_patch(system, prot.topology, lig_atoms, types, bonds)
for a, b, t1, t2, r0, k in [(x["a"], x["b"], x["types"][0], x["types"][1],
                            x["r0_A"], x["k"]) for x in report["added"]]:
    print(f"    ADDED {a}({t1})-{b}({t2}): r0={r0:.3f} A, k={k:.0f}")
if report["unpatchable"]:
    print(f"    UNPATCHABLE: {report['unpatchable']}")

print("\n  all ligand bonds now in the System:")
rep = ligand_bond_report(system, prot.topology, lig_atoms)
for (a, b), (r0, k) in sorted(rep.items()):
    flag = "  <-- zero k!" if k <= 0 else ""
    if a in ("L15", "L18", "L43", "L44") or b in ("L15", "L18", "L43", "L44"):
        print(f"    {a}-{b}: r0={r0:.3f} A, k={k:.0f}{flag}")
zeros = [k for (r0, k) in rep.values() if k <= 0]
print(f"  ligand bonds with zero force constant: {len(zeros)}")

# ---------------------------------------------------------------- minimise
print("\n" + "=" * 92)
print("3. minimise and check that the two hydrogens stay bonded")
print("=" * 92)
rows = list(csv.DictReader(CSV_POSE.open(encoding="utf-8")))
L = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
X = np.array([[p.x, p.y, p.z] for p in prot.positions])
P = X[prot_idx]
base = L - L.mean(0) + P.mean(0)
best = None
for dist in np.arange(0.6, 4.01, 0.05):
    for ax in np.eye(3):
        t = base + ax * dist
        dm = float(np.linalg.norm(t[:, None, :] - P[None, :, :], axis=2).min())
        if best is None or abs(dm - 0.33) < abs(best[0] - 0.33):
            best = (dm, t.copy(), dist)
dm, Lp, dist = best
pos = X.copy()
for k, i in enumerate(lig_idx):
    pos[i] = Lp[k]
print(f"  ligand placed at offset {dist:.2f} nm, min distance {dm:.3f} nm")

sim = Simulation(prot.topology, system,
                 LangevinMiddleIntegrator(310 * unit.kelvin, 1 / unit.picosecond,
                                          1.0 * unit.femtosecond),
                 Platform.getPlatformByName("CPU"))
sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
print(f"  initial PE = {sim.context.getState(getEnergy=True).getPotentialEnergy()}")
sim.minimizeEnergy(maxIterations=5000)
st = sim.context.getState(getPositions=True, getEnergy=True)
print(f"  after minimisation PE = {st.getPotentialEnergy()}")

p2 = np.array([[q.x, q.y, q.z] for q in st.getPositions()])
name2idx = {a.name: a.index for a in lig_atoms}
d = np.array([np.linalg.norm(p2[name2idx[a]] - p2[name2idx[b]]) for a, b in bonds])
print(f"\n  ligand bonds after minimisation: min {d.min():.4f} median "
      f"{np.median(d):.4f} max {d.max():.4f} nm")
for k in np.argsort(-d)[:5]:
    a, b = bonds[k]
    print(f"    {a}({types[a]})-{b}({types[b]}): {d[k]:.4f} nm ({d[k]*10:.2f} A)"
          + ("   <-- BAD" if d[k] > 0.20 else ""))
nbad = int((d > 0.20).sum())
print(f"\n  bonds >2.0 A: {nbad}/{len(d)}")
print("  VERDICT: " + ("ligand is mechanically stable after patching"
                       if nbad == 0 else "STILL UNSTABLE"))
