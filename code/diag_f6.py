#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""diag_f6.py — inspect the O-H bond parameters after the os->oh retype."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"
RUN = ROOT / "audit" / "md_run_fixed"

# the retyped template produced by the last run
corrected = RUN / "folate_gaff2_corrected.xml"
print("corrected template exists:", corrected.exists())
txt = corrected.read_text(encoding="utf-8", errors="replace")
for nm in ("L15", "L18", "L43", "L44"):
    m = re.search(rf'<Atom\s+name="{nm}"[^>]*>', txt)
    print(f"  {m.group(0) if m else nm + ' not found'}")

prot = PDBFile(str(PROT_PDB))
atoms = list(prot.topology.atoms())
name2idx = {a.name: a.index for a in atoms}
print(f"\nsystem topology: {prot.topology.getNumAtoms()} atoms")
for nm in ("L15", "L18", "L43", "L44"):
    print(f"  {nm} -> index {name2idx.get(nm)}")

ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML),
                str(corrected))
system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                         nonbondedCutoff=1.2 * unit.nanometer,
                         constraints=HBonds, rigidWater=True)

hb = next(f for f in system.getForces() if isinstance(f, openmm.HarmonicBondForce))
print(f"\nHarmonicBondForce: {hb.getNumBonds()} bonds")
targets = {frozenset((name2idx[o], name2idx[h]))
           for o, h in (("L15", "L43"), ("L18", "L44"))}
hits = 0
for i in range(hb.getNumBonds()):
    p1, p2, r0, k = hb.getBondParameters(i)
    if frozenset((p1, p2)) in targets:
        hits += 1
        nm1 = atoms[p1].name if p1 < len(atoms) else "?"
        nm2 = atoms[p2].name if p2 < len(atoms) else "?"
        print(f"  FOUND bond {nm1}({p1})-{nm2}({p2}): r0 = {r0._value*10:.3f} A, "
              f"k = {k._value:.2f} kJ/mol/nm^2")
print(f"target bonds found: {hits}/2")

# show all bonds involving L15/L18/L43/L44
print("\nall bonds involving the four atoms of interest:")
for i in range(hb.getNumBonds()):
    p1, p2, r0, k = hb.getBondParameters(i)
    if p1 in (name2idx["L15"], name2idx["L18"], name2idx["L43"], name2idx["L44"]) or \
       p2 in (name2idx["L15"], name2idx["L18"], name2idx["L43"], name2idx["L44"]):
        print(f"  {atoms[p1].name}({p1})-{atoms[p2].name}({p2}): "
              f"r0={r0._value*10:.3f} A  k={k._value:.2f}")

# what did ForceField actually use for the ligand template?
print("\nforce field templates matching FOL:")
for name in list(ff._templates)[:5]:
    print("  ", name)
print("  total templates:", len(ff._templates))
for tname, t in ff._templates.items():
    if tname == "FOL":
        print("  FOL template atoms:", list(t.atoms.keys())[:6], "...")
        for a, res in list(t.atoms.items()):
            if a in ("L15", "L18", "L43", "L44"):
                print(f"    {a}: type={res.type} charge={res.charge}")
