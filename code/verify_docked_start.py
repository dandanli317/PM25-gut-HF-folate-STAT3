#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""verify_docked_start.py — sanity-check the docked starting structure."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_fixed"
PDB = RUN / "start_docked.pdb"
XML = RUN / "folate_gaff2_corrected.xml"

prot, lig, names = [], [], {}
for line in PDB.read_text(errors="replace").splitlines():
    if not line.startswith(("ATOM", "HETATM")):
        continue
    xyz = np.array([float(line[30:38]), float(line[38:46]),
                    float(line[46:54])]) / 10.0     # PDB is Angstrom -> nm
    if line[17:20].strip() == "FOL":
        names[line[12:16].strip()] = len(lig)
        lig.append(xyz)
    else:
        prot.append(xyz)
P, L = np.array(prot), np.array(lig)

print("=" * 76)
print("docked starting structure")
print("=" * 76)
print(f"  protein: {len(P)} atoms, extent "
      f"{np.linalg.norm(P.max(0)-P.min(0)):.3f} nm")
print(f"  ligand : {len(L)} atoms, extent "
      f"{np.linalg.norm(L.max(0)-L.min(0)):.3f} nm "
      f"({np.linalg.norm(L.max(0)-L.min(0))*10:.1f} A)")

d = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2)
print(f"\n  minimum ligand-protein distance : {d.min()*10:.2f} A")
print(f"  protein atoms within 4.5 A       : {int((d.min(0) < 0.45).sum())}")
print(f"  protein atoms within 6.0 A       : {int((d.min(0) < 0.60).sum())}")

xml = XML.read_text(encoding="utf-8", errors="replace")
bonds = [(a, b) for a, b in re.findall(
    r'atomName1="(L\d+)"\s+atomName2="(L\d+)"', xml) if a in names and b in names]
db = np.array([np.linalg.norm(L[names[a]] - L[names[b]]) for a, b in bonds]) * 10
print(f"\n  ligand bonds: min {db.min():.3f}  median {np.median(db):.3f}  "
      f"max {db.max():.3f} A")
print(f"  bonds > 2 A : {int((db > 2).sum())}/{len(db)}")

ok = (d.min() * 10 > 2.0 and d.min() * 10 < 4.5
      and int((d.min(0) < 0.45).sum()) >= 5
      and int((db > 2).sum()) == 0)
print("\n  VERDICT: " + ("valid bound-like start" if ok
                         else "PROBLEM -- inspect before running"))
print(f"""
  Reference: the previous (arbitrary-offset) placement gave a minimum distance of
  3.29 A but only ~29 contacts at 4.5 A and drifted apart within 45 ps; this pose
  comes from a rigid-body scan scored with the system's own NonbondedForce
  (-605 kJ/mol).""")
sys.exit(0 if ok else 1)
