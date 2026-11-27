#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_08_inspect_delivered_complex.py

The project's own delivered complex (workspace_split/STAT3_folate_md_final.pdb)
is the only structure that contains the natural (2S) folate, so it is the
candidate starting point for the GROMACS 50 ns re-run.  Before using it, check:

  * composition (protein / ligand / anything else)
  * whether the protein is whole
  * whether the ligand geometry survived the original run (F6: two hydroxyl
    hydrogens had no bond parameter and were flung to hundreds of Angstrom)
  * protein-ligand contacts
"""
from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PDB = ROOT / "workspace_split" / "STAT3_folate_md_final.pdb"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}

prot, lig, other = [], [], []
serial = {}
resn = Counter()
for ln in PDB.read_text(encoding="utf-8").splitlines():
    if not ln.startswith(("ATOM", "HETATM")):
        continue
    nm = ln[12:16].strip()
    rn = ln[17:20].strip()
    xy = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    rec = (nm, rn, int(ln[22:26]), xy)
    resn[rn] += 1
    if rn in AA3:
        prot.append(rec)
    elif rn in ("FOL", "UNK"):
        serial[int(ln[6:11])] = len(lig)
        lig.append(rec)
    else:
        other.append(rec)

print(f"file: {PDB.name}")
print(f"  residues present: {dict(resn)}")
print(f"  protein atoms {len(prot)}   ligand atoms {len(lig)}   "
      f"other atoms {len(other)}")
if other:
    print(f"  other residue names: {sorted(set(o[1] for o in other))}")

P = np.array([r[3] for r in prot])
L = np.array([r[3] for r in lig])
print(f"\n  protein span  {np.round(P.max(0)-P.min(0), 1)} A   "
      f"centre {np.round(P.mean(0), 1)}")
print(f"  ligand  span  {np.round(L.max(0)-L.min(0), 1)} A   "
      f"centre {np.round(L.mean(0), 1)}")

ca = np.array([r[3] for r in prot if r[0] == "CA"])
st = np.linalg.norm(np.diff(ca, axis=0), axis=1)
print(f"  CA count {len(ca)}   CA-CA {st.min():.2f}..{st.max():.2f} A")
print(f"  protein is whole: {st.max() < 4.6}")

d = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2)
print(f"\n  min protein-ligand distance {d.min():.2f} A")
print(f"  protein atoms <4.5 A {int((d.min(0) < 4.5).sum())}")

# ligand bonds from CONECT
bonds, seen = [], set()
for ln in PDB.read_text(encoding="utf-8").splitlines():
    if not ln.startswith("CONECT"):
        continue
    a = serial.get(int(ln[6:11]))
    if a is None:
        continue
    for k in range(11, len(ln), 5):
        c = ln[k:k + 5].strip()
        if not c:
            continue
        b = serial.get(int(c))
        if b is None:
            continue
        key = (min(a, b), max(a, b))
        if key in seen:
            continue
        seen.add(key)
        bonds.append(key)
print(f"\n  ligand CONECT bonds {len(bonds)}")
if bonds:
    bl = np.array([(np.linalg.norm(L[i] - L[j]), lig[i][0], lig[j][0])
                   for i, j in bonds], dtype=object)
    lens = np.array([float(b[0]) for b in bl])
    order = np.argsort(lens)
    print(f"  bond length {lens.min():.3f} .. {lens.max():.3f} A")
    for k in list(order[:4]) + list(order[-8:]):
        print(f"    {bl[k][1]:>5} - {bl[k][2]:<5} {float(bl[k][0]):9.3f} A")
    bad = [(bl[k][1], bl[k][2], float(bl[k][0])) for k in order
           if not (0.85 < float(bl[k][0]) < 1.85)]
    print(f"  bonds outside 0.85-1.85 A: {len(bad)}")
    for b in bad:
        print(f"    BROKEN {b[0]:>5} - {b[1]:<5} {b[2]:9.3f} A")
