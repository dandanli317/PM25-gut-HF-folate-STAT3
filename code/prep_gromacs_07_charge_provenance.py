#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""Isolate the provenance of folate_gaff2_corrected.xml.

It was documented as AM1-BCC.  The shipped generator script
(audit/md_orig/step4_md_simulation.py, line 137) calls
Chem.ComputeGasteigerCharges, so check which method the numbers match.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
XML = ROOT / "audit" / "md_run_fixed" / "folate_gaff2_corrected.xml"

ORIG_SMILES = ("c1cc(ccc1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCc2cnc3c(n2)c(=O)"
               "nc([nH]3)N")
REF_S = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
         "C(=O)NC(=N3)N")

print("=" * 78)
print("1. what enantiomer does the generator SMILES encode?")
print("=" * 78)
for tag, smi in (("original step4 FOLATE_SMILES", ORIG_SMILES),
                 ("PubChem folic acid", REF_S)):
    m = Chem.MolFromSmiles(smi)
    key = Chem.InchiToInchiKey(Chem.MolToInchi(m))
    cc = Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                   useLegacyImplementation=False)
    lab = "S (natural L-folate)" if key.endswith("LBPRGKRZSA-N") \
        else ("R (D-folate)" if key.endswith("GFCCVEGCSA-N") else "unknown")
    print(f"  {tag:30s} {key}  -> {lab}   centres {cc}")

print("\n" + "=" * 78)
print("2. which charge model produced the XML numbers?")
print("=" * 78)
tree = ET.parse(XML)
res = tree.getroot().find("Residues").find("Residue")
xq = {a.get("name"): float(a.get("charge")) for a in res.findall("Atom")}
xt = {a.get("name"): a.get("type") for a in res.findall("Atom")}
print(f"  {len(xq)} atoms, charge sum {sum(xq.values()):+.5f}")
by_type = {}
for n, q in xq.items():
    by_type.setdefault(xt[n], []).append(q)
for t in sorted(by_type):
    v = np.array(by_type[t])
    print(f"    {t:3s} n={len(v):2d}  charge {v.min():+.4f} .. {v.max():+.4f}"
          f"  mean {v.mean():+.4f}")

mol = Chem.AddHs(Chem.MolFromSmiles(ORIG_SMILES))
AllChem.ComputeGasteigerCharges(mol)
gast = np.array([a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()])
print(f"\n  Gasteiger recomputed: sum {gast.sum():+.5f}  "
      f"range {gast.min():+.4f} .. {gast.max():+.4f}")

xvals = np.array(sorted(xq.values()))
print(f"  XML charges sorted  : {np.round(xvals[:6], 4)} ... "
      f"{np.round(xvals[-6:], 4)}")
print(f"  Gasteiger sorted    : {np.round(np.sort(gast)[:6], 4)} ... "
      f"{np.round(np.sort(gast)[-6:], 4)}")

# per-element multiset comparison is the decisive test
xel = Counter()
for n in xq:
    t = xt[n]
    el = ("C" if t.startswith("c") else "N" if t.startswith("n")
          else "O" if t.startswith("o") else "H")
    xel[el] += 1
gel = Counter(a.GetSymbol() for a in mol.GetAtoms())
print(f"\n  element counts XML {dict(xel)}")
print(f"  element counts SMILES {dict(gel)}")

for el in ("O", "N", "C", "H"):
    xi = np.sort([q for n, q in xq.items() if
                  (("C" if xt[n].startswith("c") else "N"
                    if xt[n].startswith("n") else "O"
                    if xt[n].startswith("o") else "H") == el)])
    gi = np.sort([g for a, g in zip(mol.GetAtoms(), gast)
                  if a.GetSymbol() == el])
    if len(xi) != len(gi):
        print(f"  {el}: cannot compare ({len(xi)} vs {len(gi)})")
        continue
    print(f"  {el}: max |XML - Gasteiger| per sorted atom = "
          f"{np.abs(xi - gi).max():.4f}")
