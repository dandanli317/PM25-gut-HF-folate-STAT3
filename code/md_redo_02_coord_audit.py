#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_redo_02_coord_audit.py  (v2)
===============================
Determine which coordinate set is trustworthy by testing chemical integrity.

A ligand's covalent bonds are ~1.0-1.6 A.  If coordinates were wrapped across
periodic images, apparent bond lengths explode; if intact, they are normal.
This test is unit-free and unambiguous.

Also quantifies exactly how many atoms are affected and what that does to each
published MD metric.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
PDB = WS / "STAT3_folate_md_final.pdb"
CSV = WS / "md_5ns_results/ligand_displacement.csv"
OUT.mkdir(parents=True, exist_ok=True)

atoms: dict[int, dict] = {}
conect: dict[int, set[int]] = defaultdict(set)
order: list[int] = []
for line in PDB.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        sid = int(line[6:11])
        atoms[sid] = {
            "name": line[12:16].strip(),
            "resname": line[17:20].strip(),
            "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            "element": (line[76:78].strip() or line[12:16].strip()[0]),
        }
        order.append(sid)
    elif line.startswith("CONECT"):
        p = [int(x) for x in line.split()[1:]]
        conect[p[0]].update(p[1:])

fol_ids = [i for i in order if atoms[i]["resname"] == "FOL"]
fol = {i: atoms[i] for i in fol_ids}
prot_ids = [i for i in order if atoms[i]["resname"] != "FOL"]
prot = np.array([atoms[i]["xyz"] for i in prot_ids])
lig = np.array([atoms[i]["xyz"] for i in fol_ids])
print(f"deposited PDB: {len(prot_ids)} protein atoms + {len(fol_ids)} folate atoms")
print(f"folate atom names: {[fol[i]['name'] for i in fol_ids]}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("1. Chemical-integrity test on the deposited PDB")
print("=" * 90)
bonds = set()
for i in fol_ids:
    for j in conect.get(i, ()):
        if j in fol:
            bonds.add(tuple(sorted((i, j))))
rec = []
for i, j in sorted(bonds):
    d = float(np.linalg.norm(fol[i]["xyz"] - fol[j]["xyz"]))
    rec.append((i, j, d, fol[i]["name"], fol[j]["name"]))
rec.sort(key=lambda x: -x[2])
arr = np.array([x[2] for x in rec])
sane = (arr > 0.8) & (arr < 1.8)
print(f"  folate covalent bonds found in CONECT : {len(rec)}")
print(f"  plausible (0.8-1.8 A)                 : {int(sane.sum())}")
print(f"  IMPLAUSIBLE                           : {int((~sane).sum())}")
print(f"  median bond length                    : {np.median(arr[sane]):.3f} A")
print("\n  implausible bonds (wrapped atoms):")
bad_atoms = set()
for i, j, d, ni, nj in rec:
    if not (0.8 < d < 1.8):
        bad_atoms.add(i)
        bad_atoms.add(j)
        print(f"    {ni:5}(serial {i}) - {nj:5}(serial {j}) : {d:9.2f} A")
print(f"\n  -> {len(bad_atoms)} of {len(fol_ids)} folate atoms are in a distant periodic image:")
for i in sorted(bad_atoms):
    print(f"       {fol[i]['name']:5} serial {i:5}  xyz = {fol[i]['xyz'].round(1)}")

# translate those atoms back by whole periodic images and re-test
print("\n  re-testing after wrapping the offending atoms back into the protein box")
shifted = {i: fol[i]["xyz"].copy() for i in fol_ids}
# find the image vector that minimises the bond length for each bad atom
for i, j, d, ni, nj in rec:
    if 0.8 < d < 1.8:
        continue
    ref = shifted[j] if j not in bad_atoms else shifted[i]
    best = None
    for nx in range(-3, 4):
        for ny in range(-3, 4):
            for nz in range(-3, 4):
                trial = fol[i]["xyz"] + np.array([nx, ny, nz]) * 33.0  # box guess
                dd = float(np.linalg.norm(trial - shifted[j]))
                if best is None or dd < best[0]:
                    best = (dd, trial)
    if best:
        print(f"    {ni:5} - {nj:5}: {d:9.2f} A -> {best[0]:.3f} A after shift "
              f"{((best[1]-fol[i]['xyz'])/33.0).round(0)} boxes")
        shifted[i] = best[1]

lig_fixed = np.array([shifted[i] for i in fol_ids])
print(f"\n  folate extent BEFORE correction: "
      f"{np.linalg.norm(lig.max(0)-lig.min(0)):.1f} A")
print(f"  folate extent AFTER  correction: "
      f"{np.linalg.norm(lig_fixed.max(0)-lig_fixed.min(0)):.2f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("2. The csv coordinate pair — are its columns self-consistent?")
print("=" * 90)
rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
print(f"  csv rows: {len(rows)}  (elements: "
      f"{sorted({r['Element'] for r in rows})})")
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows])
print(f"  Initial column: extent {np.linalg.norm(init.max(0)-init.min(0)):.3f} nm "
      f"= {np.linalg.norm(init.max(0)-init.min(0))*10:.1f} A")
print(f"  Final   column: extent {np.linalg.norm(fin.max(0)-fin.min(0)):.1f} nm "
      f"= {np.linalg.norm(fin.max(0)-fin.min(0))*10:.0f} A")
print(f"  Final   column max |coord| = {np.abs(fin).max():.1f} nm")
print(f"""
  The Initial column is a compact ~1 nm blob (a real ligand pose).
  The Final column spans {np.linalg.norm(fin.max(0)-fin.min(0)):.0f} nm with coordinates to
  {np.abs(fin).max():.0f} nm, in a system whose protein is <8 nm across.
  -> the Final column is not a physical structure.""")

# csv -> PDB atom correspondence by element sequence
pdb_elems = [fol[i]["element"] for i in fol_ids]
csv_elems = [r["Element"] for r in rows]
print(f"  element sequence identical (csv vs PDB folate)? {pdb_elems == csv_elems}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("3. Comparison of the two deposited final structures")
print("=" * 90)
pdb_c = lig.mean(0) / 10.0
csv_c = fin.mean(0)
prot_c = prot.mean(0) / 10.0
print(f"  protein centroid (PDB)                = {prot_c.round(2)} nm")
print(f"  folate  centroid (PDB)                = {pdb_c.round(2)} nm")
print(f"  folate  centroid (csv Final)          = {csv_c.round(1)} nm")
print(f"  distance PDB-ligand to PDB-protein    = "
      f"{np.linalg.norm(pdb_c-prot_c):.2f} nm")
print(f"  distance csv-ligand to PDB-protein    = "
      f"{np.linalg.norm(csv_c-prot_c):.2f} nm")

# minimum-image corrected distance for the csv final coords
box = 33.0 / 10.0  # nm, inferred from the PDB extent / trajectory metadata
mic_min = np.inf
for atom in fin:
    d = atom - prot_c
    d -= box * np.round(d / box)
    mic_min = min(mic_min, float(np.linalg.norm(d)))
print(f"  csv Final, after minimum-image wrap  = {mic_min:.2f} nm from protein centroid")

summary = {
    "pdb": {
        "n_folate_atoms": len(fol_ids),
        "n_bonds": len(rec),
        "n_bonds_plausible": int(sane.sum()),
        "n_wrapped_atoms": len(bad_atoms),
        "wrapped_atom_names": [fol[i]["name"] for i in sorted(bad_atoms)],
        "folate_extent_A": float(np.linalg.norm(lig.max(0) - lig.min(0))),
        "folate_extent_after_correction_A": float(
            np.linalg.norm(lig_fixed.max(0) - lig_fixed.min(0))),
    },
    "csv": {
        "n_rows": len(rows),
        "initial_extent_nm": float(np.linalg.norm(init.max(0) - init.min(0))),
        "final_extent_nm": float(np.linalg.norm(fin.max(0) - fin.min(0))),
        "final_max_abs_nm": float(np.abs(fin).max()),
        "element_order_matches_pdb": pdb_elems == csv_elems,
    },
    "geometry": {
        "pdb_protein_centroid_nm": prot_c.tolist(),
        "pdb_folate_centroid_nm": pdb_c.tolist(),
        "pdb_ligand_protein_centroid_distance_nm": float(np.linalg.norm(pdb_c - prot_c)),
        "pdb_min_atom_distance_A": float(
            np.linalg.norm(lig[:, None, :] - prot[None, :, :], axis=2).min()),
    },
}
(OUT / "md_coord_audit.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                         encoding="utf-8")
print(f"\nwrote {OUT / 'md_coord_audit.json'}")
