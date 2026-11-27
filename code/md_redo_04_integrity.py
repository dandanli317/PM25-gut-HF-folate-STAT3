#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_redo_04_integrity.py
=======================
Final integrity assessment of the deposited MD data.

Question: is the corruption confined to the ligand, or is the whole deposited
structure unusable?  Answering this decides whether the MD stage must be re-run.

Tests
-----
1. Protein backbone geometry: CA-CA virtual bond lengths along the chain.  A
   correctly imaged protein has ~3.8 A CA-CA distances; wrapped or broken chains
   show huge jumps.
2. Protein radius of gyration / max dimension, against the 130-residue domain.
3. Ligand geometry from every available source.
4. Whether any deposited coordinate set supports the published conclusion.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
PDB = WS / "STAT3_folate_md_final.pdb"

atoms = []
for line in PDB.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        atoms.append({
            "name": line[12:16].strip(), "resname": line[17:20].strip(),
            "chain": line[21], "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            "element": (line[76:78].strip() or line[12:16].strip()[0]),
        })

prot = [a for a in atoms if a["resname"] != "FOL"]
lig = [a for a in atoms if a["resname"] == "FOL"]
P = np.array([a["xyz"] for a in prot])
L = np.array([a["xyz"] for a in lig])
print(f"deposited frame: {len(prot)} protein atoms, {len(lig)} folate atoms")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("1. Protein backbone continuity (CA-CA virtual bonds)")
print("=" * 88)
ca = [a for a in prot if a["name"] == "CA"]
print(f"  CA atoms: {len(ca)}")
d = [float(np.linalg.norm(ca[i]["xyz"] - ca[i + 1]["xyz"])) for i in range(len(ca) - 1)]
d = np.array(d)
print(f"  CA-CA distance: min {d.min():.2f}  median {np.median(d):.2f}  "
      f"max {d.max():.2f} A   (a normal chain is ~3.8 A)")
broken = int((d > 5.0).sum())
print(f"  chain breaks (>5.0 A): {broken} / {len(d)}")
if broken:
    for i in np.where(d > 5.0)[0]:
        print(f"    {ca[i]['resname']}{ca[i]['resseq']} -> "
              f"{ca[i+1]['resname']}{ca[i+1]['resseq']}: {d[i]:.2f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("2. Protein overall size")
print("=" * 88)
c = P.mean(0)
rg = float(np.sqrt(((P - c) ** 2).sum(1).mean()))
ext = float(np.linalg.norm(P.max(0) - P.min(0)))
print(f"  radius of gyration = {rg:.2f} A ({rg/10:.2f} nm)")
print(f"  max dimension      = {ext:.2f} A ({ext/10:.2f} nm)")
print(f"  expected for a 130-residue SH2 domain: Rg ~ 13-16 A")
print(f"  -> protein geometry is {'CONSISTENT' if 10 < rg < 20 else 'SUSPECT'}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("3. Ligand geometry by source")
print("=" * 88)
rows = list(csv.DictReader((WS / "md_5ns_results/ligand_displacement.csv").open(encoding="utf-8")))
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows]) * 10
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows]) * 10
for nm, co in (("PDB folate (deposited)", L),
               ("csv Initial column", init),
               ("csv Final column", fin)):
    print(f"  {nm:24} extent {np.linalg.norm(co.max(0)-co.min(0)):10.2f} A   "
          f"max |coord| {np.abs(co).max():9.1f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("4. Does ANY deposited coordinate set support the published conclusion?")
print("=" * 88)
dmat = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2)
print(f"  PDB final frame: minimum folate-protein distance = {dmat.min():.2f} A")
print(f"                   protein residues within 4 A     = "
      f"{len({a['resname']+str(a['resseq']) for k, a in enumerate(prot) if dmat.min(0)[k] < 4.0})}")
print(f"  csv Final column is not a physical structure (extent "
      f"{np.linalg.norm(fin.max(0)-fin.min(0)):.0f} A in a {ext:.0f} A system)")
print("""
  The deposited PDB final frame does place the folate far from the protein
  (min distance %.1f A), so the protein and ligand are separated in that snapshot.
  However the SAME snapshot contains folate covalent bonds of 2730 A and 2237 A,
  i.e. 4 ligand atoms were written in distant periodic images.  Because no
  trajectory is provided, neither the per-atom displacement, nor the ligand
  RMSD, nor the per-frame hydrogen-bond count can be validated or recomputed.""" % dmat.min())

summary = {
    "protein": {"n_atoms": len(prot), "n_ca": len(ca), "rg_A": rg, "extent_A": ext,
                "ca_ca_median_A": float(np.median(d)),
                "ca_ca_max_A": float(d.max()), "chain_breaks_gt_5A": broken},
    "ligand": {"n_atoms": len(lig),
               "pdb_extent_A": float(np.linalg.norm(L.max(0) - L.min(0))),
               "csv_initial_extent_A": float(np.linalg.norm(init.max(0) - init.min(0))),
               "csv_final_extent_A": float(np.linalg.norm(fin.max(0) - fin.min(0)))},
    "published_metrics": {
        "centroid_displacement_nm": 144.8625,
        "ligand_rmsd_nm": 487.4789,
        "max_atom_displacement_nm": 2636.5341,
        "pl_hbonds_per_frame": 0,
    },
    "verdict": "deposited coordinates corrupted; trajectory required to recompute",
    "pdb_final_min_ligand_protein_distance_A": float(dmat.min()),
}
(OUT / "md_integrity.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                      encoding="utf-8")
print(f"\nwrote {OUT / 'md_integrity.json'}")
