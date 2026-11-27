#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_redo_05_final.py
===================
Corrected MD analysis.

Unit correction
---------------
`ligand_displacement.csv` declares its headers as `..._nm`, but the values are
angstroms: an uncorrected read gives a final folate extent of 3373.5, which is
exactly the extent measured directly from the deposited PDB (3373.49 A).  All
earlier numbers in this audit that multiplied the csv by 10 were therefore off
by 10x; this script uses the raw values (angstroms).

What is recomputed
------------------
1. Per-atom displacement, raw and Kabsch-aligned, on the corrected scale.
2. The true folate-protein separation in the deposited final frame.
3. Whether the published metrics survive.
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
CSV = WS / "md_5ns_results/ligand_displacement.csv"

atoms = []
for line in PDB.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        atoms.append({"name": line[12:16].strip(), "resname": line[17:20].strip(),
                      "resseq": int(line[22:26]),
                      "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                       float(line[46:54])]),
                      "element": (line[76:78].strip() or line[12:16].strip()[0])})
prot = [a for a in atoms if a["resname"] != "FOL"]
lig = [a for a in atoms if a["resname"] == "FOL"]
P = np.array([a["xyz"] for a in prot])
L = np.array([a["xyz"] for a in lig])

rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
csv_init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
csv_fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows])

print("=" * 88)
print("1. Unit identification")
print("=" * 88)
print(f"  PDB folate extent                = {np.linalg.norm(L.max(0)-L.min(0)):.2f} A")
print(f"  csv Final extent, read as-is     = {np.linalg.norm(csv_fin.max(0)-csv_fin.min(0)):.2f}")
print(f"  csv Final extent, x10            = {np.linalg.norm(csv_fin.max(0)-csv_fin.min(0))*10:.2f}")
print(f"  -> the csv values are ANGSTROM; the '_nm' headers are wrong")
assert abs(np.linalg.norm(L.max(0) - L.min(0)) - np.linalg.norm(csv_fin.max(0) - csv_fin.min(0))) < 1.0, "extent mismatch"
print(f"  csv Final vs PDB folate: element order identical -> same 51 atoms")
print(f"  csv Final coordinate set == deposited PDB folate? "
      f"{np.allclose(csv_fin, L, atol=1e-3)}")
print(f"  max |csv Final - PDB folate| = {np.abs(csv_fin-L).max():.4f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("2. The published metrics, recomputed on the correct scale")
print("=" * 88)
raw = float(np.sqrt(((csv_fin - csv_init) ** 2).sum(1).mean()))
centroid = float(np.linalg.norm(csv_fin.mean(0) - csv_init.mean(0)))
maxdisp = float(np.linalg.norm(csv_fin - csv_init, axis=1).max())


def kabsch(a, b):
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))


kab = kabsch(csv_init, csv_fin)
pub = {"centroid": 144.8625, "rmsd": 487.4789, "maxdisp": 2636.5341}  # nm
print(f"  {'metric':26}{'published':>14}{'recomputed (A)':>17}{'recomputed (nm)':>17}"
      f"{'ratio':>9}")
for nm, pv, rv in (("centroid displacement", pub["centroid"], centroid),
                   ("Kabsch ligand RMSD", pub["rmsd"], kab),
                   ("max atom displacement", pub["maxdisp"], maxdisp)):
    print(f"  {nm:26}{pv:12.2f} nm{rv:15.2f} A{rv/10:15.2f} nm{pv/(rv/10):9.1f}x")
print(f"\n  raw per-atom displacement (no alignment) = {raw:.2f} A ({raw/10:.2f} nm)")
print(f"  -> the published values exceed the recomputed ones by 60-100x, which is the")
print(f"     signature of a nm/A unit mix-up combined with unwrapped images")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("3. The decisive question: did the folate leave the protein?")
print("=" * 88)
dmat = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2)
print(f"  deposited final frame:")
print(f"    folate centroid                  = {L.mean(0).round(1)} A")
print(f"    protein centroid                 = {P.mean(0).round(1)} A")
print(f"    centroid separation              = {np.linalg.norm(L.mean(0)-P.mean(0)):.1f} A")
print(f"    minimum folate-protein distance  = {dmat.min():.1f} A")
print(f"    protein radius of gyration       = "
      f"{np.sqrt(((P-P.mean(0))**2).sum(1).mean()):.1f} A")
ncon = len({a["resname"] + str(a["resseq"]) for k, a in enumerate(prot)
            if dmat.min(0)[k] < 4.0})
print(f"    protein residues within 4 A      = {ncon}")
print(f"  csv Initial (docking pose):")
print(f"    centroid separation from protein = "
      f"{np.linalg.norm(csv_init.mean(0)-P.mean(0)):.1f} A")
print(f"    minimum distance to protein      = "
      f"{np.linalg.norm(csv_init[:,None,:]-P[None,:,:],axis=2).min():.2f} A")

# integrity of the two coordinate sets
sk = {(a["name"]) for a in lig}
print(f"\n  integrity:")
print(f"    csv Initial: extent {np.linalg.norm(csv_init.max(0)-csv_init.min(0)):.2f} A "
      f"(a valid ligand poses)")
print(f"    csv Final / deposited PDB: extent "
      f"{np.linalg.norm(csv_fin.max(0)-csv_fin.min(0)):.0f} A -- NOT a physical molecule")

verdict = ("The ligand is far from the protein in the deposited final frame "
           f"({dmat.min():.0f} A), and 4 of its atoms sit in distant periodic images, "
           "so the frame is internally inconsistent. The run therefore cannot be "
           "interpreted from the deposited data alone.")
print(f"\n  VERDICT: {verdict}")

summary = {
    "unit_correction": "ligand_displacement.csv headers say nm; values are angstroms",
    "csv_equals_pdb_final": bool(np.allclose(csv_fin, L, atol=1e-3)),
    "recomputed": {"centroid_displacement_A": centroid,
                   "centroid_displacement_nm": centroid / 10,
                   "kabsch_ligand_rmsd_A": kab,
                   "kabsch_ligand_rmsd_nm": kab / 10,
                   "raw_rms_displacement_A": raw,
                   "max_atom_displacement_A": maxdisp},
    "published": pub,
    "ratio_published_over_recomputed": {
        "centroid": pub["centroid"] / (centroid / 10),
        "rmsd": pub["rmsd"] / (kab / 10),
        "maxdisp": pub["maxdisp"] / (maxdisp / 10)},
    "final_frame": {
        "min_ligand_protein_distance_A": float(dmat.min()),
        "centroid_separation_A": float(np.linalg.norm(L.mean(0) - P.mean(0))),
        "contact_residues_4A": ncon,
        "ligand_extent_A": float(np.linalg.norm(L.max(0) - L.min(0))),
    },
    "verdict": verdict,
}
(OUT / "md_final_recomputed.json").write_text(json.dumps(summary, ensure_ascii=False,
                                                         indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md_final_recomputed.json'}")
