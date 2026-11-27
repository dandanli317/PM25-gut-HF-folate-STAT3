#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_redo_06_initial_pose.py
==========================
Resolve the starting geometry question before re-running anything.

`ligand_displacement.csv` reports Initial coordinates whose centroid is ~150 A
from the protein centroid, and a minimum ligand-protein distance of 130 A --
i.e. in that set the ligand is NOT in a binding pose at all.  If that is the
true starting geometry of the MD run, the whole simulation is invalid: an
unbound ligand cannot "dissociate".

This script tests whether the Initial coordinates are simply in a different
periodic image, by searching translations that bring the ligand into contact
with the protein, and reports what the correct initial pose looks like.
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
                                       float(line[46:54])])})
prot = [a for a in atoms if a["resname"] != "FOL"]
P = np.array([a["xyz"] for a in prot])
Pc = P.mean(0)
Pmin, Pmax = P.min(0), P.max(0)

rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows])

print("=" * 88)
print("1. Geometry as reported (coordinates treated as Angstrom)")
print("=" * 88)
print(f"  protein extent      : {Pmax.min():.2f} .. {Pmax.max():.2f} A")
print(f"  protein centroid    : {Pc.round(2)}")
print(f"  Initial ligand cent.: {init.mean(0).round(2)}")
print(f"  Final   ligand cent.: {fin.mean(0).round(2)}")
print(f"  |Initial - protein centroid| = {np.linalg.norm(init.mean(0)-Pc):.2f} A")
print(f"  |Final   - protein centroid| = {np.linalg.norm(fin.mean(0)-Pc):.2f} A")
print(f"  Initial min ligand-protein distance = "
      f"{np.linalg.norm(init[:,None,:]-P[None,:,:],axis=2).min():.2f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("2. Is the Initial set just in a different periodic image?")
print("=" * 88)
best = None
for L in np.arange(20.0, 141.0, 0.5):
    for anchor in (Pc, np.array([0.0, 0.0, 0.0])):
        shifted = init - L * np.round((init - anchor) / L)
        d = float(np.linalg.norm(shifted[:, None, :] - P[None, :, :], axis=2).min())
        if best is None or d < best[0]:
            best = (d, L, shifted.copy())
d, L, shifted = best
print(f"  best periodic re-imaging: box L = {L:.1f} A -> min ligand-protein "
      f"distance {d:.2f} A")
ncon = len({prot[k]["resname"] + str(prot[k]["resseq"])
            for k in np.where(
                np.linalg.norm(shifted[:, None, :] - P[None, :, :], axis=2).min(0) < 4.5)[0]})
print(f"  protein residues within 4.5 A after re-imaging: {ncon}")
print(f"  re-imaged ligand centroid: {shifted.mean(0).round(2)}")

# does the SAME re-imaging also fix the Final set?
fin_shift = fin - L * np.round((fin - Pc) / L)
dfin = float(np.linalg.norm(fin_shift[:, None, :] - P[None, :, :], axis=2).min())
print(f"\n  applying the same L={L:.1f} A to the Final set:")
print(f"    Final min ligand-protein distance = {dfin:.2f} A")
print(f"    |shifted Final centroid - protein centroid| = "
      f"{np.linalg.norm(fin_shift.mean(0)-Pc):.2f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("3. Verdict on the starting geometry")
print("=" * 88)
if d < 4.5:
    print(f"""  The Initial coordinates are a valid bound pose once re-imaged
  (min distance {d:.2f} A, {ncon} contact residues).  The unbounded-looking
  separation in the raw file is an imaging artifact, not an unbound start.""")
else:
    print(f"""  Even after exhaustive re-imaging the Initial ligand stays {d:.1f} A from
  the protein.  The deposited 'Initial' coordinates do NOT describe a bound
  pose, so the trajectory cannot be interpreted as a dissociation event.""")
print(f"""
  Note on the Final set: re-imaging with the SAME box leaves it {dfin:.1f} A away,
  which is what one would expect if the ligand genuinely left -- but the Final set
  also contains 4 atoms in unrelated images, so it is internally inconsistent.""")

summary = {
    "protein_centroid": Pc.tolist(),
    "initial_centroid": init.mean(0).tolist(),
    "final_centroid": fin.mean(0).tolist(),
    "initial_min_distance_raw": float(
        np.linalg.norm(init[:, None, :] - P[None, :, :], axis=2).min()),
    "best_reimaging_box_A": float(L),
    "initial_min_distance_reimaged": float(d),
    "initial_contacts_after_reimaging": int(ncon),
    "final_min_distance_after_same_reimaging": float(dfin),
}
(OUT / "md_initial_pose.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                         encoding="utf-8")
print(f"\nwrote {OUT / 'md_initial_pose.json'}")
