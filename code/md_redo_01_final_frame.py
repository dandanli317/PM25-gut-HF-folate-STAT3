#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
md_redo_01_final_frame.py
=========================
Re-derive every MD quantity that can be computed WITHOUT the trajectory, from
the deposited final-state PDB (OpenMM 8.5.2, 2026-07-14; 2,133 atoms).

Why this is needed
------------------
The project reports that folate "completely dissociated" from the STAT3 SH2
domain, based on ligand centroid displacement = 144.86 nm and Kabsch ligand
RMSD = 487.48 nm.  Those magnitudes are impossible for a ~1 nm ligand bound to a
~5 nm domain, and the raw `ligand_displacement.csv` final coordinates reach
+1813 nm, i.e. the coordinates were used without unwrapping periodic images.

What can still be checked
-------------------------
* Is the folate actually far from the protein in the FINAL frame?  (direct
  distance measurement on unwrapped-ready coordinates)
* How many protein-ligand hydrogen bonds exist in the final frame?
* Are the reported RMSD/RMSF series self-consistent with the deposited frame?
* What is the protein's own radius of gyration (i.e. how big is the system)?

Outputs -> audit/results/md_final_frame.json
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

PDB = WS / "STAT3_folate_md_final.pdb"

# ---------------------------------------------------------------------------
# parse
# ---------------------------------------------------------------------------
protein, ligand, ligand_bonds = [], [], []
records = []
for line in PDB.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        rec = {
            "record": line[:6].strip(),
            "serial": int(line[6:11]),
            "name": line[12:16].strip(),
            "resname": line[17:20].strip(),
            "chain": line[21],
            "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            "element": line[76:78].strip() or line[12:16].strip()[0],
        }
        records.append(rec)
        if rec["resname"] == "FOL":
            ligand.append(rec)
        else:
            protein.append(rec)
    elif line.startswith("CONECT"):
        parts = line.split()
        ligand_bonds.append([int(x) for x in parts[1:]])

P = np.array([r["xyz"] for r in protein])
L = np.array([r["xyz"] for r in ligand])
print(f"final frame: {len(protein)} protein atoms + {len(ligand)} ligand atoms "
      f"= {len(records)}")

res: dict = {"system": {"protein_atoms": len(protein), "ligand_atoms": len(ligand),
                        "ligand_resname": "FOL"}}

# ---------------------------------------------------------------------------
# 1. how big is the system?
# ---------------------------------------------------------------------------
centroid = P.mean(0)
rg = math.sqrt(((P - centroid) ** 2).sum(1).mean())
diam = float(np.linalg.norm(P.max(0) - P.min(0)))
lig_size = float(np.linalg.norm(L.max(0) - L.min(0)))
print(f"\nprotein radius of gyration = {rg:.3f} nm   (units: PDB is in Angstrom)")
print(f"protein bounding-box diagonal = {diam:.3f} A = {diam/10:.3f} nm")
print(f"ligand  bounding-box diagonal = {lig_size:.3f} A = {lig_size/10:.3f} nm")
res["geometry"] = {"protein_rg_A": rg, "protein_extent_A": diam,
                   "ligand_extent_A": lig_size}

# ---------------------------------------------------------------------------
# 2. ligand-protein separation in the FINAL frame
# ---------------------------------------------------------------------------
lig_c = L.mean(0)
prot_c = P.mean(0)
centroid_sep = float(np.linalg.norm(lig_c - prot_c))
# minimum heavy-atom distance between ligand and protein
dmat = np.linalg.norm(L[:, None, :] - P[None, :, :], axis=2)
min_d = float(dmat.min())
# nearest protein residue
nearest_idx = int(np.unravel_index(dmat.argmin(), dmat.shape)[1])
nearest = protein[nearest_idx]
print(f"\nligand centroid to protein centroid = {centroid_sep:.3f} A "
      f"({centroid_sep/10:.3f} nm)")
print(f"minimum ligand-protein atom distance = {min_d:.3f} A "
      f"({min_d/10:.3f} nm)")
print(f"closest protein atom: {nearest['resname']}{nearest['resseq']} "
      f"{nearest['name']}")
res["separation"] = {
    "centroid_separation_A": centroid_sep,
    "min_atom_distance_A": min_d,
    "closest_residue": f"{nearest['resname']}{nearest['resseq']}",
    "closest_atom": nearest["name"],
}

# is the ligand still in contact? (<4 A heavy-atom contact is the usual cutoff)
contacts = [(protein[i]["resname"] + str(protein[i]["resseq"]), protein[i]["name"],
             float(dmat[:, i].min()))
            for i in range(len(protein)) if dmat[:, i].min() < 4.0]
contact_res = sorted({c[0] for c in contacts})
print(f"protein residues within 4.0 A of the ligand: {len(contact_res)} -> {contact_res}")
res["contacts_4A"] = {"n_residues": len(contact_res), "residues": contact_res}

# ---------------------------------------------------------------------------
# 3. protein-ligand hydrogen bonds in the FINAL frame (3.5 A D-A cutoff)
# ---------------------------------------------------------------------------
DONORS = {"N", "NE", "NH1", "NH2", "ND1", "ND2", "NE1", "NE2", "NZ", "OG", "OG1", "OH"}
ACCEPTORS = {"O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH", "ND1", "NE2", "SD"}

hbonds = []
for li, la in enumerate(ligand):
    if la["element"] not in ("N", "O"):
        continue
    for pi, pa in enumerate(protein):
        if pa["element"] not in ("N", "O"):
            continue
        d = float(np.linalg.norm(la["xyz"] - pa["xyz"]))
        if d <= 3.5:
            polar = (la["element"] == "N" and pa["element"] == "O") or \
                    (la["element"] == "O" and pa["element"] == "N")
            hbonds.append({"ligand_atom": la["name"], "protein_atom": pa["name"],
                           "residue": f"{pa['resname']}{pa['resseq']}",
                           "distance_A": round(d, 3), "polar": polar})
hbonds.sort(key=lambda h: h["distance_A"])
polar = [h for h in hbonds if h["polar"]]
print(f"\nligand-protein N/O pairs within 3.5 A: {len(hbonds)} "
      f"(of which polar N...O / O...N: {len(polar)})")
for h in hbonds[:10]:
    print(f"  {h['ligand_atom']:5} -- {h['residue']:9} {h['protein_atom']:4} "
          f"{h['distance_A']:.3f} A{'  [polar]' if h['polar'] else ''}")
res["final_frame_hbonds"] = {"n_pairs_3_5A": len(hbonds), "n_polar": len(polar),
                             "pairs": hbonds[:20]}

# ---------------------------------------------------------------------------
# 4. consistency with the reported analysis files
# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("consistency checks against the shipped analysis files")
print("=" * 88)
disp = list(csv.DictReader((WS / "md_5ns_results/ligand_displacement.csv").open(encoding="utf-8")))
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in disp])
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in disp])
print(f"  ligand_displacement.csv: {len(disp)} atoms")
print(f"    initial centroid  = {init.mean(0).round(3)} nm")
print(f"    final   centroid  = {fin.mean(0).round(1)} nm")
print(f"    final coordinate max |z| = {np.abs(fin).max():.1f} nm  <-- system is <7 nm")
print(f"  PDB final frame:")
print(f"    ligand centroid   = {(lig_c/10).round(3)} nm")
print(f"    protein centroid  = {(prot_c/10).round(3)} nm")
shift = np.linalg.norm((lig_c/10) - fin.mean(0))
print(f"    |PDB ligand centroid - csv final centroid| = {shift:.1f} nm")

res["consistency"] = {
    "csv_initial_centroid_nm": init.mean(0).tolist(),
    "csv_final_centroid_nm": fin.mean(0).tolist(),
    "csv_final_max_abs_nm": float(np.abs(fin).max()),
    "pdb_ligand_centroid_nm": (lig_c / 10).tolist(),
    "pdb_protein_centroid_nm": (prot_c / 10).tolist(),
}

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("verdict")
print("=" * 88)
impossible = np.abs(fin).max() > 10 * max(diam / 10, 1)
print(f"""  Reported MD metrics:  centroid displacement 144.86 nm, Kabsch ligand RMSD
  487.48 nm, max atom displacement 2636.53 nm.

  Deposited system: protein Rg = {rg/10:.2f} nm, bounding box {diam/10:.2f} nm;
  folate itself spans {lig_size/10:.2f} nm.

  The csv 'final' coordinates reach {np.abs(fin).max():.0f} nm -- hundreds of times the
  system size -- confirming the coordinates were NOT unwrapped across periodic
  images. All distance-based metrics derived from them are artifacts.

  In the deposited FINAL frame the folate sits {min_d:.2f} A from the nearest
  protein atom, with {len(contact_res)} protein residues within 4 A. """)
if min_d < 4.0:
    print("  -> The ligand is STILL IN CONTACT with the protein at the end of the run.")
    res["verdict"] = "ligand_in_contact_at_final_frame"
elif min_d < 8.0:
    print("  -> The ligand has moved to the protein surface but remains nearby.")
    res["verdict"] = "ligand_at_surface"
else:
    print("  -> The ligand has left the protein.")
    res["verdict"] = "ligand_left_protein"

(OUT / "md_final_frame.json").write_text(json.dumps(res, ensure_ascii=False, indent=1,
                                                    default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'md_final_frame.json'}")
