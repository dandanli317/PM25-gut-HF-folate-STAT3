#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_redo_03_unwrap.py  (v2 — bond-graph unwrapping)
==================================================
Rebuild the true folate geometry from corrupted coordinates using the molecular
bond graph, then answer the question that actually matters:

    did the folate leave the STAT3 SH2 domain during the 5 ns run?

Method
------
47 of the 51 folate atoms are already mutually consistent; 4 are displaced by
whole periodic images.  For each atom in bond-graph order we choose the image
that keeps its covalent bonds near the reference length (median 1.366 A measured
on the intact atoms).  This is the standard unwrapping procedure and does not
require knowing the box length in advance.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict, deque
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
PDB = WS / "STAT3_folate_md_final.pdb"
CSV = WS / "md_5ns_results/ligand_displacement.csv"

# --------------------------------------------------------------------------
atoms: dict[int, dict] = {}
conect: dict[int, set[int]] = defaultdict(set)
order: list[int] = []
for line in PDB.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        sid = int(line[6:11])
        atoms[sid] = {"name": line[12:16].strip(), "resname": line[17:20].strip(),
                      "resseq": int(line[22:26]),
                      "xyz": np.array([float(line[30:38]), float(line[38:46]),
                                       float(line[46:54])]),
                      "element": (line[76:78].strip() or line[12:16].strip()[0])}
        order.append(sid)
    elif line.startswith("CONECT"):
        p = [int(x) for x in line.split()[1:]]
        conect[p[0]].update(p[1:])

fol_ids = [i for i in order if atoms[i]["resname"] == "FOL"]
fol_set = set(fol_ids)
prot = np.array([atoms[i]["xyz"] for i in order if atoms[i]["resname"] != "FOL"])
prot_meta = [atoms[i] for i in order if atoms[i]["resname"] != "FOL"]
lig_pdb = np.array([atoms[i]["xyz"] for i in fol_ids])
bonds = sorted({tuple(sorted((i, j))) for i in fol_ids
                for j in conect.get(i, ()) if j in fol_set})
pos_of = {i: k for k, i in enumerate(fol_ids)}
bond_k = [(pos_of[i], pos_of[j]) for i, j in bonds]

rows = list(csv.DictReader(CSV.open(encoding="utf-8")))
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows]) * 10.0
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows]) * 10.0
print(f"folate: {len(fol_ids)} atoms, {len(bond_k)} bonds; protein {len(prot)} atoms")

# reference bond length and the intact-atom set
ref_bonds = np.array([np.linalg.norm(lig_pdb[i] - lig_pdb[j]) for i, j in bond_k])
intact = ref_bonds < 2.0
print(f"PDB bonds: {intact.sum()} intact (median {np.median(ref_bonds[intact]):.3f} A), "
      f"{(~intact).sum()} broken")
L0 = float(np.median(ref_bonds[intact]))


def unwrap(coords: np.ndarray, box: float) -> np.ndarray:
    """Bond-graph unwrapping: grow outward from the largest intact component."""
    adj = defaultdict(list)
    for a, b in bond_k:
        adj[a].append(b)
        adj[b].append(a)
    # seed = atom whose image is least ambiguous: use the graph centre of the
    # largest component, then BFS assigning images that best match bond lengths
    seen = {0}
    out = coords.copy()
    q = deque([0])
    while q:
        a = q.popleft()
        for b in adj[a]:
            if b in seen:
                continue
            d = out[b] - out[a]
            d -= box * np.round(d / box)
            out[b] = out[a] + d
            seen.add(b)
            q.append(b)
    return out


print("\n" + "=" * 90)
print("1. Unwrap both coordinate sets; pick the box that yields a valid molecule")
print("=" * 90)
def bond_rms(coords):
    d = np.array([np.linalg.norm(coords[i] - coords[j]) for i, j in bond_k])
    return float(np.sqrt(((d - L0) ** 2).mean()))

best = None
for box in np.arange(24.0, 121.0, 0.5):
    for label, co in (("init", init), ("fin", fin)):
        w = unwrap(co, box)
        r = bond_rms(w)
        if best is None or r < best[3]:
            best = (label, box, w, r)
        if box % 10 == 0:
            print(f"  box={box:5.1f} A  {label}: bond RMS deviation {r:10.3f} A")
label, box, good, rms = best
print(f"\n  best: {label} coords, box = {box:.1f} A, bond RMS deviation = {rms:.3f} A")
print(f"  folate extent after unwrapping = {np.linalg.norm(good.max(0)-good.min(0)):.2f} A")
d = np.array([np.linalg.norm(good[i] - good[j]) for i, j in bond_k])
print(f"  bond lengths: min {d.min():.3f}  median {np.median(d):.3f}  max {d.max():.3f} A")

fin_u = unwrap(fin, box)
init_u = unwrap(init, box)
pdb_u = unwrap(lig_pdb, box)
for nm, co in (("init (unwrapped)", init_u), ("fin (unwrapped)", fin_u),
               ("PDB final (unwrapped)", pdb_u)):
    print(f"  {nm:24} extent {np.linalg.norm(co.max(0)-co.min(0)):7.2f} A   "
          f"bond RMS dev {bond_rms(co):8.3f} A")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("2. Did the folate leave the protein?")
print("=" * 90)
prot_c = prot.mean(0)
for nm, co in (("Initial", init_u), ("Final (csv, unwrapped)", fin_u),
               ("Final (PDB, unwrapped)", pdb_u)):
    c = co.mean(0)
    dmat = np.linalg.norm(co[:, None, :] - prot[None, :, :], axis=2)
    ncon = len({prot_meta[k]["resname"] + str(prot_meta[k]["resseq"])
                for k in np.where(dmat.min(0) < 4.0)[0]})
    print(f"  {nm:26} centroid {np.linalg.norm(c-prot_c):7.2f} A from protein centre"
          f"   min atom dist {dmat.min():7.2f} A   residues<4A {ncon}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("3. Corrected ligand RMSD")
print("=" * 90)


def kabsch(a, b):
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))


raw = float(np.sqrt(((fin_u - init_u) ** 2).sum(1).mean()))
kab = kabsch(init_u, fin_u)
print(f"  raw per-atom displacement = {raw:.2f} A ({raw/10:.2f} nm)")
print(f"  Kabsch-aligned RMSD       = {kab:.2f} A ({kab/10:.2f} nm)")
print(f"  project reported          = 4874.79 A (487.48 nm)")
print(f"  the reported value is {4874.79/kab:,.0f}x too large")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("4. Protein-ligand hydrogen bonds, final frame")
print("=" * 90)
pol_L = [k for k, i in enumerate(fol_ids) if atoms[i]["element"] in ("N", "O")]
pol_P = [k for k in range(len(prot_meta)) if prot_meta[k]["element"] in ("N", "O")]
pco = prot[pol_P]
hb = []
for k in pol_L:
    dd = np.linalg.norm(pco - fin_u[k], axis=1)
    for m in np.where(dd <= 3.5)[0]:
        hb.append((atoms[fol_ids[k]]["name"],
                   prot_meta[pol_P[m]]["resname"] + str(prot_meta[pol_P[m]]["resseq"]),
                   prot_meta[pol_P[m]]["name"], float(dd[m])))
hb.sort(key=lambda h: h[3])
print(f"  N/O pairs within 3.5 A: {len(hb)}")
for h in hb[:12]:
    print(f"    {h[0]:5} -- {h[1]:9} {h[2]:4} {h[3]:.3f} A")

summary = {
    "box_length_A": float(box),
    "bond_rms_deviation_A": rms,
    "folate_extent_A": float(np.linalg.norm(good.max(0) - good.min(0))),
    "ligand_rmsd_A_raw": raw, "ligand_rmsd_A_kabsch": kab,
    "reported_rmsd_A": 4874.79, "overstatement_factor": 4874.79 / kab,
    "final_min_atom_distance_A": float(
        np.linalg.norm(fin_u[:, None, :] - prot[None, :, :], axis=2).min()),
    "final_contact_residues": sorted({prot_meta[k]["resname"] + str(prot_meta[k]["resseq"])
                                      for k in np.where(
        np.linalg.norm(fin_u[:, None, :] - prot[None, :, :], axis=2).min(0) < 4.0)[0]}),
    "final_hbonds_3_5A": len(hb),
}
(OUT / "md_unwrap.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                    encoding="utf-8")
print(f"\nwrote {OUT / 'md_unwrap.json'}")
