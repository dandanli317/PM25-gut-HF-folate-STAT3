#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_26_polar_contacts.py -- reproduce the remote group's "polar contact" table.

The remote analysis (STAT3_GROMACS/analysis/Manuscript_Methods_Results_EN.docx,
their Table 4) defines a polar contact purely geometrically:

    any protein N/O atom within 3.5 A of any ligand N/O atom

with no donor/acceptor assignment and no hydrogen involved.  That is a much
looser criterion than the Baker-Hubbard hydrogen bond of md50_02/md50_23, and it
is why their per-atom occupancies are larger and include contacts that are not
hydrogen bonds.

This script applies *their* criterion over *their* window (0-50 ns, every 50 ps,
1001 frames) so that the two analyses can be compared directly: if the two
pipelines agree under the same definition, then the differences in the published
tables are a definition effect and not a data problem.

output
  audit/results/polar_contacts<tag>.csv     every (ligand atom, protein atom) pair
  audit/results/polar_contacts<tag>_top.md  the 15 most occupied pairs

usage
  python -X utf8 audit/scripts/md50_26_polar_contacts.py \
      --stage <ascii tmp with md.gro md.xtc> --tag 2S
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}

ap = argparse.ArgumentParser()
ap.add_argument("--stage", required=True)
ap.add_argument("--tag", default="2S")
ap.add_argument("--window", type=float, nargs=2, default=[0.0, 50.0])
ap.add_argument("--stride-ps", type=float, default=50.0)
ap.add_argument("--cutoff", type=float, default=3.5)
ap.add_argument("--top", type=int, default=15)
args = ap.parse_args()

import mdtraj as md  # noqa: E402

STAGE = Path(args.stage)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"
ref = md.load(str(gro))
top0 = ref.topology
lig_res = [r for r in top0.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS][0]
LIG = lig_res.name
keep = np.array([a.index for r in top0.residues if r.name in AA3
                 for a in r.atoms] + [a.index for a in lig_res.atoms])

stride = max(1, int(round(args.stride_ps / 10.0)))
chunks = []
for c in md.iterload(str(xtc), top=str(gro), chunk=250, stride=stride,
                     atom_indices=keep):
    chunks.append(c)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
traj.image_molecules(
    inplace=True,
    anchor_molecules=[[r for r in traj.topology.residues if r.name in AA3]],
    make_whole=True)
top = traj.topology

prot = np.array([a.index for r in top.residues if r.name in AA3 for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == LIG for a in r.atoms])
# ligand naming, same convention as the rest of the audit
lig_name, cnt = {}, Counter()
for i in lig:
    e = top.atom(i).element.symbol
    cnt[e] += 1
    lig_name[i] = f"{e}{cnt[e]}"

# N/O atoms only, exactly as the remote criterion
pNO = np.array([i for i in prot if top.atom(i).element.symbol in ("N", "O")])
lNO = np.array([i for i in lig if top.atom(i).element.symbol in ("N", "O")])
print(f"  protein N/O {len(pNO)}, ligand N/O {len(lNO)}")
print(f"  ligand atoms: " + ", ".join(f"{k + 1}:{lig_name[i]}"
                                     for k, i in enumerate(lig)
                                     if i in set(lNO.tolist())))

time_ns = np.asarray(traj.time, float) / 1000.0
sel = np.where((time_ns >= args.window[0]) & (time_ns <= args.window[1]))[0]
counts = Counter()
for f in sel:
    x = traj.xyz[f]
    d = np.linalg.norm(x[pNO][:, None, :] - x[lNO][None, :, :], axis=2) * 10.0
    pi, li = np.nonzero(d <= args.cutoff)
    for a, b in zip(pi, li):
        counts[(int(lNO[b]), int(pNO[a]))] += 1

n = len(sel)
rows = []
for (li, pi), c in counts.most_common():
    pa = top.atom(pi)
    rows.append({"ligand_atom": lig_name[li],
                 "ligand_atom_index0": int(np.where(lig == li)[0][0]),
                 "protein_residue": f"{pa.residue.name}{pa.residue.resSeq}",
                 "protein_atom": pa.name,
                 "frames": c,
                 "occupancy_pct": round(100.0 * c / n, 1)})
out_csv = RES / f"polar_contacts{('_' + args.tag) if args.tag else ''}.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"\n  {n} frames, {len(rows)} distinct N/O pairs within "
      f"{args.cutoff} A")
print(f"  wrote {out_csv}")
print(f"\n  {'ligand':>7s}{'idx':>4s}  {'protein':10s}{'atom':>5s}{'occ %':>8s}")
for r in rows[:args.top]:
    print(f"  {r['ligand_atom']:>7s}{r['ligand_atom_index0']:>4d}  "
          f"{r['protein_residue']:10s}{r['protein_atom']:>5s}"
          f"{r['occupancy_pct']:7.1f}%")

lines = [f"# Polar contacts (N/O-N/O <= {args.cutoff} A), "
         f"{args.window[0]:.0f}-{args.window[1]:.0f} ns, {n} frames", "",
         "Criterion of the remote analysis (their Table 4): any protein N/O "
         "within 3.5 A of any ligand N/O; no donor/acceptor assignment.", "",
         "| ligand atom | index (0-based) | protein residue | protein atom | "
         "frames | occupancy (%) |", "|---|---|---|---|---|---|"]
for r in rows[:args.top]:
    lines.append(f"| {r['ligand_atom']} | {r['ligand_atom_index0']} | "
                 f"{r['protein_residue']} | {r['protein_atom']} | "
                 f"{r['frames']} | {r['occupancy_pct']} |")
p = RES / f"polar_contacts{('_' + args.tag) if args.tag else ''}_top.md"
p.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"  wrote {p}")
