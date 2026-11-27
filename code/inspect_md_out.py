#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
inspect_md_out.py — characterise the delivered MD run in MD/md_out.

The log shows an explicit-solvent system (density ~1.02 g/mL, potential energy
-384000 kJ/mol) running 2.6 M steps at 2 fs = 5.2 ns.  This script identifies the
topology, the ligand, and the trajectory size so the right observables can be
chosen for figures.
"""
from __future__ import annotations

import shutil
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)
STAGE = Path(tempfile.gettempdir()) / "md_out_stage"
STAGE.mkdir(parents=True, exist_ok=True)

import mdtraj as md  # noqa: E402

# ---- stage to an ASCII path (MDTraj cannot open non-ASCII) ----------------
for name in ("trajectory.dcd", "final.pdb"):
    shutil.copy2(SRC / name, STAGE / name)
print(f"staged {SRC}")

print("\n" + "=" * 88)
print("1. topology from final.pdb")
print("=" * 88)
top_txt = (STAGE / "final.pdb").read_text(errors="replace")
res = Counter()
for line in top_txt.splitlines():
    if line.startswith(("ATOM", "HETATM")):
        res[line[17:20].strip()] += 1
print(f"  residue types: {len(res)}")
for r, n in res.most_common(25):
    print(f"    {r:6} {n:7d} atoms")
n_atoms = sum(res.values())
print(f"  total atoms: {n_atoms:,}")

# ---- load the trajectory --------------------------------------------------
print("\n" + "=" * 88)
print("2. trajectory")
print("=" * 88)
traj = md.load_dcd(str(STAGE / "trajectory.dcd"), top=str(STAGE / "final.pdb"))
print(f"  frames : {traj.n_frames}")
print(f"  atoms  : {traj.n_atoms:,}")
print(f"  time   : {traj.time[0]:.0f} - {traj.time[-1]:.0f} ps "
      f"({(traj.time[-1]-traj.time[0])/1000:.2f} ns)")
dt = np.diff(traj.time)
print(f"  frame spacing: {np.unique(np.round(dt, 3))[:5]} ps")
print(f"  unit cell: {'present' if traj.unitcell_lengths is not None else 'ABSENT'}")
if traj.unitcell_lengths is not None:
    print(f"    box lengths (nm): {traj.unitcell_lengths[0].round(3)}")

# ---- identify ligand and protein -----------------------------------------
top = traj.topology
counts = Counter(r.name for r in top.residues)
print("\n" + "=" * 88)
print("3. composition")
print("=" * 88)
for r, n in counts.most_common(20):
    print(f"  {r:6} {n:6d} residues")

lig_names = [r for r in counts if r.upper() in
             ("FOL", "FOLATE", "LIG", "UNK", "MOL")]
prot_std = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
            "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
            "ACE", "NME", "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN"}
prot_res = [r for r in counts if r in prot_std]
water = [r for r in counts if r.upper() in ("HOH", "WAT", "TIP3", "SOL", "H2O")]
ions = [r for r in counts if r.upper() in ("NA", "CL", "K", "MG", "ZN", "CA", "NA+", "CL-")]
print(f"\n  protein residues : {sum(counts[r] for r in prot_res)}")
print(f"  ligand candidates: {[(r, counts[r]) for r in lig_names]}")
print(f"  water residues   : {sum(counts[r] for r in water)}")
print(f"  ions             : {[(r, counts[r]) for r in ions]}")

# ---- write a compact inventory -------------------------------------------
inv = {
    "source": str(SRC),
    "n_frames": int(traj.n_frames),
    "n_atoms": int(traj.n_atoms),
    "time_ps": [float(traj.time[0]), float(traj.time[-1])],
    "frame_spacing_ps": float(np.median(dt)),
    "has_unitcell": traj.unitcell_lengths is not None,
    "composition_top": dict(counts.most_common(30)),
    "protein_residue_types": prot_res,
    "ligand_candidates": lig_names,
    "water_types": water,
    "ion_types": ions,
}
import json
(OUT / "md_out_inventory.json").write_text(
    json.dumps(inv, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md_out_inventory.json'}")
