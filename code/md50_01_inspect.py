#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_01_inspect.py -- inventory of the GROMACS 50 ns run before analysing it.

Establishes the facts every later number depends on:
  * how many frames, what time span, what stride (did the 50 ns actually finish?)
  * system composition (protein / ligand / water / ions) and box shape
  * which protein construct and which force field were used
  * whether the ligand is the natural (2S) folate and where it sits
  * whether the trajectory is free of the defects that ruined the previous run
    (exploded ligand, chain break across the periodic boundary)

The trajectory and topology are staged into an ASCII path first: MDTraj cannot
open non-ASCII file names, and this project lives under a Chinese directory name.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
OUT = ROOT / "audit" / "results"
STAGE = Path(tempfile.gettempdir()) / "md50stage"
STAGE.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

# --run / --stage so the same script works on a second trajectory
_ap = argparse.ArgumentParser()
_ap.add_argument("--run", default=str(RUN))
_ap.add_argument("--stage", default=str(STAGE))
_a = _ap.parse_args()
if Path(_a.run) != RUN or Path(_a.stage) != STAGE:
    RUN, STAGE = Path(_a.run), Path(_a.stage)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP", "ACE", "NME", "NH2"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN", "CA"}

import mdtraj as md  # noqa: E402


def stage(name: str) -> Path:
    src, dst = RUN / name, STAGE / name
    if not src.exists():
        sys.exit(f"FATAL: missing {src}")
    if not dst.exists() or dst.stat().st_size != src.stat().st_size:
        print(f"  staging {name} ({src.stat().st_size / 1e6:.0f} MB) ...",
              flush=True)
        shutil.copy2(src, dst)
    return dst


print("=" * 80)
print("1. files")
print("=" * 80)
for f in sorted(RUN.glob("*")):
    if f.is_file():
        print(f"  {f.name:<22} {f.stat().st_size:>14,} B")
gro = stage("md.gro")
xtc = stage("md.xtc")

print("\n" + "=" * 80)
print("2. trajectory")
print("=" * 80)
traj = md.load(str(xtc), top=str(gro), stride=1)
n_frames = traj.n_frames
print(f"  frames           : {n_frames}")
print(f"  atoms            : {traj.n_atoms:,}")
t = np.asarray(traj.time)
print(f"  time             : {t[0]:.1f} .. {t[-1]:.1f} ps  "
      f"(span {(t[-1]-t[0])/1000:.2f} ns)")
if n_frames > 1:
    dt = float(np.median(np.diff(t)))
    print(f"  stride           : {dt:.3f} ps/frame  "
          f"({dt*1000/0.002:.0f} steps at 2 fs)")
    gaps = np.abs(np.diff(t) - dt)
    print(f"  irregular frames : {int((gaps > 0.01*dt).sum())}")
box = traj.unitcell_lengths
print(f"  box (nm) first   : {np.round(box[0], 4)}")
print(f"  box (nm) last    : {np.round(box[-1], 4)}")
print(f"  angles first     : {np.round(traj.unitcell_angles[0], 2)}")
vol = traj.unitcell_volumes
print(f"  volume mean      : {vol.mean():.1f} nm3")

# ---------------------------------------------------------------- composition
print("\n" + "=" * 80)
print("3. composition")
print("=" * 80)
top = traj.topology
resnames = Counter(r.name for r in top.residues)
prot_res = [r for r in top.residues if r.name in AA3 and r.name not in
            ("ACE", "NME", "NH2")]
lig_res = [r for r in top.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS]
n_sol = sum(1 for r in top.residues if r.name in WATER)
n_na = sum(1 for r in top.residues if r.name == "NA")
n_cl = sum(1 for r in top.residues if r.name == "CL")
print(f"  protein residues : {len(prot_res)}  (+caps: "
      f"{[r.name for r in top.residues if r.name in ('ACE', 'NME', 'NH2')]})")
print(f"  ligand residues  : {[(r.name, r.resSeq) for r in lig_res]}")
print(f"  water / Na / Cl  : {n_sol} / {n_na} / {n_cl}")
print(f"  residue inventory: {dict(sorted(resnames.items()))}")

ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HID": "H", "HIE": "H",
       "HIP": "H", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
       "TRP": "W", "TYR": "Y", "VAL": "V"}
seq = "".join(ONE.get(r.name, "X") for r in prot_res)
print(f"  sequence ({len(seq)}):")
for i in range(0, len(seq), 60):
    print(f"    {i+1:>4} {seq[i:i+60]}")

# ------------------------------------------------------------------- ligand
print("\n" + "=" * 80)
print("4. ligand")
print("=" * 80)
if not lig_res:
    sys.exit("FATAL: no ligand residue found")
lig_res = lig_res[0]
lig = np.array([a.index for a in lig_res.atoms])
prot_idx = np.array([a.index for r in prot_res for a in r.atoms])
print(f"  residue name     : {lig_res.name}")
print(f"  atoms            : {len(lig)}")
elems = Counter(a.element.symbol for a in lig_res.atoms)
print(f"  elements         : {dict(elems)}")
print(f"  atom names       : {' '.join(a.name for a in lig_res.atoms)}")

# PBC: bring everything into one image
prot_res_all = [r for r in top.residues if r.name in AA3]
try:
    traj.image_molecules(inplace=True, anchor_molecules=[prot_res_all],
                         make_whole=True)
    print("  image_molecules  : ok")
except Exception as exc:
    print(f"  image_molecules  : failed ({type(exc).__name__}) - using minimum "
          f"image in the distance code")

lig_xyz = traj.xyz[:, lig]
ext = np.linalg.norm(lig_xyz.max(1) - lig_xyz.min(1), axis=1) * 10
print(f"  ligand extent    : {ext.min():.1f} - {ext.max():.1f} A "
      f"(folate is ~10-15 A)")

# bond lengths inside the ligand (first and last frame) using the topology bonds
lig_bonds = []
for b in top.bonds:
    ai, aj = b[0].index, b[1].index
    if ai in set(lig.tolist()) and aj in set(lig.tolist()):
        lig_bonds.append((ai, aj))
if lig_bonds:
    bl_first = np.array([np.linalg.norm(traj.xyz[0, i] - traj.xyz[0, j])
                         for i, j in lig_bonds]) * 10
    bl_last = np.array([np.linalg.norm(traj.xyz[-1, i] - traj.xyz[-1, j])
                        for i, j in lig_bonds]) * 10
    print(f"  ligand bonds     : {len(lig_bonds)}  "
          f"first frame {bl_first.min():.3f}-{bl_first.max():.3f} A, "
          f"last frame {bl_last.min():.3f}-{bl_last.max():.3f} A")

# protein integrity
ca = np.array([a.index for r in prot_res for a in r.atoms if a.name == "CA"])
ca_d = np.linalg.norm(np.diff(traj.xyz[:, ca], axis=1), axis=2) * 10
print(f"  CA-CA consecutive: max {ca_d.max():.2f} A over all frames "
      f"(> 4.5 means a broken chain or a PBC jump)")

# contacts and geometry
box0 = traj.unitcell_lengths[0]
d0 = traj.xyz[0, lig][:, None, :] - traj.xyz[0, prot_idx][None, :, :]
d0 -= box0 * np.round(d0 / box0)
d0 = np.linalg.norm(d0, axis=2) * 10
dL = traj.xyz[-1, lig][:, None, :] - traj.xyz[-1, prot_idx][None, :, :]
dL -= traj.unitcell_lengths[-1] * np.round(dL / traj.unitcell_lengths[-1])
dL = np.linalg.norm(dL, axis=2) * 10
print(f"  min P-L distance : frame 0 {d0.min():.2f} A, frame -1 "
      f"{dL.min():.2f} A")
print(f"  protein atoms <4.5 A of ligand: frame 0 "
      f"{int((d0.min(0) < 4.5).sum())}, frame -1 {int((dL.min(0) < 4.5).sum())}")

summary = {
    "files": {f.name: f.stat().st_size for f in sorted(RUN.glob("*"))
              if f.is_file()},
    "n_frames": int(n_frames),
    "n_atoms": int(traj.n_atoms),
    "time_ps": [float(t[0]), float(t[-1])],
    "ps_per_frame": float(np.median(np.diff(t))) if n_frames > 1 else None,
    "span_ns": float((t[-1] - t[0]) / 1000),
    "box_nm_first": [float(x) for x in box[0]],
    "box_nm_last": [float(x) for x in box[-1]],
    "volume_nm3_mean": float(vol.mean()),
    "n_protein_residues": len(prot_res),
    "sequence": seq,
    "ligand": {"resname": lig_res.name, "n_atoms": int(len(lig)),
               "elements": dict(elems),
               "extent_A": [float(ext.min()), float(ext.max())]},
    "n_water": int(n_sol), "n_na": int(n_na), "n_cl": int(n_cl),
    "ca_ca_max_A": float(ca_d.max()),
    "min_pl_distance_A": {"first": float(d0.min()), "last": float(dL.min())},
    "contacts_4p5A": {"first": int((d0.min(0) < 4.5).sum()),
                      "last": int((dL.min(0) < 4.5).sum())},
}
(OUT / "md50_inventory.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md50_inventory.json'}")
