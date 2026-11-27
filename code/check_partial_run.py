#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
check_partial_run.py — validate the 46 frames already produced.

This answers two questions at once:
  1. Did the F6 ligand fix work?  (are the folate bonds still intact after 45 ps
     of dynamics, where the ORIGINAL run had already flung two hydrogens to
     385-708 A)
  2. Is the trajectory written unwrapped?  (F1 fix)
"""
from __future__ import annotations

import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdtraj as md  # noqa: E402
from ff_patch import parse_template  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_fixed"
FOLATE_XML = RUN / "folate_gaff2_corrected.xml"
STAGE = Path(tempfile.gettempdir()) / "chk_verify"
STAGE.mkdir(parents=True, exist_ok=True)

shutil.copy2(RUN / "production.dcd", STAGE / "t.dcd")
shutil.copy2(RUN / "start.pdb", STAGE / "t.pdb")
traj = md.load_dcd(str(STAGE / "t.dcd"), top=str(STAGE / "t.pdb"))
X = traj.xyz
print(f"partial trajectory: {traj.n_frames} frames x {traj.n_atoms} atoms, "
      f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps")
print(f"unit cell in DCD: {traj.unitcell_lengths is not None}")

top = traj.topology
lig = [a.index for a in top.atoms if a.residue.name == "FOL"]
prot = [a.index for a in top.atoms if a.residue.name != "FOL"]
name2idx = {a.name: a.index for a in top.atoms if a.index in set(lig)}
print(f"ligand {len(lig)} atoms, protein {len(prot)} atoms")

types, charges, bonds = parse_template(FOLATE_XML)
pairs = [(a, b) for a, b in bonds if a in name2idx and b in name2idx]
print(f"folate bond table: {len(pairs)} bonds\n")

print("=" * 88)
print("1. ligand covalent bonds per frame  (F6 fix verification)")
print("=" * 88)
print(f"  {'frame':>6}{'t (ps)':>9}{'min (A)':>10}{'median':>10}{'max':>10}"
      f"{'bonds>2A':>10}")
worst = 0.0
for f in range(traj.n_frames):
    d = np.array([np.linalg.norm(X[f][name2idx[a]] - X[f][name2idx[b]])
                  for a, b in pairs]) * 10
    worst = max(worst, d.max())
    if f % 3 == 0 or f == traj.n_frames - 1:
        print(f"  {f:6d}{traj.time[f]:9.0f}{d.min():10.3f}{np.median(d):10.3f}"
              f"{d.max():10.3f}{int((d > 2.0).sum()):10d}")
dlast = np.array([np.linalg.norm(X[-1][name2idx[a]] - X[-1][name2idx[b]])
                  for a, b in pairs]) * 10
print(f"\n  worst bond over the whole run: {worst:.3f} A")
print(f"  final frame: max {dlast.max():.3f} A, "
      f"{int((dlast > 2.0).sum())}/{len(dlast)} bonds > 2 A")
print("  ORIGINAL run at this point: two O-H bonds already at 391 and 709 A.")

print("\n" + "=" * 88)
print("2. is the trajectory unwrapped?  (F1 fix)")
print("=" * 88)
prot_ext = np.array([np.linalg.norm(X[f][prot].max(0) - X[f][prot].min(0)) * 10
                     for f in range(traj.n_frames)])
lig_ext = np.array([np.linalg.norm(X[f][lig].max(0) - X[f][lig].min(0)) * 10
                    for f in range(traj.n_frames)])
print(f"  protein extent over frames: {prot_ext.min():.1f} - {prot_ext.max():.1f} A")
print(f"  ligand  extent over frames: {lig_ext.min():.2f} - {lig_ext.max():.2f} A")
print(f"  (a real folate is ~10-15 A; a wrapped ligand spans hundreds of A)")
print(f"  ORIGINAL run: ligand extent 791-3373 A.")

print("\n" + "=" * 88)
print("3. ligand-protein contact")
print("=" * 88)
mind = np.array([np.linalg.norm(
    X[f][lig][:, None, :] - X[f][prot][None, :, :], axis=2).min()
    for f in range(traj.n_frames)]) * 10
print(f"  minimum ligand-protein distance: {mind.min():.2f} - {mind.max():.2f} A")
print(f"  H-bond-capable contact (<3.5 A) in "
      f"{int((mind < 3.5).sum())}/{traj.n_frames} frames")

# centre-of-mass drift: is the ligand staying put?
lig_com = X[:, lig].mean(1)
drift = np.linalg.norm(lig_com - lig_com[0], axis=1) * 10
print(f"  ligand centroid drift from frame 0: final {drift[-1]:.2f} A, "
      f"max {drift.max():.2f} A")

print("\n" + "=" * 88)
print("VERDICT")
print("=" * 88)
ok_bonds = worst < 2.0
ok_unwrapped = lig_ext.max() < 30
print(f"  F6 ligand fix  : {'WORKING' if ok_bonds else 'FAILED'} "
      f"(worst bond {worst:.2f} A)")
print(f"  F1 unwrap fix  : {'WORKING' if ok_unwrapped else 'FAILED'} "
      f"(max ligand extent {lig_ext.max():.1f} A)")
if ok_bonds and ok_unwrapped:
    print("\n  Both fixes behave correctly over the frames computed so far.")
