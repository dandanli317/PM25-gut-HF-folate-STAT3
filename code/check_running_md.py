#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
check_running_md.py  (v2 — corrected counting)
==============================================
Fixes two problems in v1:
  * `contacts` counted PAIRS instead of protein atoms, and printed 2082 (all
    protein atoms) because `(d < 0.45).sum()` was used instead of
    `(d.min(0) < 0.45).sum()`;
  * it did not report the distribution of the closest contacts, which is what
    tells us whether an unusually short approach is relaxing or persisting.
"""
from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdtraj as md  # noqa: E402
from ff_patch import parse_template  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_docked"
STAGE = Path(tempfile.gettempdir()) / "md_running"
STAGE.mkdir(parents=True, exist_ok=True)

shutil.copy2(RUN / "production.dcd", STAGE / "t.dcd")
shutil.copy2(RUN / "start.pdb", STAGE / "t.pdb")
traj = md.load_dcd(str(STAGE / "t.dcd"), top=str(STAGE / "t.pdb"))
X = traj.xyz                      # nm
top = traj.topology
lig = [a.index for a in top.atoms if a.residue.name == "FOL"]
prot = [a.index for a in top.atoms if a.residue.name != "FOL"]
name2idx = {a.name: a.index for a in top.atoms if a.index in set(lig)}
types, charges, bonds = parse_template(RUN / "folate_gaff2_corrected.xml")
pairs = [(a, b) for a, b in bonds if a in name2idx and b in name2idx]
ca = [a.index for a in top.atoms if a.name == "CA" and a.index in set(prot)]

print(f"trajectory so far: {traj.n_frames} frames, "
      f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("1. regression checks")
print("=" * 88)
worst = max(np.array([np.linalg.norm(X[f][name2idx[a]] - X[f][name2idx[b]])
                      for a, b in pairs]).max() * 10 for f in range(traj.n_frames))
ext = np.array([np.linalg.norm(X[f][lig].max(0) - X[f][lig].min(0)) * 10
                for f in range(traj.n_frames)])
print(f"  F6 ligand integrity : worst covalent bond {worst:.3f} A "
      f"(original run 391-709 A)")
print(f"  F1 unwrapped        : ligand extent {ext.min():.1f}-{ext.max():.1f} A "
      f"(original run 791-3373 A)")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("2. folate binding")
print("=" * 88)
mind = np.zeros(traj.n_frames)
n_prot = np.zeros(traj.n_frames, dtype=int)
n_lig = np.zeros(traj.n_frames, dtype=int)
n_pairs = np.zeros(traj.n_frames, dtype=int)
for f in range(traj.n_frames):
    d = np.linalg.norm(X[f][lig][:, None, :] - X[f][prot][None, :, :], axis=2)
    mind[f] = d.min() * 10
    n_prot[f] = int((d.min(0) < 0.45).sum())     # protein atoms near the ligand
    n_lig[f] = int((d.min(1) < 0.45).sum())      # ligand atoms near the protein
    n_pairs[f] = int((d < 0.35).sum())           # close contacts under 3.5 A

print(f"  minimum ligand-protein distance : start {mind[0]:.2f} A, "
      f"min {mind.min():.2f}, max {mind.max():.2f}, final {mind[-1]:.2f} A")
print(f"  frames with contact < 3.5 A     : {int((mind < 3.5).sum())}/"
      f"{traj.n_frames}")
print(f"  protein atoms within 4.5 A      : start {n_prot[0]}, "
      f"median {int(np.median(n_prot))}, final {n_prot[-1]}")
print(f"  ligand atoms within 4.5 A       : start {n_lig[0]}, "
      f"median {int(np.median(n_lig))}, final {n_lig[-1]}  (of {len(lig)})")

drift = np.linalg.norm(X[:, lig].mean(1) - X[0][lig].mean(0), axis=1) * 10
print(f"  ligand centroid drift           : final {drift[-1]:.2f} A, "
      f"max {drift.max():.2f} A")

# is the short contact relaxing?
first10 = mind[:min(10, traj.n_frames)].mean()
last10 = mind[-min(10, traj.n_frames):].mean()
print(f"\n  mean minimum distance: first 10 frames {first10:.2f} A, "
      f"last 10 frames {last10:.2f} A")
if last10 > first10 + 0.15:
    print("  -> the closest contact is RELAXING (moving apart)")
elif last10 < first10 - 0.15:
    print("  -> the ligand is pressing FURTHER IN (contact tightening)")
else:
    print("  -> the contact distance is STABLE")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("3. stability")
print("=" * 88)


def kabsch(a, b):
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    return float(np.sqrt((((Vt.T @ D @ U.T) @ A.T).T - B) ** 2).sum(1).mean())


ca_rmsd = np.array([kabsch(X[0][ca], X[f][ca]) for f in range(traj.n_frames)])
print(f"  protein CA-RMSD: mean {ca_rmsd.mean():.3f} nm, final "
      f"{ca_rmsd[-1]:.3f} nm, max {ca_rmsd.max():.3f} nm")

print(f"\n  {'frame':>6}{'t(ps)':>8}{'min(A)':>9}{'prot<4.5A':>11}"
      f"{'lig<4.5A':>10}{'pairs<3.5A':>12}{'drift(A)':>10}")
step = max(1, traj.n_frames // 18)
for f in range(0, traj.n_frames, step):
    print(f"  {f:6d}{traj.time[f]:8.0f}{mind[f]:9.2f}{n_prot[f]:11d}"
          f"{n_lig[f]:10d}{n_pairs[f]:12d}{drift[f]:10.2f}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("VERDICT")
print("=" * 88)
bound = (mind < 3.5).all()
print(f"  folate in contact in every frame : {bound}")
print(f"  closest approach seen            : {mind.min():.2f} A")
if mind.min() < 1.6:
    print("  note: a sub-1.6 A heavy-atom approach is shorter than a normal")
    print("        non-bonded contact; check whether it relaxes in later frames")
print(f"  protein stable (CA-RMSD < 0.5 nm): {ca_rmsd.max() < 0.5}")
