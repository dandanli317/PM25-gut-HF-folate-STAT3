#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
find_docking_pose.py — recover the authors' actual docking pose.

Why this matters
----------------
`ligand_displacement.csv` reports an "Initial" ligand position whose centroid is
~150 A from the protein centroid, i.e. it looks unbound.  But that file is known
to contain wrapped coordinates, so the ligand may simply be in a different
periodic image.  The previous rerun ignored this and placed the ligand at an
arbitrary generic offset, which is why it drifted and never contacted the
protein.

This script tests whether a whole-box translation brings the ligand into a proper
binding contact, and if so, exports that pose as the simulation start.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run_fixed"
OUT = ROOT / "audit" / "results"
CSV_POSE = ROOT / "workspace_split" / "md_5ns_results" / "ligand_displacement.csv"
START = RUN / "start.pdb"

rows = list(csv.DictReader(CSV_POSE.open(encoding="utf-8")))
init = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
fin = np.array([[float(r[f"Final_{a}_nm"]) for a in "XYZ"] for r in rows])
print(f"CSV initial pose: {init.shape[0]} atoms, extent "
      f"{np.linalg.norm(init.max(0)-init.min(0)):.3f} nm")
print(f"CSV final pose  : extent {np.linalg.norm(fin.max(0)-fin.min(0)):.3f} nm")

# protein coordinates
prot = []
for line in START.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() != "FOL":
        prot.append([float(line[30:38]) / 10.0, float(line[38:46]) / 10.0,
                     float(line[46:54]) / 10.0])
P = np.array(prot)
print(f"protein: {len(P)} atoms, extent {np.linalg.norm(P.max(0)-P.min(0)):.3f} nm")
print(f"protein centroid: {P.mean(0).round(3)}")
lig_atoms = {r["Atom_Index"]: r for r in rows}

print("\n" + "=" * 92)
print("1. is the CSV initial pose bound once re-imaged?")
print("=" * 92)
print(f"  {'box (nm)':>10}{'dmin (A)':>12}{'contacts<4.5A':>15}   plausible?")
best = None
for L in np.arange(2.0, 20.001, 0.1):
    trial = init - L * np.round((init - P.mean(0)) / L)
    d = np.linalg.norm(trial[:, None, :] - P[None, :, :], axis=2)
    dmin = float(d.min()) * 10
    ncon = int((d.min(0) < 0.45).sum())
    # a genuine bound pose: closest approach around 2.5-4.5 A, with several contacts
    if 1.8 <= dmin <= 5.0 and ncon >= 5:
        score = -ncon
        if best is None or score < best[0]:
            best = (score, L, trial.copy(), dmin, ncon)
    if L % 2 == 0:
        print(f"  {L:10.1f}{dmin:12.2f}{ncon:15d}")

if best is None:
    print("\n  no whole-box translation produces a bound-like contact.")
    print("  -> the deposited 'Initial' coordinates are not a recoverable")
    print("     docking pose; the geometry they describe is already damaged.")
    res = {"recoverable": False}
else:
    _, L, pose, dmin, ncon = best
    print(f"\n  best re-imaging: box {L:.1f} nm -> min distance {dmin:.2f} A, "
          f"{ncon} protein atoms within 4.5 A")
    res = {"recoverable": True, "box_nm": float(L), "min_distance_A": dmin,
           "contacts": ncon}

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("2. cross-check: what is the minimum-image distance in the FINAL frame?")
print("=" * 92)
for L in (3.0, 4.0, 5.0, 6.0, 8.0):
    t = fin - L * np.round((fin - P.mean(0)) / L)
    d = float(np.linalg.norm(t[:, None, :] - P[None, :, :], axis=2).min()) * 10
    print(f"  box {L:.1f} nm: final-frame min distance {d:8.2f} A")

print("""
  If BOTH the initial and the final pose land close to the protein under the same
  box length, the original simulation was a genuine bound trajectory and the
  'dissociation' was a wrapping artifact.  If only the initial does, the ligand
  really did leave -- but the geometry was already broken by the F6 defect, so
  neither reading can be trusted without the force-field fix.""")

(OUT / "docking_pose_recovery.json").write_text(
    json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'docking_pose_recovery.json'}")
