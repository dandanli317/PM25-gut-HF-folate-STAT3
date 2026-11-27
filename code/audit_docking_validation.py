#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
audit_docking_validation.py — redocking validation, complete picture.

The project reports "redocking validated, best RMSD = 1.155 A".  That is the
best RMSD across the ten poses, but the pose AutoDock Vina RANKS FIRST (best
score) has a much worse RMSD.  Reporting only the best value overstates how
reliably the scoring function ranks correct poses, which matters because the
biological conclusions rest on comparing Vina scores.

This script tabulates score vs RMSD for every pose and quantifies the
score-RMSD relationship.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
CORR = ROOT / "audit" / "corrected"

REPORT = WS / "redocking_validation" / "redocking_validation_report.txt"
if not REPORT.exists():
    REPORT = (WS / "PM25_HF_Project_Package_v3" / "02_Datasets" / "Molecular_Docking"
              / "redocking_validation_report.txt")
SCORES = WS / "redocking_validation" / "redocking_vina_scores.csv"
RMSDS = WS / "redocking_validation" / "redocking_rmsd_results.csv"

txt = REPORT.read_text(encoding="utf-8", errors="replace")
print("=" * 92)
print("1. raw validation report")
print("=" * 92)
print(txt.encode("ascii", "replace").decode("ascii")[:1400])

# parse "Mode N: -x.xx kcal/mol"
modes = {int(m.group(1)): float(m.group(2)) for m in
         re.finditer(r"Mode\s+(\d+):\s*(-?\d+\.\d+)", txt)}
pose_rmsd = {int(m.group(1)): float(m.group(2)) for m in
             re.finditer(r"Pose\s+(\d+):\s*RMSD\s*=\s*([\d.]+)", txt)}
print("\n" + "=" * 92)
print("2. score vs RMSD for every pose")
print("=" * 92)
rows = []
for p in sorted(set(pose_rmsd)):
    s = modes.get(p)
    r = pose_rmsd[p]
    verdict = "PASS" if r <= 2.0 else ("MARGINAL" if r <= 3.0 else "FAIL")
    rows.append({"pose": p, "score": s, "rmsd": r, "verdict": verdict})
print(f"  {'pose':>5}{'score (kcal/mol)':>18}{'RMSD (A)':>10}   verdict")
for r in rows:
    print(f"  {r['pose']:5d}{(r['score'] if r['score'] is not None else float('nan')):18.2f}"
          f"{r['rmsd']:10.3f}   {r['verdict']}")

scored = [r for r in rows if r["score"] is not None]
if scored:
    by_score = sorted(scored, key=lambda x: x["score"])        # most negative first
    by_rmsd = sorted(scored, key=lambda x: x["rmsd"])
    print(f"\n  Vina's top-ranked pose (most negative score): pose "
          f"{by_score[0]['pose']} at {by_score[0]['score']:.2f} kcal/mol, "
          f"RMSD {by_score[0]['rmsd']:.3f} A -> {by_score[0]['verdict']}")
    print(f"  Lowest-RMSD pose                            : pose "
          f"{by_rmsd[0]['pose']} at RMSD {by_rmsd[0]['rmsd']:.3f} A "
          f"(score {by_rmsd[0]['score']:.2f})")
    print(f"\n  top-1 pose correct (<=2 A)? {by_score[0]['rmsd'] <= 2.0}")
    n_top3_ok = sum(1 for r in by_score[:3] if r["rmsd"] <= 2.0)
    print(f"  of the top-3 ranked poses, {n_top3_ok}/3 are within 2 A")
    n_pass = sum(1 for r in scored if r["rmsd"] <= 2.0)
    print(f"  overall: {n_pass}/{len(scored)} poses within 2 A")

    s = np.array([r["score"] for r in scored])
    rr = np.array([r["rmsd"] for r in scored])
    if len(scored) > 2:
        rho, pval = stats.spearmanr(s, rr)
        print(f"\n  Spearman correlation between score and RMSD: rho = {rho:+.3f} "
              f"(p = {pval:.3f})")
        print("  A reliable scoring function should give a NEGATIVE correlation")
        print("  (better score -> lower RMSD).")

print("\n" + "=" * 92)
print("3. what should be reported")
print("=" * 92)
print("""  The validation is not invalid, but the summary is incomplete.  The honest
  statement is:

    "Redocking of rosiglitazone into PPARG (2PRG) reproduced the crystal pose
     with a best RMSD of 1.155 A; however, the pose Vina ranked first had an
     RMSD of 2.893 A, so the scoring function did not identify the correct pose
     as its top hit.  Docking scores should therefore be read as a coarse
     ranking, not as a reliable predictor of binding geometry."

  The project's own report already flags the top-scoring pose as "marginal"
  (Pose 1, 2.893 A) -- the issue is only that the manuscript quotes the best
  RMSD alone.""")

summary = {
    "poses": rows,
    "vina_top_pose": by_score[0] if scored else None,
    "lowest_rmsd_pose": by_rmsd[0] if scored else None,
    "top3_within_2A": n_top3_ok if scored else None,
    "n_within_2A": n_pass if scored else None,
    "n_poses": len(scored),
    "spearman_rho": float(rho) if scored and len(scored) > 2 else None,
    "spearman_p": float(pval) if scored and len(scored) > 2 else None,
}
(OUT / "docking_validation_audit.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'docking_validation_audit.json'}")

# corrected summary block for the manuscript
CORR.mkdir(parents=True, exist_ok=True)
(CORR / "redocking_validation_summary_corrected.txt").write_text(
    "Redocking validation (corrected summary)\n"
    "=======================================\n\n"
    "Receptor : PPARG ligand-binding domain (PDB 2PRG)\n"
    "Ligand   : rosiglitazone (co-crystallised)\n"
    "Protocol : AutoDock Vina, exhaustiveness 32, 20 A box\n\n"
    f"Poses within 2.0 A of the crystal pose : {n_pass}/{len(scored)}\n"
    f"Best RMSD                              : "
    f"{by_rmsd[0]['rmsd']:.3f} A (pose {by_rmsd[0]['pose']})\n"
    f"Vina top-ranked pose RMSD              : "
    f"{by_score[0]['rmsd']:.3f} A (pose {by_score[0]['pose']}, "
    f"{by_score[0]['score']:.2f} kcal/mol)\n"
    f"Top-3 ranked poses within 2.0 A         : {n_top3_ok}/3\n"
    f"Spearman(score, RMSD)                  : rho = {rho:+.3f} (p = {pval:.3f})\n\n"
    "Interpretation\n"
    "--------------\n"
    "The protocol reproduces the crystallographic binding mode, so the docking\n"
    "setup is sound.  However the pose with the best score is not the correct\n"
    "pose, and the score-RMSD correlation is weak.  Docking affinities should\n"
    "therefore be treated as a coarse ranking rather than as a quantitative\n"
    "predictor of binding geometry or affinity.\n",
    encoding="utf-8")
print(f"wrote {(CORR / 'redocking_validation_summary_corrected.txt').relative_to(ROOT)}")
