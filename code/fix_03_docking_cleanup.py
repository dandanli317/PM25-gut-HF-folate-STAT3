#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_03_docking_cleanup.py
=========================
Clean the docking results table.

Problem
-------
`vina_docking_full_results.tsv` contains 72 receptor-ligand rows, of which 24
have `Best_Affinity_kcal_mol = 0.00` and `Total_Modes = 0`.  Those are failed
dockings for AHR (12 rows) and FOXO3 (12 rows) that were recorded as if 0.00 were
a score, and they are silently classified as "No" (not strong binding).  Any
downstream sort, rank, mean or threshold on the affinity column is contaminated.

Action
------
Emit a corrected table that:
  * removes the 24 failed rows from the scored set;
  * records them separately in an explicit `failed_dockings.tsv` with the reason;
  * adds an explicit `Docking_Status` column so a reader cannot mistake failure
    for a score;
  * preserves every original column and row order otherwise.
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
CORR = ROOT / "audit" / "corrected"
CORR.mkdir(parents=True, exist_ok=True)

SRC = WS / "vina_docking_full_results.tsv"
with SRC.open(encoding="utf-8", errors="replace") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    fields = rd.fieldnames
    rows = list(rd)

print(f"source: {SRC.name}")
print(f"  columns: {fields}")
print(f"  rows   : {len(rows)}")

# ---------------------------------------------------------------------------
failed, scored = [], []
for r in rows:
    aff = float(r["Best_Affinity_kcal_mol"])
    modes = int(r["Total_Modes"]) if r["Total_Modes"].strip() else 0
    top5 = (r["Top5_Modes"] or "").strip()
    if aff == 0.0 and modes == 0 and not top5:
        failed.append(r)
    else:
        scored.append(r)

print(f"\n  scored : {len(scored)}")
print(f"  failed : {len(failed)}  (affinity 0.00 AND 0 output modes AND no Top5 list)")
print(f"  failed receptors: {dict(Counter(r['Receptor'] for r in failed))}")
print(f"  failed ligands  : {dict(Counter(r['Ligand'] for r in failed))}")

# ---------------------------------------------------------------------------
# corrected table: explicit status column
# ---------------------------------------------------------------------------
out_fields = fields + ["Docking_Status"]
corr_path = CORR / "vina_docking_full_results.corrected.tsv"
with corr_path.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=out_fields, delimiter="\t")
    w.writeheader()
    for r in rows:
        r = dict(r)
        aff = float(r["Best_Affinity_kcal_mol"])
        modes = int(r["Total_Modes"]) if r["Total_Modes"].strip() else 0
        top5 = (r["Top5_Modes"] or "").strip()
        if aff == 0.0 and modes == 0 and not top5:
            r["Docking_Status"] = "FAILED_no_output_modes"
            r["Best_Affinity_kcal_mol"] = ""          # do not present 0.00 as a score
            r["Strong_Binding"] = "N/A"
        else:
            r["Docking_Status"] = "ok"
        w.writerow(r)
print(f"\n  wrote {corr_path.relative_to(ROOT)}  ({len(rows)} rows)")

# ---------------------------------------------------------------------------
# separate failure log
# ---------------------------------------------------------------------------
fail_path = CORR / "docking_failures.tsv"
with fail_path.open("w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Receptor", "Receptor_Description", "Ligand", "Ligand_Name",
                "Recorded_Affinity", "Total_Modes", "Failure_Reason"])
    seen = set()
    for r in failed:
        reason = ("AutoDock Vina returned no output modes; the recorded 0.00 is a "
                  "placeholder, not a binding affinity")
        w.writerow([r["Receptor"], r["Receptor_Description"], r["Ligand"],
                    r["Ligand_Name"], r["Best_Affinity_kcal_mol"], r["Total_Modes"],
                    reason])
        seen.add(r["Receptor"])
    # one summary row per receptor
print(f"  wrote {fail_path.relative_to(ROOT)}  ({len(failed)} rows)")

# ---------------------------------------------------------------------------
# scored-only table, ranked
# ---------------------------------------------------------------------------
rank_path = CORR / "docking_scored_ranked.tsv"
scored_sorted = sorted(scored, key=lambda r: float(r["Best_Affinity_kcal_mol"]))
with rank_path.open("w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["Rank", "Receptor", "Ligand", "Ligand_Name", "Ligand_Type",
                "Best_Affinity_kcal_mol", "Strong_Binding", "Total_Modes"])
    for i, r in enumerate(scored_sorted, 1):
        w.writerow([i, r["Receptor"], r["Ligand"], r["Ligand_Name"], r["Ligand_Type"],
                    r["Best_Affinity_kcal_mol"], r["Strong_Binding"], r["Total_Modes"]])
print(f"  wrote {rank_path.relative_to(ROOT)}  ({len(scored)} rows)")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("effect on the reported numbers")
print("=" * 88)
aff_all = np.array([float(r["Best_Affinity_kcal_mol"]) for r in rows])
aff_scored = np.array([float(r["Best_Affinity_kcal_mol"]) for r in scored])
n_strong_all = sum(1 for r in rows if r["Strong_Binding"].startswith("YES"))
n_strong_scored = sum(1 for r in scored if r["Strong_Binding"].startswith("YES"))
print(f"  rows                      : {len(rows)} -> {len(scored)}")
print(f"  mean affinity (all rows)  : {aff_all.mean():.3f} kcal/mol  (contaminated by 24 zeros)")
print(f"  mean affinity (scored)    : {aff_scored.mean():.3f} kcal/mol")
print(f"  'Strong_Binding = YES'    : {n_strong_all} -> {n_strong_scored}  (unchanged: the "
      f"failures were all labelled No)")
print(f"  receptors with any result : "
      f"{sorted({r['Receptor'] for r in scored})}")
print(f"  receptors with NO result  : {sorted({r['Receptor'] for r in failed})}")

# folate summary, the compound the manuscript discusses
fol = [r for r in scored if r["Ligand"] == "folate"]
print(f"\n  folate rows (scored): " + ", ".join(
    f"{r['Receptor']}={r['Best_Affinity_kcal_mol']}" for r in
    sorted(fol, key=lambda r: float(r["Best_Affinity_kcal_mol"]))))

summary = {
    "source_rows": len(rows),
    "scored_rows": len(scored),
    "failed_rows": len(failed),
    "failed_receptors": sorted({r["Receptor"] for r in failed}),
    "failed_ligands": sorted({r["Ligand"] for r in failed}),
    "mean_affinity_all_rows": float(aff_all.mean()),
    "mean_affinity_scored_only": float(aff_scored.mean()),
    "strong_binding_before": n_strong_all,
    "strong_binding_after": n_strong_scored,
    "outputs": [str(p.relative_to(ROOT)) for p in (corr_path, fail_path, rank_path)],
}
(OUT / "docking_cleanup.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                                          encoding="utf-8")
print(f"\nwrote {OUT / 'docking_cleanup.json'}")
