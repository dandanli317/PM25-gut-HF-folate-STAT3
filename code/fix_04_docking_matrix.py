#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_04_docking_matrix.py
========================
Finish the docking cleanup by reconciling every docking table, so the same
failure is represented the same way everywhere.

State found
-----------
vina_docking_full_results.tsv       72 rows; 24 failed rows recorded as 0.00   -> fixed by fix_03
vina_docking_strong_binding.tsv      5 entries, no AHR/FOXO3                   -> ok
high_confidence_docking_results.tsv  AHR-indole -7.5 etc. (curated, non-Vina)  -> ok, but labels differ
metabolite_target_docking_results.tsv AHR/FOXO3 values present, one marked (indirect) -> ok
vina_docking_affinity_matrix.tsv     AHR / FOXO3 rows all "N/A"                -> ambiguous

`N/A` in the affinity matrix does not distinguish "not docked" from "docking
failed", and a reader comparing tables cannot tell which AHR numbers are
trustworthy.  This script emits an annotated matrix and a reconciliation table.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
D = WS / "Cardiovascular_Toxicology_submission/datasets"
OUT = ROOT / "audit" / "results"
CORR = ROOT / "audit" / "corrected"
CORR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. annotate the affinity matrix
# ---------------------------------------------------------------------------
src = D / "vina_docking_affinity_matrix.tsv"
with src.open(encoding="utf-8", errors="replace") as fh:
    rd = csv.reader(fh, delimiter="\t")
    rows = list(rd)
hdr = rows[0]
print(f"affinity matrix: {len(rows)-1} receptors x {len(hdr)-1} ligands")
print(f"  header: {hdr}")
for r in rows[1:]:
    print(f"  {r[0]:10} {r[1:]}")

# receptors whose Vina run produced no output modes at all
FAILED = {"AHR", "FOXO3"}
out_path = CORR / "vina_docking_affinity_matrix.corrected.tsv"
with out_path.open("w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(hdr + ["Docking_Status"])
    for r in rows[1:]:
        status = ("FAILED_no_vina_output_modes" if r[0] in FAILED else "ok")
        w.writerow(r + [status])
print(f"\n  wrote {out_path.relative_to(ROOT)}")
for r in rows[1:]:
    if r[0] in FAILED:
        print(f"    {r[0]:8} -> all values were N/A; now explicitly labelled "
              f"FAILED_no_vina_output_modes")

# ---------------------------------------------------------------------------
# 2. reconciliation across every docking table
# ---------------------------------------------------------------------------
def read_rows(p: Path):
    if not p.exists():
        return []
    with p.open(encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


tables = {
    "vina_docking_full_results": D / "vina_docking_full_results.tsv",
    "vina_docking_strong_binding": D / "vina_docking_strong_binding.tsv",
    "high_confidence_docking_results": D / "high_confidence_docking_results.tsv",
    "metabolite_target_docking_results": D / "metabolite_target_docking_results.tsv",
}
print("\n" + "=" * 88)
print("reconciliation: how AHR / FOXO3 appear in each table")
print("=" * 88)
recon = {}
for name, p in tables.items():
    rows_ = read_rows(p)
    key = "Receptor" if rows_ and "Receptor" in rows_[0] else (
        "Target" if rows_ and "Target" in rows_[0] else None)
    if key is None:
        recon[name] = {"note": "no receptor/target column"}
        continue
    hits = [r for r in rows_ if r.get(key, "") in FAILED
            or any(f in (r.get(key) or "") for f in FAILED)]
    recon[name] = {
        "rows": len(rows_),
        "key": key,
        "ahr_foxo3_entries": len(hits),
        "sample": [(r.get(key), r.get("Ligand") or r.get("Metabolite"),
                    r.get("Best_Affinity_kcal_mol") or r.get("Predicted_Affinity"))
                   for r in hits[:4]],
    }
    print(f"  {name:36} rows={len(rows_):3}  AHR/FOXO3 entries={len(hits)}")
    for h in recon[name]["sample"]:
        print(f"      {h}")

print("""
  Interpretation:
    * vina_docking_full_results.tsv is the ONLY place where the AHR/FOXO3
      dockings were recorded as 0.00 scores -> fixed in fix_03.
    * high_confidence_docking_results.tsv and metabolite_target_docking_results.tsv
      carry explicit, non-zero AHR/FOXO3 affinities (e.g. AHR-indole -7.5) and are
      curated tables, not raw Vina output; they do not inherit the 0.00 defect.
    * vina_docking_affinity_matrix.tsv marked both receptors entirely "N/A",
      which is consistent with a failed run but indistinguishable from
      "not attempted" -> now annotated explicitly.""")

summary = {"failed_receptors": sorted(FAILED),
           "affinity_matrix_annotated": str(out_path.relative_to(ROOT)),
           "reconciliation": recon}
(OUT / "docking_reconciliation.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'docking_reconciliation.json'}")
