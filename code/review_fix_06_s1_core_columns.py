#!/usr/bin/env python -X utf8
"""review_fix_06_s1_core_columns.py -- bring S1 into line with the corrected model.

review_fix_04 rewrote the STRING degree and Hub columns of Supplementary
Table S1 from the edge list (no values changed, because the shipped degrees
were already correct; the only discrepancy was COL18A1, which is a network
node but not a panel gene).  S1 still carries the OLD meta-analysis FDR, the
old core membership and the old "criteria met" strings, so this script
rewrites those four columns from audit/results/review_fix_meta.json.
"""
from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S1 = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S1_59genes.csv"
META = ROOT / "audit" / "results" / "review_fix_meta.json"
HUB_MIN = 37


def main() -> None:
    meta = json.loads(META.read_text(encoding="utf-8"))
    per = meta["per_gene"]
    core = set(meta["models"]["correct_dl_C"]["core"])

    rows = list(csv.DictReader(open(S1, encoding="utf-8-sig")))
    fields = list(rows[0].keys())

    old_core = {r["Gene"].strip().upper() for r in rows if r["In core"].strip() == "yes"}
    changed_fdr = 0
    for r in rows:
        g = r["Gene"].strip().upper()
        if g not in per:
            continue
        p = per[g]
        if r["meta FDR"].strip() != f"{p['fdr']:.4g}":
            changed_fdr += 1
        r["meta FDR"] = f"{p['fdr']:.4g}"
        r["meta theta (log2)"] = f"{p['theta']:+.3f}"
        r["cohorts (k)"] = str(p["k"])
        in_core = g in core
        r["In core"] = "yes" if in_core else ""
        hub = int(r["STRING degree"]) >= HUB_MIN
        crit = ["(i)"] if p["fdr"] < 0.05 else []
        if hub:
            crit.append("(ii)")
        if p["pmids"] >= 3:
            crit.append("(iii)")
        r["criteria met"] = " + ".join(crit)

    with open(S1, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    new_core = {r["Gene"].strip().upper() for r in rows if r["In core"] == "yes"}
    print(f"core before: {len(old_core)} -> after: {len(new_core)}")
    print(f"  removed: {sorted(old_core - new_core)}")
    print(f"  added  : {sorted(new_core - old_core)}")
    print(f"rows whose FDR string changed: {changed_fdr}")
    print(f"core: {sorted(new_core)}")


if __name__ == "__main__":
    main()
