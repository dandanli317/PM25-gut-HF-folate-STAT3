#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
fix_enrichment_headers.py  (v2 — conservative)
==============================================
The six enrichment tables in `network_pharmacology_59gene/` ship with a header
row that has the same number of labels as data fields but is shifted by one
position: the leading `Rank` column has no label, so every heading names the
column to its left.

Evidence (KEGG first data row):
    field 0 = 1                          -> a rank,  but headed "Term"
    field 1 = "Lipid and atherosclerosis" -> the term
    field 2 = 1.036e-28                  -> a p-value
    field 4 = 3920.3                     -> an odds ratio
    field 5 = ['JUN', 'CXCL8', ...]      -> a gene list
    field 6 = 1.979e-26                  -> an adjusted p-value
    field 3 = 60.84                      -> a score in the 25-98 range

WHAT IS FIXED
  Columns whose content is unambiguous from the data itself are relabelled:
    field 0  Term              -> Rank
    field 1  Overlap           -> Term
    field 2  P_value           -> P_value           (already correct content)
    field 4  Odds_Ratio        -> Odds_Ratio        (already correct content)
    field 5  Combined_Score    -> Genes
    field 6  Genes             -> Adjusted_P_value

WHAT IS NOT FIXED
  Field 3 carries a score in the 25-98 range.  The project's other enrichment
  tables compute a different gene set (59 genes vs the whole consensus list), so
  no value can be matched to identify it, and its heading ("Adjusted_P_value")
  is provably wrong because the values are far above 1.  It is left labelled
  `Unlabelled_Score` and flagged in the audit report for the authors to name.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "workspace_split" / "network_pharmacology_59gene"
OUT = ROOT / "audit" / "corrected" / "enrichment"
OUT.mkdir(parents=True, exist_ok=True)
RES = ROOT / "audit" / "results"

# field index -> corrected heading, justified by the value's own type
CORRECT = {
    0: "Rank",
    1: "Term",
    2: "P_value",
    3: "Unlabelled_Score",     # unclear; see module docstring
    4: "Odds_Ratio",
    5: "Genes",
    6: "Adjusted_P_value",
}


def parse_tsv(path: Path):
    with path.open(encoding="utf-8-sig", errors="replace") as fh:
        return [r for r in csv.reader(fh, delimiter="\t")]


report = {}
print("=" * 100)
print("enrichment header correction (conservative)")
print("=" * 100)

for f in sorted(SRC.glob("*_enrichment.tsv")):
    rows = parse_tsv(f)
    if len(rows) < 2:
        print(f"\n{f.name}: no data rows -> skipped")
        report[f.name] = {"status": "no_data"}
        continue
    old_hdr = rows[0]
    data = [r for r in rows[1:] if any(c.strip() for c in r)]
    n = max(len(r) for r in data)
    new_hdr = [CORRECT.get(i, f"col{i}") for i in range(n)]

    print(f"\n{f.name}   ({len(data)} rows)")
    print(f"  old header: {old_hdr}")
    print(f"  new header: {new_hdr}")
    for i in range(n):
        old = old_hdr[i] if i < len(old_hdr) else "<missing>"
        if old != new_hdr[i]:
            sample = data[0][i] if i < len(data[0]) else ""
            print(f"    col {i}: '{old}'  ->  '{new_hdr[i]}'    e.g. {sample[:44]}")

    dest = OUT / f.name
    with dest.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(new_hdr)
        for r in data:
            w.writerow(list(r) + [""] * (n - len(r)))

    report[f.name] = {"old_header": old_hdr, "new_header": new_hdr,
                      "n_rows": len(data),
                      "corrected_file": str(dest.relative_to(ROOT))}

(RES / "enrichment_header_fix.json").write_text(
    json.dumps(report, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {RES / 'enrichment_header_fix.json'}")
print(f"corrected files in {OUT.relative_to(ROOT)}")
