#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_columns.py — determine what each column of the 7-column enrichment files
actually contains, by comparing values against the standard 11-column layout
that the same project uses elsewhere.

Standard layout (network_pharmacology/all_KEGG_enrichment.tsv):
  Gene_set  Term  Overlap("22/46")  P-value  Adjusted P-value
  Old P-value  Old Adjusted P-value  Odds Ratio  Combined Score  Genes  GeneCount
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"

bad = WS / "network_pharmacology_59gene" / "KEGG_enrichment.tsv"
good = WS / "network_pharmacology" / "all_KEGG_enrichment.tsv"


def rows(p):
    with p.open(encoding="utf-8-sig", errors="replace") as fh:
        return [r for r in csv.reader(fh, delimiter="\t")]


print("=" * 96)
print("A. the 7-column file (network_pharmacology_59gene)")
print("=" * 96)
b = rows(bad)
h, d = b[0], b[1]
print(f"  header ({len(h)}): {h}")
print(f"  row 0  ({len(d)} fields):")
for i, v in enumerate(d):
    label = h[i] if i < len(h) else "<no header>"
    print(f"    field {i}  heading '{label:18}' value = {v[:70]}")

print("\n" + "=" * 96)
print("B. the standard 11-column file (network_pharmacology)")
print("=" * 96)
g = rows(good)
gh, gd = g[0], g[1]
print(f"  header ({len(gh)}): {gh}")
print(f"  row 0:")
for i, v in enumerate(gd):
    print(f"    field {i}  '{gh[i]:22}' value = {v[:60]}")

print("\n" + "=" * 96)
print("C. matching the same KEGG term across both files")
print("=" * 96)
term = "Lipid and atherosclerosis"
print(f"  term: {term}")
print("  7-col file:")
for i, v in enumerate(d):
    print(f"    field {i}: {v[:80]}")
print("  11-col file (same term):")
for r in g[1:]:
    if r[1] == term:
        for i, v in enumerate(r):
            print(f"    field {i} '{gh[i]:22}': {v[:70]}")
        break

print("""
  Interpretation rule: whichever field of the 7-column file carries the SAME
  value as the standard file identifies that column unambiguously.  Fields with
  no counterpart (e.g. enrichment score) are then identified by elimination.""")
