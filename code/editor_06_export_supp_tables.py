#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_06_export_supp_tables.py -- write Supplementary Table S1.

The manuscript now says: "The remaining 46 panel genes are in Supplementary Table
S1 with the same per-gene evidence."  This script produces that table (all 59
genes, core flagged) from audit/results/core_subset_derivation.json, as Markdown
and CSV, so the claim is backed by a file.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
d = json.loads((RES / "core_subset_derivation.json").read_text(encoding="utf-8"))
core = {r["gene"] for r in d["core"]}
genes = sorted(d["all_genes"],
               key=lambda r: (-r["n_criteria"], -r["degree"], r["gene"]))

head = ["Gene", "In core", "STRING degree", "Hub", "meta FDR",
        "meta theta (log2)", "cohorts (k)", "gutMGene records",
        "distinct metabolites", "criteria met"]
rows = []
for r in genes:
    met = " + ".join(x for x, ok in (("(i)", r["crit_i"]), ("(ii)", r["crit_ii"]),
                                     ("(iii)", r["crit_iii"])) if ok) or "none"
    fdr = r["meta_fdr"]
    rows.append({
        "Gene": r["gene"],
        "In core": "yes" if r["gene"] in core else "",
        "STRING degree": r["degree"],
        "Hub": "yes" if r["crit_ii"] else "",
        "meta FDR": f"{fdr:.3e}" if isinstance(fdr, float) else "n/a",
        "meta theta (log2)": (f"{r['meta_theta']:+.3f}"
                              if isinstance(r["meta_theta"], float) else "n/a"),
        "cohorts (k)": r["meta_k"] or "n/a",
        "gutMGene records": r["gut_records"],
        "distinct metabolites": r["gut_metabolites"],
        "criteria met": met,
    })

out_csv = RES / "Supplementary_Table_S1_59genes.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=head)
    w.writeheader()
    w.writerows(rows)

md = ["# Supplementary Table S1. All 59 panel genes with per-gene evidence", "",
      "The 13 genes of the actionable core (Table 2 of the main text) are flagged "
      "in the second column. Criteria: (i) replicated across the three cohorts "
      "(BH-FDR < 0.05, DerSimonian–Laird random-effects meta-analysis of the "
      "per-gene limma statistics); (ii) network hub (STRING degree ≥ 37); "
      "(iii) ≥ 3 independent gutMGene v2.0 metabolite→gene records. The core is "
      "defined as (i) ∩ (iii); (ii) is annotation only.", "",
      "| " + " | ".join(head) + " |",
      "|" + "---|" * len(head)]
for r in rows:
    md.append("| " + " | ".join(str(r[h]) for h in head) + " |")
md += ["", f"n = {len(rows)} genes; core = {len(core)}; "
           f"replicated (i) = {sum(1 for r in genes if r['crit_i'])}; "
           f"hubs (ii) = {sum(1 for r in genes if r['crit_ii'])}; "
           f"≥3 records (iii) = {sum(1 for r in genes if r['crit_iii'])}; "
           f"all three = {sum(1 for r in genes if r['n_criteria'] == 3)}."]
out_md = RES / "Supplementary_Table_S1_59genes.md"
out_md.write_text("\n".join(md) + "\n", encoding="utf-8")
print(f"  wrote {out_csv}")
print(f"  wrote {out_md}")
print(f"  {len(rows)} genes, {len(core)} in the core")
