#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
rerun_limma.py
==============
Faithful re-execution of the project's own limma pipeline.

It copies ``run_limma_analysis.py`` VERBATIM (importing it as a module after
rewriting only the two hard-coded container paths), so the empirical Bayes
implementation, the hard-coded probe map and the group assignment are exactly
the project's own.  We then:

  1. run it on the shipped GSE76701 matrix and compare with the shipped
     GSE76701_59gene_validation.json;
  2. re-run the same eBayes code on the CORRECTED probe map (from the CT
     submission, verified against the GPL570 annotation) to quantify how much
     the 8 mis-mapped probes changed the published results;
  3. quantify the eBayes prior-estimation issue: the prior is fitted on ~59
     panel genes instead of the whole array.

Outputs -> audit/results/rerun_limma.json
"""
from __future__ import annotations

import gzip
import importlib.util
import json
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
REF = ROOT / "audit" / "ref"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

SRC = WS / "Cardiovascular_Toxicology_submission/scripts/limma/run_limma_analysis.py"
MATRIX = WS / "geo_data/GSE76701_matrix.txt.gz"
SHIPPED = WS / "geo_data/GSE76701_expression.json"

# ---------------------------------------------------------------------------
# Load the project's own module with its container paths redirected
# ---------------------------------------------------------------------------
code = SRC.read_text(encoding="utf-8", errors="replace")
code = code.replace("/data/user/work/GSE76701_matrix.txt.gz", str(MATRIX).replace("\\", "/"))
code = code.replace("/data/user/work/GSE76701_limma_results.json",
                    str(OUT / "rerun_GSE76701_limma_results.json").replace("\\", "/"))
mod_path = OUT / "_project_limma_verbatim.py"
mod_path.write_text(code, encoding="utf-8")

spec = importlib.util.spec_from_file_location("project_limma", mod_path)
project = importlib.util.module_from_spec(spec)
print("importing the project's limma module verbatim (paths redirected only)...")
spec.loader.exec_module(project)

print("\n" + "=" * 100)
print("STEP 1 — reproduce the project's own GSE76701 result")
print("=" * 100)
out = project.analyze_gse76701()
rerun = out["results"]

shipped = json.loads(SHIPPED.read_text(encoding="utf-8"))
shipped_res = shipped.get("results", shipped)

print(f"\n  project script reports: n_detected={out['n_genes_detected']}, "
      f"n_significant={out['n_significant']}, n_fdr={out['n_fdr_significant']}, "
      f"n_trend={out['n_trend']}")
print(f"  prior df (d0) = {out['prior_df']:.3f}   prior variance = {out['prior_variance']:.6f}")
print(f"  residual df = {out['residual_df']}   moderated df = {out['moderated_df']:.3f}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 100)
print("STEP 2 — compare the re-run against the file the project actually shipped")
print("=" * 100)
common = sorted(set(rerun) & set(shipped_res))
print(f"  genes in re-run: {len(rerun)}   genes in shipped JSON: {len(shipped_res)}")
print(f"{'gene':9}{'rerun log2FC':>14}{'shipped log2FC':>16}{'rerun p':>12}{'shipped p':>12}")
agree = 0
for g in common[:20]:
    a, b = rerun[g], shipped_res[g]
    same = abs(a["log2FC"] - b.get("log2FC", 1e9)) < 1e-6
    agree += same
    print(f"{g:9}{a['log2FC']:14.4f}{b.get('log2FC', float('nan')):16.4f}"
          f"{a['p_value']:12.4e}{b.get('p_value', float('nan')):12.4e}"
          + ("" if same else "   <- differs"))
print(f"  log2FC identical for {agree}/{min(len(common), 20)} shown rows")

# ---------------------------------------------------------------------------
print("\n" + "=" * 100)
print("STEP 3 — effect of correcting the 8 mis-mapped probes")
print("=" * 100)
# corrected map = CT submission probes (verified 58/58 against GPL570)
import csv
ct_map: dict[str, str] = {}
with (WS / "Cardiovascular_Toxicology_submission/datasets/GSE76701_59gene_validation.tsv"
      ).open(encoding="utf-8") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        ct_map[row["Gene"]] = row["Probe"]

geo = project.parse_geo_matrix(str(MATRIX))
fixed_matrix = {g: geo["expr_data"][pr] for g, pr in ct_map.items()
                if pr in geo["expr_data"]}
groups = ["NF"] * 4 + ["HF"] * 4
res_fixed, summ_fixed = project.empirical_bayes_moderated_ttest(
    fixed_matrix, groups, list(ct_map))
print(f"\n  corrected map: {summ_fixed['n_tested']} genes tested, "
      f"{summ_fixed['n_nominal_sig']} nominal, {summ_fixed['n_fdr_sig']} FDR, "
      f"{summ_fixed['n_trend']} trend")

BAD = {"BLVRB": "LTBP1", "FOXP3": "CARTPT", "HDAC5": "CAMK2G", "HDAC7": "WTIP",
       "HDAC8": "MS4A7", "MGAT3": "MGAT4A", "NOX1": "TRIM52", "DEFB4A": "DEFB4B"}
print(f"\n  {'gene':9}{'TAP p':>12}{'TAP log2FC':>12}{'corrected p':>13}"
      f"{'corrected log2FC':>18}   actual gene measured by TAP")
delta = []
for g, measured in BAD.items():
    if g in rerun and g in res_fixed:
        a, b = rerun[g], res_fixed[g]
        print(f"  {g:9}{a['p_value']:12.4e}{a['log2FC']:12.4f}"
              f"{b['p_value']:13.4e}{b['log2FC']:18.4f}   {measured}")
        delta.append({"gene": g, "tap_p": a["p_value"], "tap_log2FC": a["log2FC"],
                      "fixed_p": b["p_value"], "fixed_log2FC": b["log2FC"],
                      "actually_measured": measured})

# ---------------------------------------------------------------------------
print("\n" + "=" * 100)
print("STEP 4 — the eBayes prior is fitted on the panel, not the array")
print("=" * 100)
# variance of the panel genes vs variance of the whole array
all_probes = list(geo["expr_data"])
allv = []
for pr in all_probes:
    v = np.array(geo["expr_data"][pr], dtype=float)
    a, b = v[:4], v[4:]
    s2 = (np.sum((a - a.mean()) ** 2) + np.sum((b - b.mean()) ** 2)) / 6
    if np.isfinite(s2) and s2 > 0:
        allv.append(s2)
allv = np.array(allv)
panelv = np.array([rerun[g]["s2_g"] for g in rerun], dtype=float)
print(f"  panel genes          : n={len(panelv)}, median s2={np.median(panelv):.6f}")
print(f"  whole array (54,675) : n={len(allv):,}, median s2={np.median(allv):.6f}")
print(f"  ratio of medians     : {np.median(panelv)/np.median(allv):.2f}x")
print(f"  prior variance used  : {out['prior_variance']:.6f}  (= median of the PANEL)")
print(f"  prior variance if fitted on the array: {np.median(allv):.6f}")
print("""
  limma's eBayes borrows strength ACROSS GENES: d0 and s0^2 are estimated from
  all genes on the array (~20,000), giving a well-determined prior. Fitting them
  on 59 pre-selected genes makes the prior itself high-variance and biased toward
  the panel, which is exactly the situation empirical Bayes is meant to avoid.""")

(OUT / "rerun_limma.json").write_text(json.dumps({
    "project_summary": {k: v for k, v in out.items() if k != "results"},
    "mis_mapped_effect": delta,
    "prior": {"panel_median_s2": float(np.median(panelv)),
              "array_median_s2": float(np.median(allv)),
              "d0": out["prior_df"], "s0_sq": out["prior_variance"]},
    "corrected_summary": summ_fixed,
}, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'rerun_limma.json'}")
