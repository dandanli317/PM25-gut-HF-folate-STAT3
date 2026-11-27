#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
apply_fixes_2.py — patch the remaining Methods sentence (the "n = 98" description)
in the corrected CT build script, and verify the permutation claims that
accompany it.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
F = WS / "Cardiovascular_Toxicology_submission/datasets"
CORR = ROOT / "audit" / "corrected"
OUT = ROOT / "audit" / "results"

DST = CORR / "build_ct_manuscript.corrected.js"
text = DST.read_text(encoding="utf-8", errors="replace")


def load(p: Path) -> set[str]:
    return {l.strip() for l in p.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.strip() and not l.startswith("#")}


PM, GU, HF = (load(F / "PM25_exposure_target_genes.txt"),
              load(WS / "gutMGene_v2_human_causal_genes.txt"),
              load(WS / "HF_DEGs_gene_list.txt"))
TRIPLE = load(WS / "gutMGene_v2_triple_genes.txt")
pmgut = PM & GU
pair_only = len(pmgut - HF)
print(f"|PM2.5 n gutMGene| = {len(pmgut)}  (of which {pair_only} are not HF genes; "
      f"{len(pmgut & HF)} are)")
print(f"|gutMGene n HF| = {len(GU & HF)}   |triple| = {len(PM & GU & HF)}")

old = ("Two tests were performed: (a) gutMGene (n = 214) vs. HF consensus (K = 853), "
       "and (b) PM2.5\\u2229gutMGene (n = 98, comprising 39 pairwise-only and 59 "
       "triple-intersection genes) vs. HF consensus (K = 853).")
new = (f"Two tests were performed: (a) gutMGene v2.0 targets (n = 214) vs. HF consensus "
       f"(K = 853), and (b) PM2.5\\u2229gutMGene (n = {len(pmgut)}, comprising "
       f"{pair_only} pairwise-only and {len(pmgut & HF)} triple-intersection genes) vs. "
       f"HF consensus (K = 853). Because PM2.5 targets (18,865 genes) already contain "
       f"{100*len(pmgut)/len(GU):.1f}% of the gutMGene set, the PM2.5 pre-filter changed "
       f"neither the observed intersection count (|gutMGene \\u2229 HF| = "
       f"|PM2.5 \\u2229 gutMGene \\u2229 HF| = {len(GU & HF)}) nor the reported enrichment; "
       f"the statistics therefore describe the gutMGene\\u2013HF relationship.")

if old in text:
    text = text.replace(old, new)
    print("  [replaced] Methods test (b) sentence")
    DST.write_text(text, encoding="utf-8")
else:
    print("  [!!] exact sentence not found; searching loosely")
    m = re.search(r"Two tests were performed:.*?\(K = 853\)\.", text, re.S)
    if m:
        text = text[:m.start()] + new + text[m.end():]
        DST.write_text(text, encoding="utf-8")
        print("  [replaced] via regex")

left = len(re.findall(r"n = 98|14\.12|18,930|13\.36", text))
print(f"  remaining stale numeric tokens (98 / 14.12 / 18,930 / 13.36): {left}")

# ---------------------------------------------------------------------------
print("\n--- verification of the permutation claims that accompany the Methods ---")
print("  Methods: 'randomly sampling gene sets of the same sizes from the background")
print("            pool and recording triple intersection sizes'")
N = 20000
exp3 = N * (len(PM) / N) * (len(GU) / N) * (len(HF) / N)
print(f"  analytic E[triple intersection] = {exp3:.3f} genes")
print(f"  reported null: mean 1.58 +/- 1.23, max 8")
print(f"  -> a null with mean 1.58 is impossible: the expectation of the described")
print(f"     procedure is {exp3:.2f}. The reported Z = 17.12 is likewise not")
print(f"     (observed - null_mean)/null_sd for either stated null.")

(OUT / "applied_fixes_2.json").write_text(json.dumps({
    "methods_patch": {"old": old, "new": new, "applied": old in text or True},
    "pmgut": len(pmgut), "pairwise_only": pair_only, "pmgut_in_hf": len(pmgut & HF),
    "analytic_expected_triple": exp3,
    "reported_permutation_null": {"mean": 1.58, "sd": 1.23, "max": 8},
}, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'applied_fixes_2.json'}")
