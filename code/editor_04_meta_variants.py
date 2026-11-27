#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_04_meta_variants.py -- can the manuscript's "27 nominal / 23 FDR" be reproduced?

The earlier draft states: "Under the primary random-effects model, the combined
meta-analytic effect was nominally significant (p < 0.05) for 27 of 59 genes
(45.8%), with 23 surviving BH FDR correction."

The shipped files allow the meta-analysis to be recomputed from the per-gene
limma statistics.  This script tries the plausible variants and reports which
one, if any, reproduces 27/23.  If none does, the manuscript's numbers are not
reproducible from its own data and the recomputed values must be used.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission" / "datasets"
WS = ROOT / "workspace_split"

panel = [x.strip().upper() for x in
         (WS / "gutMGene_v2_triple_genes.txt").read_text(encoding="utf-8").splitlines()
         if x.strip()]

files = {"GSE57338": "GSE57338_59gene_validation.json",
         "GSE76701": "GSE76701_59gene_validation.json",
         "GSE21610": "GSE21610_59gene_LVAD_validation.json"}
data = {}
for name, fn in files.items():
    d = json.loads((D / fn).read_text(encoding="utf-8"))
    rows = {}
    for g, r in d["results"].items():
        if r.get("log2FC") is None or r.get("t_statistic") in (None, 0):
            continue
        rows[g.upper()] = r
    data[name] = rows

# alternative GSE21610 contrasts, if present
alt = json.loads((D / files["GSE21610"]).read_text(encoding="utf-8"))
add = alt.get("additional_comparisons", {})
print(f"  GSE21610 additional comparisons: {list(add)}")


def bh(p):
    n = len(p)
    o = np.argsort(p)
    out = np.ones(n)
    prev = 1.0
    for r in range(n - 1, -1, -1):
        i = o[r]
        prev = min(prev, p[i] * n / (r + 1))
        out[i] = prev
    return out.tolist()


def se_from_t(r):
    lfc, t = float(r["log2FC"]), float(r["t_statistic"])
    return abs(lfc / t) if lfc != 0 else None


def meta(coh, se_mode="t"):
    out = {}
    for g in panel:
        est, se = [], []
        for name in coh:
            r = data[name].get(g)
            if not r:
                continue
            s = se_from_t(r)
            if s is None or not np.isfinite(s) or s <= 0:
                continue
            est.append(float(r["log2FC"]))
            se.append(s)
        if len(est) < 2:
            out[g] = None
            continue
        est, se = np.array(est), np.array(se)
        w = 1 / se ** 2
        tf = (w * est).sum() / w.sum()
        Q = float((w * (est - tf) ** 2).sum())
        k = len(est)
        # DerSimonian-Laird variance: tau2 = (Q - (k-1)) / C with
        # C = sum(w) - sum(w**2)/sum(w).  Using w.sum() instead of C understates
        # tau2 and turns the random-effects model into a near fixed-effect one.
        c_term = float(w.sum() - (w ** 2).sum() / w.sum())
        tau2 = max(0.0, (Q - (k - 1)) / c_term) if c_term > 0 else 0.0
        wr = 1 / (se ** 2 + tau2)
        tr = float((wr * est).sum() / wr.sum())
        sr = float(math.sqrt(1 / wr.sum()))
        out[g] = {"p_random": float(2 * stats.norm.sf(abs(tr / sr))),
                  "p_fixed": float(2 * stats.norm.sf(
                      abs(tf / math.sqrt(1 / w.sum())))),
                  "k": k}
    return out


print("\n  variant                                                      nominal  FDR")
best = []
for label, coh in (
        ("A all three cohorts", ["GSE57338", "GSE76701", "GSE21610"]),
        ("B GSE57338+GSE21610", ["GSE57338", "GSE21610"]),
        ("C GSE57338 only", ["GSE57338"]),
        ("D GSE57338+GSE76701", ["GSE57338", "GSE76701"])):
    if len(coh) < 2:
        continue
    m = meta(coh)
    genes = [g for g in panel if m[g]]
    p = [m[g]["p_random"] for g in genes]
    fd = bh(p)
    nom = sum(1 for x in p if x < 0.05)
    sig = sum(1 for x in fd if x < 0.05)
    print(f"  {label:55s} {nom:4d}   {sig:4d}")
    best.append((label, nom, sig))
    # also fixed-effect p
    pf = [m[g]["p_fixed"] for g in genes]
    fdf = bh(pf)
    print(f"  {'   ... fixed-effect p instead of random':52s} "
          f"{sum(1 for x in pf if x < 0.05):4d}   "
          f"{sum(1 for x in fdf if x < 0.05):4d}")

print("\n  manuscript: 27 nominal, 23 FDR")
print("  reproduced:", any(26 <= n <= 28 and 22 <= s <= 24 for _, n, s in best))
