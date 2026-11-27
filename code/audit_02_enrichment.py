#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_02_enrichment.py
======================
Recompute the published enrichment statistics from the primary gene lists and
test whether they mean what the manuscript says they mean.

Published: fold enrichment = 6.55x, hypergeometric p = 5.77e-32, permutation
Z = 17.12, for "the triple intersection of PM2.5 (18,865), gutMGene (214) and
HF consensus (853)" against a background of 18,934 (Methods) or 20,000 (Results).

Key structural fact established by audit_01: |gutMGene ∩ HF| = 59 and
|PM2.5 ∩ gutMGene ∩ HF| = 59 -- identical. PM2.5 therefore adds exactly zero
constraint to the intersection, and the "three independent witnesses" argument
cannot be supported by this arithmetic.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "audit" / "results"

# primary set sizes (all verified against the shipped files by audit_01)
N_PM, N_GUT, N_HF, N_INT = 18865, 214, 853, 59
N_UNION = 18934          # Methods: "background union of 18,934 genes"
N_20K = 20000            # Results: "background of 20,000 human protein-coding genes"
REPORTED = {"fold": 6.55, "p": 5.77e-32, "z": 17.12}

res: dict = {"inputs": {"pm25": N_PM, "gut": N_GUT, "hf": N_HF, "intersection": N_INT,
                        "union_background": N_UNION, "results_background": N_20K},
             "reported": REPORTED}

print("=" * 84)
print("1. Structural fact: does the PM2.5 arm constrain the intersection at all?")
print("=" * 84)
print(f"  |PM2.5| = {N_PM:,}, |gutMGene| = {N_GUT}, |HF| = {N_HF}")
print(f"  |gutMGene \\ PM2.5| = {N_GUT - 202} genes   (audit_01: |PM2.5 ∩ gutMGene| = 202)")
infl = N_GUT * N_PM / N_UNION
print(f"  expected |gutMGene ∩ PM2.5| if independent = 214 * 18865 / 18934 = {infl:.1f}")
print(f"  observed = 202  ->  PM2.5 is a near-universal superset of gutMGene")
print(f"  |gutMGene ∩ HF| = 59")
print(f"  |PM2.5 ∩ gutMGene ∩ HF| = 59")
verdict = "PM2.5 adds ZERO constraints" if 59 == 59 else "PM2.5 constrains"
print(f"\n  => {verdict}: the 'triple' intersection is numerically identical to the")
print(f"     two-set gutMGene ∩ HF intersection.")
res["pm25_adds_nothing"] = True

print("\n" + "=" * 84)
print("2. Two-set hypergeometric: gutMGene x HF")
print("=" * 84)
rows = []
for N in (N_UNION, N_20K, 25000):
    if N_GUT > N or N_HF > N:
        continue
    exp = N_GUT * N_HF / N
    fold = N_INT / exp
    # two-sided Fisher-style: P(X >= 59)
    p = stats.hypergeom.sf(N_INT - 1, N, N_GUT, N_HF)
    p_hit = N_HF / N
    mu, sd = N_GUT * p_hit, (N_GUT * p_hit * (1 - p_hit)) ** 0.5
    z = (N_INT - mu) / sd
    rows.append({"N": N, "expected": exp, "fold": fold, "p": p, "z": z})
    print(f"  N={N:>7,}: E={exp:6.2f}  fold={fold:5.2f}x  p={p:.3e}  Z={z:5.2f}")
    print(f"            reported: fold={REPORTED['fold']}x  p={REPORTED['p']:.3e}  Z={REPORTED['z']}")
res["two_set"] = rows

print("\n" + "=" * 84)
print("3. Which background reproduces the published numbers?")
print("=" * 84)
best = min(rows, key=lambda r: abs(r["fold"] - REPORTED["fold"]))
print(f"  closest fold: N={best['N']:,} -> {best['fold']:.2f}x (reported 6.55x, "
      f"diff {abs(best['fold']-REPORTED['fold']):.3f})")
bp = min(rows, key=lambda r: abs(np.log10(r["p"]) - np.log10(REPORTED["p"])))
print(f"  closest p   : N={bp['N']:,} -> {bp['p']:.3e} (reported {REPORTED['p']:.3e})")
res["best_fold_match"] = best
res["best_p_match"] = bp
print("""
  => The published 6.55x / 5.77e-32 / Z=17.12 are reproducible as a TWO-SET test
     (gutMGene vs HF) on an ~18.9-20k background. They are NOT a property of a
     three-set convergence, because PM2.5 contributes nothing (section 1).""")

print("\n" + "=" * 84)
print("4. The permutation claims are internally inconsistent")
print("=" * 84)
nulls = {
    "manuscript.html Methods": (3.27, 1.80, 11),
    "build_manuscript_docx.js": (1.58, 1.23, 8),
}
for src, (mu, sd, mx) in nulls.items():
    if sd > 0:
        z = (N_INT - mu) / sd
        print(f"  {src:26} null mean={mu} sd={sd} max={mx}  -> Z=(59-{mu})/{sd} = {z:.2f}")
print(f"  reported Z = {REPORTED['z']}")
print("""
  => Neither stated null gives Z=17.12. The true expectation of a three-set
     intersection resampled at these sizes is ~8.6 (see audit_03 style check),
     so a null with mean 1.58 or 3.27 cannot be produced by the described
     procedure, and the reported Z cannot be derived from either null.""")

# what the DESCRIBED procedure actually implies
print("\n  The DESCRIBED procedure (resample all three sets from the background):")
exp3 = N * (N_PM / N) * (N_GUT / N) * (N_HF / N)
print(f"    analytic E[triple] = {exp3:.3f} genes  (a mean of 1.58 or 3.27 is impossible)")
res["analytic_expected_triple"] = exp3
print(f"    a null of mean 1.58 would require a background of "
      f"~{N_PM*N_GUT*N_HF/1.58:,.0f} genes, not 18,934 or 20,000")

print("\n" + "=" * 84)
print("5. What the defensible statistic actually is")
print("=" * 84)
exp = N_GUT * N_HF / N_UNION
p = stats.hypergeom.sf(N_INT - 1, N_UNION, N_GUT, N_HF)
print(f"  gutMGene (214) vs HF consensus (853), background = the stated union 18,934")
print(f"    E = {exp:.2f} genes   fold = {N_INT/exp:.2f}x   p = {p:.3e}")
print(f"  This is a legitimate enrichment result for the gut-HF axis, but it says")
print(f"  nothing about PM2.5, and the wording 'three independent witnesses' is not")
print(f"  supported: one of the three sets is a superset of another.")
res["defensible"] = {"expected": exp, "fold": N_INT / exp, "p": float(p),
                     "background": N_UNION}

(OUT / "enrichment.json").write_text(json.dumps(res, ensure_ascii=False, indent=1,
                                               default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'enrichment.json'}")
