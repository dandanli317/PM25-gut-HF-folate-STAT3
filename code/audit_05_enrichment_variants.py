#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_05_enrichment_variants.py
===============================
Both submissions report an enrichment factor for the SAME 59-gene panel, and
they disagree:
    TAP : 6.55x,  p = 5.77e-32
    CT  : 14.12x, p = 1.43e-55
The CT manuscript's Methods additionally state that the tested set was
"PM2.5 ∩ gutMGene (n = 98)" -- but the shipped files give |PM2.5 ∩ gutMGene| = 202.

This script recomputes every plausible hypergeometric formulation so each
published number can be attributed or refuted.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
F = WS / "Cardiovascular_Toxicology_submission/datasets"


def load(p: Path) -> set[str]:
    return {l.strip() for l in p.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.strip() and not l.startswith("#")}


PM = load(F / "PM25_exposure_target_genes.txt")
GU = load(WS / "gutMGene_v2_human_causal_genes.txt")
HF = load(WS / "HF_DEGs_gene_list.txt")
TRIPLE = load(WS / "gutMGene_v2_triple_genes.txt")

print("=" * 92)
print("1. Ground truth from the shipped files")
print("=" * 92)
print(f"  |PM2.5|              = {len(PM):,}")
print(f"  |gutMGene|           = {len(GU):,}")
print(f"  |HF|                 = {len(HF):,}")
print(f"  |PM2.5 ∩ gutMGene|   = {len(PM & GU):,}    <-- CT Methods claim 98")
print(f"  |PM2.5 ∩ HF|         = {len(PM & HF):,}")
print(f"  |gutMGene ∩ HF|      = {len(GU & HF):,}")
print(f"  |PM2.5∩gut∩HF|       = {len(PM & GU & HF):,}")
print(f"  published panel      = {len(TRIPLE):,}")

K98 = len(PM & GU)
results = []


def hyp(label, N, K, n, observed, pub_fold=None, pub_p=None):
    if K >= N or n >= N:
        return
    exp = K * n / N
    fold = observed / exp
    p = stats.hypergeom.sf(observed - 1, N, K, n)
    results.append({"label": label, "N": N, "K": K, "n": n, "observed": observed,
                    "expected": exp, "fold": fold, "p": float(p),
                    "pub_fold": pub_fold, "pub_p": pub_p})
    tag = ""
    if pub_fold is not None:
        tag = f"   [published {pub_fold}x, p={pub_p:.2e}]"
    print(f"  {label:52} K={K:>6} n={n:>4} N={N:>6} -> E={exp:7.3f} "
          f"fold={fold:6.2f}x p={p:.3e}{tag}")


print("\n" + "=" * 92)
print("2. TAP formulation: gutMGene(214) x HF(853), observed 59")
print("=" * 92)
hyp("TAP  gut x HF, N=20000", 20000, 214, 853, 59, 6.55, 5.77e-32)
hyp("TAP  gut x HF, N=18934 (stated union)", 18934, 214, 853, 59, 6.55, 5.77e-32)
hyp("     gut x HF, N=18934, observed 59 (reported fold)", 18934, 214, 853, 59)

print("\n" + "=" * 92)
print("3. CT formulation: (PM2.5 ∩ gutMGene = 98) x HF(853), observed 59")
print("=" * 92)
hyp("CT   (PM^gut=98) x HF, N=20000", 20000, 98, 853, 59, 14.12, 1.43e-55)
hyp("CT   (PM^gut=98) x HF, N=18934", 18934, 98, 853, 59, 14.12, 1.43e-55)
print(f"     NOTE: the shipped files give |PM2.5 ∩ gutMGene| = {K98}, not 98.")
hyp(f"     (PM^gut={K98}) x HF, N=20000", 20000, K98, 853, 59)

print("\n" + "=" * 92)
print("4. Which (K, N) actually reproduces 14.12x / 1.43e-55?")
print("=" * 92)
best = None
for N in (18000, 18934, 20000, 22000, 25000):
    for K in range(50, 300):
        exp = K * 853 / N
        fold = 59 / exp
        if abs(fold - 14.12) < 0.05:
            p = stats.hypergeom.sf(58, N, K, 853)
            print(f"    K={K:>4} N={N:>6}: fold={fold:6.2f}x p={p:.3e}")
            if best is None or abs(np.log10(p) - np.log10(1.43e-55)) < abs(np.log10(best[3]) - np.log10(1.43e-55)):
                best = (N, K, fold, p)
if best:
    print(f"\n    closest to CT: N={best[0]}, K={best[1]} -> fold={best[2]:.2f}x, p={best[3]:.3e}")

print("\n" + "=" * 92)
print("5. The selection problem")
print("=" * 92)
print(f"""  The CT test conditions on PM2.5 ∩ gutMGene ({K98} genes) and then asks how
  many of those are HF genes. Because PM2.5 (18,865 genes) already contains
  {100*len(PM & GU)/len(GU):.1f}% of gutMGene, that intersection is essentially just gutMGene --
  so the 'triple' test is a two-set test dressed up with a pre-selection step.

  Pre-selecting the intersection RAISES the fold factor mechanically (the
  denominator shrinks from {214*853/20000:.2f} to {98*853/20000:.2f}) without adding any
  independent evidence. That is why CT reports 14.12x where TAP reports 6.55x
  for the identical 59 genes.

  The statistically correct statement is the UNCONDITIONAL one: 59 of the 214
  gutMGene genes are HF consensus genes.""")

exp = 214 * 853 / 20000
print(f"\n  defensible: gutMGene(214) x HF(853), N=20,000 -> E={exp:.2f}, "
      f"fold={59/exp:.2f}x, p={stats.hypergeom.sf(58, 20000, 214, 853):.3e}")
print(f"  and PM2.5 contributes nothing: |gut∩HF| = {len(GU & HF)} = |PM∩gut∩HF| = {len(PM & GU & HF)}")

(OUT / "enrichment_variants.json").write_text(
    json.dumps({"ground_truth": {"pm25": len(PM), "gut": len(GU), "hf": len(HF),
                                 "pm_gut": len(PM & GU), "pm_hf": len(PM & HF),
                                 "gut_hf": len(GU & HF), "triple": len(PM & GU & HF)},
                "variants": results, "ct_best_fit": best},
               ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'enrichment_variants.json'}")
