#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
fix_01_enrichment.py
====================
Establish the correct, reproducible enrichment statement for the CT baseline and
locate the provenance of the CT manuscript's "PM2.5 n gutMGene (n = 98)".

CT manuscript states (Methods L212 / Results L290):
    |PM2.5 n gutMGene| = 98, comprising 39 pairwise-only and 59 triple-intersection
    E[k] = (98 * 853)/20000 = 4.18  ->  fold = 59/4.18 = 14.12x, p = 1.43e-55
    sensitivity: union background N = 18,930 -> 13.36x, p = 3.37e-54

The shipped files give |PM2.5 n gutMGene| = 202. This script determines which
number the data supports and what the correct unconditional statistic is.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
F = WS / "Cardiovascular_Toxicology_submission/datasets"
OUT = ROOT / "audit" / "results"


def load(p: Path) -> set[str]:
    return {l.strip().upper() for l in p.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.strip() and not l.startswith("#")}


PM = load(F / "PM25_exposure_target_genes.txt")
GU = load(WS / "gutMGene_v2_human_causal_genes.txt")
HF = load(WS / "HF_DEGs_gene_list.txt")
TRIPLE = load(WS / "gutMGene_v2_triple_genes.txt")

print("=" * 96)
print("1. Ground truth")
print("=" * 96)
print(f"  |PM2.5|                    = {len(PM):,}")
print(f"  |gutMGene|                 = {len(GU):,}")
print(f"  |HF|                       = {len(HF):,}")
print(f"  |PM2.5 n gutMGene|         = {len(PM & GU):,}")
print(f"  |gutMGene n HF|            = {len(GU & HF):,}")
print(f"  |PM2.5 n gutMGene n HF|    = {len(PM & GU & HF):,}")
print(f"  in gutMGene but not PM2.5  = {sorted(GU - PM)}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 96)
print("2. Can 'PM2.5 n gutMGene = 98' be reproduced from the shipped data at all?")
print("=" * 96)
pmgut = PM & GU
print(f"  intersection from shipped lists      = {len(pmgut)}")
# Is the project's own PM25_HF intersection file relevant?
for name in ("PM25_gutMGene_v2_intersection_genes.txt",):
    p = WS / name
    if p.exists():
        s = load(p)
        print(f"  {name:44} = {len(s)} genes")
        print(f"      equals PM n GU ? {s == pmgut}   subset of HF ? {len(s & HF)}")
# union background the manuscript cites
union = PM | GU | HF
print(f"  union of three sets                  = {len(union):,}  (CT says 18,930)")

print("""
  The reported 98 cannot be obtained from the shipped gene lists: PM2.5 already
  contains 202 of the 214 gutMGene genes, so the pairwise intersection is 202.
  A value of 98 would require a much narrower PM2.5 set, but no such PM2.5
  subset ships with the project. The 98 is therefore untraceable.""")

# ---------------------------------------------------------------------------
print("=" * 96)
print("3. Why conditioning on the intersection inflates the fold factor")
print("=" * 96)
K_rep, K_true = 98, len(pmgut)
N = 20000
for label, K in (("reported K=98", K_rep), ("actual K=202", K_true),
                 ("unconditional gut only (K=214)", len(GU))):
    exp = K * 853 / N
    fold = len(TRIPLE) / exp
    p = stats.hypergeom.sf(len(TRIPLE) - 1, N, K, 853)
    print(f"  {label:34} K={K:>4} -> E={exp:7.3f}  fold={fold:6.2f}x  p={p:.3e}")
print("""
  Conditioning on PM2.5 n gutMGene shrinks the expected count (because PM2.5
  already contains 94.4% of gutMGene), which mechanically raises the fold factor
  from ~6.5x to 14.12x. No independent evidence is added by the PM2.5 filter.""")

# ---------------------------------------------------------------------------
print("=" * 96)
print("4. The defensible, reproducible statement")
print("=" * 96)
for Nlab, Nb in (("N = 20,000 (stated)", 20000), ("N = union 18,930", len(union))):
    exp = len(GU) * len(HF) / Nb
    fold = len(TRIPLE) / exp
    p = stats.hypergeom.sf(len(TRIPLE) - 1, Nb, len(GU), len(HF))
    z_binom = (len(TRIPLE) - len(GU) * len(HF) / Nb) / np.sqrt(
        len(GU) * (len(HF) / Nb) * (1 - len(HF) / Nb))
    print(f"  gutMGene(214) x HF(853), {Nlab}")
    print(f"      E[k] = {exp:.2f}   fold enrichment = {fold:.2f}x   "
          f"p = {p:.3e}   Z = {z_binom:.2f}")
print("""
  This is the UNCONDITIONAL two-set test. It is fully reproducible from the
  shipped gene lists and requires no unexplained intermediate count.

  Structural caveat that must accompany it: PM2.5 contributes zero constraint,
  because |gutMGene n HF| = |PM2.5 n gutMGene n HF| = 59.""")

# permutation null for the two-set test (empirical, reported the way CT does)
rng = np.random.default_rng(20261010)
Nb = 20000
draws = np.array([len(set(rng.choice(Nb, len(GU), replace=False)) &
                      set(rng.choice(Nb, len(HF), replace=False)))
                  for _ in range(2000)])
print(f"  empirical check: 2,000 permutations of gutMGene vs HF at N=20,000")
print(f"      null mean = {draws.mean():.2f}, sd = {draws.std():.2f}, max = {draws.max()}")
print(f"      Z = {(len(TRIPLE) - draws.mean())/draws.std():.2f}   "
      f"empirical P(<1 in 2000) = {(np.sum(draws >= len(TRIPLE)) + 1)/(2000 + 1):.5f}")

payload = {
    "ground_truth": {"pm25": len(GU and PM), "gut": len(GU), "hf": len(HF),
                     "pm_gut": len(pmgut), "gut_hf": len(GU & HF),
                     "triple": len(PM & GU & HF), "union": len(union),
                     "gut_not_pm25": sorted(GU - PM)},
    "ct_reported": {"K": 98, "fold": 14.12, "p": 1.43e-55,
                    "sensitivity_union_18930": {"fold": 13.36, "p": 3.37e-54}},
    "reproducible": {
        "N20000": {"fold": len(TRIPLE) / (len(GU) * len(HF) / 20000),
                   "p": float(stats.hypergeom.sf(len(TRIPLE) - 1, 20000, len(GU), len(HF)))},
        "N_union": {"N": len(union),
                    "fold": len(TRIPLE) / (len(GU) * len(HF) / len(union)),
                    "p": float(stats.hypergeom.sf(len(TRIPLE) - 1, len(union), len(GU), len(HF)))},
    },
}
(OUT / "fix_enrichment.json").write_text(json.dumps(payload, ensure_ascii=False, indent=1,
                                                    default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'fix_enrichment.json'}")
