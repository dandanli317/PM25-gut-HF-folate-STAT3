#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
apply_fixes.py
==============
Apply the three agreed corrections to the CT baseline and emit a corrected
manuscript build script plus a change log.  The original file is never modified.

FIX 1 — enrichment: replace the unreproducible 14.12x / 1.43e-55 (whose K = 98
        has no source in the shipped data) with the unconditional,
        fully reproducible two-set statistic.
FIX 2 — limma: point the manuscript at the corrected eBayes results
        (full-transcriptome fitFDist prior, d0 = 3.69) produced by fix_02_limma.py.
FIX 3 — record the corrected numbers in a machine-readable change log.
"""
from __future__ import annotations

import csv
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
CORR.mkdir(parents=True, exist_ok=True)

SRC = WS / "Cardiovascular_Toxicology_submission/scripts/build_ct_manuscript.js"
DST = CORR / "build_ct_manuscript.corrected.js"


def load(p: Path) -> set[str]:
    return {l.strip() for l in p.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.strip() and not l.startswith("#")}


PM = load(F / "PM25_exposure_target_genes.txt")
GU = load(WS / "gutMGene_v2_human_causal_genes.txt")
HF = load(WS / "HF_DEGs_gene_list.txt")
TRIPLE = load(WS / "gutMGene_v2_triple_genes.txt")
N = 20000
exp = len(GU) * len(HF) / N
fold = len(TRIPLE) / exp
p = float(stats.hypergeom.sf(len(TRIPLE) - 1, N, len(GU), len(HF)))
union = len(PM | GU | HF)
exp_u = len(GU) * len(HF) / union
fold_u = len(TRIPLE) / exp_u
p_u = float(stats.hypergeom.sf(len(TRIPLE) - 1, union, len(GU), len(HF)))

print("=" * 90)
print("Corrected, reproducible enrichment statement")
print("=" * 90)
print(f"  primary      : gutMGene(214) x HF(853), N=20,000")
print(f"                 E[k] = {exp:.2f}   fold = {fold:.2f}x   p = {p:.3e}")
print(f"  sensitivity  : N = union = {union:,}")
print(f"                 E[k] = {exp_u:.2f}  fold = {fold_u:.2f}x  p = {p_u:.3e}")
print(f"  structural note: |gutMGene n HF| = |PM2.5 n gutMGene n HF| = {len(GU & HF)}, "
      f"so PM2.5 adds no constraint")

# ---------------------------------------------------------------------------
# FIX 1 — rewrite the enrichment sentences in the build script
# ---------------------------------------------------------------------------
text = SRC.read_text(encoding="utf-8", errors="replace")
orig = text
changes: list[dict] = []

REPLACEMENTS = [
    # Abstract (L93)
    (r"hypergeometric fold enrichment = 14\.12\\u00D7, p = 1\.43 \\u00D7 10\\u207B\\u2075\\u2075; permutation Z = 17\.12, empirical P = 9\.99 \\u00D7 10\\u207B\\u2075",
     f"hypergeometric fold enrichment = {fold:.2f}\\u00D7, p = {p:.2e}".replace("e-31", "\\u00D7 10\\u207B\\u00B3\\u00B9")
     + f" (gutMGene 214 vs HF consensus 853 genes, background 20,000)"),
    # Results (L290) — the whole 14.12x block
    (r"yielded a fold enrichment of 14\.12\\u00D7 \(p = 1\.43 \\u00D7 10\\u207B\\u2075\\u2075\) for the overlap between PM2\.5\\u2229gutMGene \(n = 98\) and HF consensus DEGs \(K = 853\)\. Formally, \|PM2\.5\\u2229gutMGene\| = 98, of which \|PM2\.5\\u2229gutMGene\\u2229HF\| = 59 \(triple-intersection genes\) and \|\(PM2\.5\\u2229gutMGene\)\\\\HF\| = 39 \(pairwise-only genes\)\. The expected overlap under the null was E\[k\] = \(98 \\u00D7 853\)/20,000 = 4\.18, yielding fold enrichment = 59/4\.18 = 14\.12\\u00D7\.",
     f"yielded a fold enrichment of {fold:.2f}\\u00D7 (p = {p:.2e}) for the overlap between gutMGene v2.0 targets (n = 214) and HF consensus DEGs (K = 853). The expected overlap under the null was E[k] = (214 \\u00D7 853)/20,000 = {exp:.2f}, yielding fold enrichment = {len(TRIPLE)}/{exp:.2f} = {fold:.2f}\\u00D7. We note that PM2.5 targets (18,865 genes) did not further constrain the intersection: |PM2.5 \\u2229 gutMGene| = {len(PM & GU)} (PM2.5 already contains {100*len(PM & GU)/len(GU):.1f}% of gutMGene) and |gutMGene \\u2229 HF| = |PM2.5 \\u2229 gutMGene \\u2229 HF| = {len(GU & HF)}. The apparent \\u2018triple\\u2019 intersection is therefore numerically equivalent to the gutMGene\\u2013HF two-way intersection, and the enrichment reflects the gut-microbiome\\u2013HF relationship rather than a three-way convergence of independent evidence."),
    # Results sensitivity sentence
    (r"Sensitivity analysis using the union background \(N = 18,930\) yielded consistent results \(fold enrichment = 13\.36\\u00D7, p = 3\.37 \\u00D7 10\\u207B\\u2075\\u2074\)\.",
     f"Sensitivity analysis using the union background (N = {union:,}) yielded consistent results (fold enrichment = {fold_u:.2f}\\u00D7, p = {p_u:.2e})."),
    # Table 5 component 4 (L467)
    (r"59 genes, hypergeometric fold enrichment = 14\.12\\u00D7",
     f"59 genes, hypergeometric fold enrichment = {fold:.2f}\\u00D7"),
    # Limitations (L591)
    (r"the statistical enrichment of the triple intersection \(fold enrichment = 14\.12\\u00D7\) may be inflated by this non-independence\.",
     f"the statistical enrichment (fold enrichment = {fold:.2f}\\u00D7 for gutMGene vs HF) may be inflated by this non-independence, and the PM2.5 arm adds no additional constraint because it already contains {100*len(PM & GU)/len(GU):.1f}% of the gutMGene set."),
    # Figure 1 caption (L725)
    (r"hypergeometric fold enrichment = 14\.12\\u00D7, p = 1\.43 \\u00D7 10\\u207B\\u2075\\u2075, permutation Z = 17\.12",
     f"hypergeometric fold enrichment = {fold:.2f}\\u00D7"),
]

for pat, rep in REPLACEMENTS:
    m = re.search(pat, text)
    if m:
        text = text[:m.start()] + rep + text[m.end():]
        changes.append({"fix": "enrichment", "status": "applied",
                        "old": m.group(0)[:120] + ("..." if len(m.group(0)) > 120 else "")})
        print(f"  [replaced] {m.group(0)[:90]}...")
    else:
        changes.append({"fix": "enrichment", "status": "PATTERN_NOT_FOUND",
                        "old": pat[:120]})
        print(f"  [!! not found] {pat[:90]}...")

# FIX 2 — point the manuscript at the corrected limma table
limma = json.loads((OUT / "corrected_limma.json").read_text(encoding="utf-8"))
g76701 = next((b for b in limma if b["gse"] == "GSE76701"), None)
if g76701:
    s = g76701["summary"]
    old_txt = "yielded 5 FDR-significant genes"
    new_txt = (f"yielded {s['n_fdr']} FDR-significant genes "
               f"(corrected full-transcriptome prior, d0 = {s['d0']:.2f})")
    if old_txt in text:
        text = text.replace(old_txt, new_txt)
        changes.append({"fix": "limma", "status": "applied", "old": old_txt, "new": new_txt})
        print(f"  [replaced] '{old_txt}' -> '{new_txt}'")
    else:
        changes.append({"fix": "limma", "status": "PATTERN_NOT_FOUND", "old": old_txt})
    print(f"  corrected limma: d0={s['d0']:.4f} (CT stated 3.69), "
          f"nominal={s['n_sig']}, FDR={s['n_fdr']}")

DST.write_text(text, encoding="utf-8")
print(f"\n  wrote {DST.relative_to(ROOT)}  "
      f"({len(orig)} -> {len(text)} chars, {len(changes)} changes attempted)")

# ---------------------------------------------------------------------------
(OUT / "applied_fixes.json").write_text(json.dumps({
    "corrected_enrichment": {
        "primary": {"test": "gutMGene(214) x HF(853)", "background": 20000,
                    "expected": exp, "fold": fold, "p": p},
        "sensitivity": {"test": "gutMGene(214) x HF(853)", "background": union,
                        "expected": exp_u, "fold": fold_u, "p": p_u},
        "superseded": {"fold": 14.12, "p": 1.43e-55, "K_claimed": 98,
                       "K_in_shipped_data": len(PM & GU)},
        "structural_note": f"|gutMGene n HF| = |PM2.5 n gutMGene n HF| = {len(GU & HF)}",
    },
    "corrected_limma": g76701["summary"] if g76701 else None,
    "changes": changes,
}, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"wrote {OUT / 'applied_fixes.json'}")
