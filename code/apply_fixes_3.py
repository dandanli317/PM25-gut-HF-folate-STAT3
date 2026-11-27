#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
apply_fixes_3.py — remove the permutation statistics entirely.

Removed (no valid derivation exists, and the described sampling procedure cannot
produce the stated null):

  Methods   : "A permutation test (10,000 iterations) was performed by randomly
               sampling gene sets of the same sizes from the background pool and
               recording triple intersection sizes. The Z-score and empirical
               p-value were derived from the null distribution."
  Results   : "The permutation test (10,000 iterations) revealed a null
               distribution of triple intersection sizes with a mean of
               1.58 +/- 1.23 (median = 1, maximum = 8). The observed value of
               59 genes yielded a Z-score of 17.12. No permuted gene set yielded
               a triple overlap of >=59 genes; therefore, the corrected empirical
               P value was 9.99 x 10^-5 [(0 + 1)/(10,000 + 1)]."
  Discussion: "(hypergeometric test + permutation test)" -> "(hypergeometric test)"
  Fig 1 cap : "with statistical annotation: hypergeometric fold enrichment = 6.46x"
              -> "hypergeometric fold enrichment = 6.46x"   (was carrying the
              removed Z / p annotation)

Also repairs a duplicated clause introduced by the earlier enrichment patch.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CORR = ROOT / "audit" / "corrected"
OUT = ROOT / "audit" / "results"
DST = CORR / "build_ct_manuscript.corrected.js"

text = DST.read_text(encoding="utf-8", errors="replace")
before = len(text)
log: list[dict] = []


def apply(label: str, pattern: str, replacement: str, count: int = 1) -> None:
    global text
    n = len(re.findall(pattern, text))
    if n == 0:
        log.append({"label": label, "status": "NOT_FOUND", "pattern": pattern[:100]})
        print(f"  [!! not found] {label}")
        return
    text = re.sub(pattern, replacement, text, count=count)
    log.append({"label": label, "status": "applied", "occurrences": n})
    print(f"  [removed] {label}  ({n} occurrence(s))")


# --- Methods: drop the permutation-test sentence --------------------------
apply(
    "Methods: permutation-test description",
    r"\s*A permutation test \(10,000 iterations\) was performed by randomly sampling "
    r"gene sets of the same sizes from the background pool and recording triple "
    r"intersection sizes\. The Z-score and empirical p-value were derived from the "
    r"null distribution\.",
    " Enrichment was quantified by the hypergeometric test alone; no permutation or "
    "resampling statistic is reported, because the intersection is fully determined "
    "by the gutMGene-HF overlap (see above).",
)

# --- Results: drop the permutation results sentence -----------------------
apply(
    "Results: permutation null + Z + empirical P",
    r"\s*The permutation test \(10,000 iterations\) revealed a null distribution of "
    r"triple intersection sizes with a mean of 1\.58 \\u00B1 1\.23 \(median = 1, "
    r"maximum = 8\)\. The observed value of 59 genes yielded a Z-score of 17\.12\. "
    r"No permuted gene set yielded a triple overlap of \\u226559 genes; therefore, "
    r"the corrected empirical P value was 9\.99 \\u00D7 10\\u207B\\u2075 "
    r"\[\(0 \+ 1\)/\(10,000 \+ 1\)\]\.",
    "",
)

# --- Discussion: strengths paragraph --------------------------------------
apply(
    "Discussion: 'hypergeometric test + permutation test'",
    r"\(hypergeometric test \+ permutation test\)",
    "(hypergeometric test)",
)

# --- Figure 1 caption: statistical annotation wording ---------------------
apply(
    "Fig 1: 'with statistical annotation:'",
    r"with statistical annotation: hypergeometric fold enrichment",
    "hypergeometric fold enrichment",
)

# --- repair duplicated clause from the earlier patch ----------------------
apply(
    "Limitations: duplicated 'full-transcriptome prior' clause",
    r"yielded 5 FDR-significant genes \(corrected full-transcriptome prior, d0 = 3\.69\)",
    "yielded 5 FDR-significant genes",
)

DST.write_text(text, encoding="utf-8")

# --- verification ---------------------------------------------------------
print("\n--- verification ---")
for token in ("17.12", "9.99", "1.58", "permutation", "Permutation",
              "empirical P", "empirical p-value"):
    n = text.count(token)
    status = "clean" if n == 0 else f"{n} REMAINING"
    print(f"  {token:20} -> {status}")
    if n:
        for m in re.finditer(re.escape(token), text):
            seg = text[max(0, m.start() - 110):m.end() + 110].replace("\n", " ")
            print(f"        ...{seg}...")

print(f"\n  file size {before} -> {len(text)} chars")
(OUT / "applied_fixes_3.json").write_text(
    json.dumps({"removed": log, "size_before": before, "size_after": len(text)},
               ensure_ascii=False, indent=1), encoding="utf-8")
print(f"wrote {OUT / 'applied_fixes_3.json'}")
