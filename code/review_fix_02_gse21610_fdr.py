#!/usr/bin/env python -X utf8
"""review_fix_02_gse21610_fdr.py -- rebuild the GSE21610 BH-FDR column.

The shipped GSE21610_59gene_LVAD_validation.json stores bh_fdr = 1.0 for every
gene and n_fdr_significant = 0, while its smallest raw p is 4.803e-07.

That stored value is arithmetically impossible.  For the minimum p in any
family of N tests, the Benjamini-Hochberg value is min(1, N * p_min); a value
of 1.0 would therefore require N >= 1 / 4.803e-07 = 2.08e6 tests, which is not
a transcriptome.  The column is broken, not merely conservative.

This script recomputes BH over the same family the GSE57338 result used
(the panel genes, whose own column reproduces as 57 tests) and rewrites the
FDR fields, keeping a byte-identical backup.

It also records the effect-size orientation actually used, because the shipped
contrast label ("NF vs pre-LVAD") reads opposite to the computed sign:
log2FC = mean_pre_lvad - mean_nf = HF - non-failing, i.e. the same orientation
as GSE57338 (log2FC = mean_hf - mean_nf).  No sign harmonisation is needed.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = (ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission"
       / "datasets" / "GSE21610_59gene_LVAD_validation.json")
BAK = SRC.with_suffix(".json.bak_pre_fdr_fix")


def bh(pvals: list[float]) -> list[float]:
    n, o, out, prev = len(pvals), np.argsort(pvals), np.ones(len(pvals)), 1.0
    for r in range(n - 1, -1, -1):
        i = o[r]
        prev = min(prev, pvals[i] * n / (r + 1))
        out[i] = prev
    return out.tolist()


def main() -> None:
    d = json.loads(SRC.read_text(encoding="utf-8"))
    res = d["results"]
    genes = sorted(res, key=lambda g: float(res[g]["p_value"]))
    pv = [float(res[g]["p_value"]) for g in genes]
    adj = bh(pv)
    before = sum(1 for g in res if float(res[g].get("bh_fdr", 1.0)) < 0.05)

    for g, q in zip(genes, adj):
        rec = res[g]
        rec["bh_fdr"] = float(q)
        rec["significant_bh"] = bool(q < 0.05)
        # orientation check: record how log2FC was formed
        if "mean_nf" in rec and "mean_pre_lvad" in rec:
            implied = float(rec["mean_pre_lvad"]) - float(rec["mean_nf"])
            rec["log2fc_orientation"] = "pre_lvad - nf (= HF - non-failing)"
            rec["log2fc_orientation_verified"] = bool(
                abs(implied - float(rec["log2FC"])) < 1e-6)

    after = sum(1 for g in res if float(res[g]["bh_fdr"]) < 0.05)
    d["n_fdr_significant"] = after
    d["fdr_family_size"] = len(res)
    d["fdr_note"] = (
        "BH recomputed over the panel genes (the same family the GSE57338 "
        "column reproduces as 57 tests). The previous column stored 1.0 for "
        "every gene, which is arithmetically impossible given min raw p = "
        "4.803e-07. See audit/results/review_fix_meta.json."
    )

    if not BAK.exists():
        shutil.copy2(SRC, BAK)
    SRC.write_text(json.dumps(d, indent=1, ensure_ascii=False), encoding="utf-8")

    orient = all(r.get("log2fc_orientation_verified", False)
                 for r in res.values() if "log2fc_orientation_verified" in r)
    print(f"family size (panel genes) = {len(res)}")
    print(f"min raw p                 = {min(pv):.4e} ({genes[0]})")
    print(f"min recomputed BH         = {min(adj):.4e}")
    print(f"BH<0.05 before / after    = {before} / {after}")
    print("significant after fix     =",
          ", ".join(g for g in genes if float(res[g]['bh_fdr']) < 0.05))
    print(f"orientation verified (log2FC = pre-LVAD - NF for all rows) = {orient}")
    print(f"backup: {BAK.name}")


if __name__ == "__main__":
    main()
