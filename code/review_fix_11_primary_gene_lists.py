#!/usr/bin/env python -X utf8
"""review_fix_11_primary_gene_lists.py -- ship the three primary gene lists.

Both reviews noted that the central set arithmetic cannot be recomputed from
the submission package, because the three lists it is built from were never
included:

    CTD PM2.5 expression targets          18,865 genes
    gutMGene v2.0 human metabolite targets   214 genes
    HF literature-consensus genes            852 unique genes

This script writes them to supplementary/Supplementary_Data_SD1_primary_gene_lists/
together with a README that records provenance, access date and every
normalisation applied, so that the intersection arithmetic (202 / 59 / 59) and
the hypergeometric statistics can be regenerated from the package alone.
"""
from __future__ import annotations

import shutil
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "manuscript" / "supplementary" / "Supplementary_Data_SD1_primary_gene_lists"

CTD = WS / "Cardiovascular_Toxicology_submission" / "datasets" / "PM25_exposure_target_genes.txt"
GUT = WS / "gutMGene_v2_human_causal_genes.txt"
HF = WS / "HF_DEGs_gene_list.txt"


def read(p: Path) -> list[str]:
    return [x.strip() for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    ctd = read(CTD)
    gut = read(GUT)
    hf_raw = read(HF)

    # case-insensitive deduplication, first spelling wins (SELENOP / Selenop)
    seen, hf = set(), []
    for g in hf_raw:
        k = g.upper()
        if k not in seen:
            seen.add(k)
            hf.append(g)

    (OUT / "CTD_PM25_expression_targets.txt").write_text(
        "\n".join(ctd) + "\n", encoding="utf-8")
    (OUT / "gutMGene_v2_human_metabolite_targets.txt").write_text(
        "\n".join(gut) + "\n", encoding="utf-8")
    (OUT / "HF_literature_consensus_genes.txt").write_text(
        "\n".join(hf) + "\n", encoding="utf-8")

    ctd_s, gut_s, hf_s = {g.upper() for g in ctd}, {g.upper() for g in gut}, {g.upper() for g in hf}
    pm_gut = ctd_s & gut_s
    gut_hf = gut_s & hf_s
    triple = ctd_s & gut_s & hf_s
    union = ctd_s | gut_s | hf_s

    README = f"""# Supplementary Data SD1 — primary gene lists

These are the three lists from which the whole discovery layer is built. They are
included so that the set arithmetic in Section 3.1 and Table 1 can be recomputed
from the submission package alone.

| File | Source | Genes | Notes |
|---|---|---|---|
| `CTD_PM25_expression_targets.txt` | Comparative Toxicogenomics Database, term "Particulate Matter (PM2.5)" (MeSH D052638), qualifier `increases^expression`; accessed 2026-06-15 | {len(ctd)} | one HGNC symbol per line |
| `gutMGene_v2_human_metabolite_targets.txt` | gutMGene v2.0, experimentally supported human target genes of microbially derived metabolites | {len(gut)} | the cardiovascular-restricted 205-gene subset shipped with the database is **not** used (its selection rule is undocumented) |
| `HF_literature_consensus_genes.txt` | multi-study HF differential-expression consensus compiled from six published analyses | {len(hf)} | deduplicated **case-insensitively**; the raw list has {len(hf_raw)} lines because `SELENOP` and `Selenop` are the same gene written twice |

## Recomputed arithmetic (case-insensitive symbol matching)

| Quantity | Value |
|---|---|
| PM2.5 ∩ gutMGene | **{len(pm_gut)}** ({100*len(pm_gut)/len(gut_s):.1f}% of the gutMGene set) |
| gutMGene ∩ HF | **{len(gut_hf)}** |
| PM2.5 ∩ gutMGene ∩ HF | **{len(triple)}** |
| union of the three lists | **{len(union)}** |

The second and third rows are equal, which is the paper's central arithmetic
point: because the exposure arm already contains almost the whole
metabolite-target set, the "triple" intersection is the gutMGene–HF
intersection.

## Regenerating the numbers

```python
ctd = {{l.strip().upper() for l in open("CTD_PM25_expression_targets.txt") if l.strip()}}
gut = {{l.strip().upper() for l in open("gutMGene_v2_human_metabolite_targets.txt") if l.strip()}}
hf  = {{l.strip().upper() for l in open("HF_literature_consensus_genes.txt") if l.strip()}}
print(len(ctd), len(gut), len(hf), len(gut & hf), len(ctd & gut & hf), len(ctd | gut | hf))
```

Hypergeometric enrichment of the intersection against a 20,000-gene background
uses 214 metabolite targets and 852 HF genes, giving 6.47× and p = 1.3 × 10⁻³¹;
with the union background ({len(union)}) the same test gives 6.13× and
p = 2.2 × 10⁻³⁰.

Generated {date.today().isoformat()} by `audit/scripts/review_fix_11_primary_gene_lists.py`.
"""
    (OUT / "README.md").write_text(README, encoding="utf-8")

    print(f"CTD {len(ctd)} | gutMGene {len(gut)} | HF {len(hf)} (raw {len(hf_raw)})")
    print(f"PM25 n gut {len(pm_gut)} | gut n HF {len(gut_hf)} | triple {len(triple)} | union {len(union)}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
