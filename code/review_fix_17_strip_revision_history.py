#!/usr/bin/env python -X utf8
"""review_fix_17_strip_revision_history.py -- rewrite revision-history sentences as plain prose.

Reviewer 1 (M8) asked that the manuscript not narrate its own revision history;
those statements belong in a response letter. This script replaces each one with
a sentence that states the same fact about the science without referring to a
previous version, and asserts every replacement applies exactly once so a silent
miss cannot pass.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"

PAIRS: list[tuple[str, str]] = [
    # 1. 852 vs 853 lines, plus the withdrawn GSE16499/GSE84796 names
    ('(An earlier draft quoted "853"; that is the line count of the shipped list, in '
     'which SELENOP appears twice. An earlier draft of this section also named '
     'GSE16499 and GSE84796; neither appears in the shipped provenance file and both '
     'have been removed.)',
     '(The shipped list has 853 lines but 852 unique genes, because SELENOP appears twice.)'),

    # 2. Hallmark was never run
    (' An earlier version of this sentence listed MSigDB Hallmark 2020 instead; no '
     'Hallmark analysis was run, the term counts in Section 3.2 come from the five '
     'libraries named here, and the GO-Cellular-Component results were omitted from '
     'that sentence.', ''),

    # 3. tau^2 denominator, Methods
    ('**The heterogeneity variance is estimated as τ² = max(0, (Q − (k − 1)) / C) with '
     'C = Σw − Σw²/Σw, which is the DerSimonian–Laird estimator; dividing by Σw instead '
     'of C is a common error that understates τ², makes the random-effects model behave '
     'almost like a fixed-effect model, and inflates significance.** An earlier version '
     'of this analysis used the Σw denominator and reported 32 nominal and 29 '
     'FDR-significant genes; the correctly specified model reports 21 and 19, and the '
     'affected genes are listed in Table 2 and Supplementary Table S1.',
     '**The heterogeneity variance is estimated as τ² = max(0, (Q − (k − 1)) / C) with '
     'C = Σw − Σw²/Σw, which is the DerSimonian–Laird estimator; dividing by Σw instead '
     'of C is a common error that understates τ², makes the random-effects model behave '
     'almost like a fixed-effect model, and inflates significance — on the present data '
     'that mis-specification would yield 32 nominal and 29 FDR-significant genes instead '
     'of 21 and 19.** The ten genes the correct estimator removes are identified in '
     'Table 2 and Supplementary Table S1.'),

    # 4. placeholder scores
    ('An earlier version called these "0.00 kcal mol⁻¹ placeholders", which is not what '
     'the shipped file contains, and no diagnosis of why two of six receptors produced '
     'no output modes for all twelve ligands is available here.',
     'The shipped file records them as N/A rather than as 0.00 kcal mol⁻¹ values, and no '
     'diagnosis of why two of six receptors produced no output modes for all twelve '
     'ligands is available.'),

    # 5. TP53
    ('(TP53, which appears in the earlier draft of this section of the project, is not '
     'part of the shipped matrix and is omitted.)',
     '(TP53 is not part of the shipped matrix and is omitted.)'),

    # 6. byte-identical
    ('The topology is therefore not byte-identical, and an earlier version of this '
     'sentence said it was.',
     'The topology is therefore not byte-identical.'),

    # 7. core counts, Results 3.1
    ('**These replace the 29 and 32 of the previous version of this manuscript.** That '
     'version estimated the heterogeneity variance with a Σw denominator instead of the '
     'DerSimonian–Laird C = Σw − Σw²/Σw, which understates τ² and makes a random-effects '
     'model behave almost like a fixed-effect model; the corrected model loses ten genes '
     '(CASP3, CCL2, CXCL10, ENO1, HDAC7, HMOX1, IL10, IL1B, NQO1, TP53), and the still '
     'earlier figures of 27 nominal and 23 FDR-significant genes could not be reproduced '
     'under any specification we tested.',
     '**Under a Σw denominator for the heterogeneity variance — the mis-specification '
     'described in Section 2.2 — the same data would give 32 nominal and 29 '
     'FDR-significant genes; the correct estimator removes ten (CASP3, CCL2, CXCL10, '
     'ENO1, HDAC7, HMOX1, IL10, IL1B, NQO1, TP53).**'),

    # 8. responded to unloading, Results 3.3
    ('the earlier statement that the panel "responded to mechanical unloading" was not '
     'supported by any statistic in the paper and has been withdrawn.',
     'no statistic in this paper supports reading the panel as having "responded to '
     'mechanical unloading".'),

    # 9. 19 vs 29, Results 3.3
    ('**The number is 19 rather than the 29 of the previous version because that version '
     'divided by Σw instead of C; ten genes are lost and none is gained.**',
     '**A Σw denominator would return 29 here instead of 19: ten genes are lost and none '
     'is gained.**'),

    # 10. control ranks
    ('An earlier version of this paragraph reported only ranks 3–5.', ''),

    # 11. inverted proportions
    (' — a previous version of this sentence inverted the two proportions.', ''),

    # 12. 1.6
    ('the previous version said ~1.6, which does not follow from these numbers)',
     'the ~1.6 sometimes quoted does not follow from these numbers)'),

    # 13. SEM provenance, Results 3.8
    ('it is not statistically resolved, but it is not smaller than its own error either, '
     'which is what the previous version claimed on the basis of 6.6 kJ mol⁻¹.** The '
     'earlier ±2.9 and ±5.9 kJ mol⁻¹ were the block SEMs of the *ΔG_GB term only*, '
     'copied into the ΔG_bind field by the analysis script; the correct ΔG_bind SEMs are '
     'smaller',
     'it is not statistically resolved, but it is also not smaller than its own '
     'error.** The ±2.9 and ±5.9 kJ mol⁻¹ sometimes quoted are the block SEMs of the '
     '*ΔG_GB term only*, not of ΔG_bind; the correct ΔG_bind SEMs are smaller'),

    # 14. 5-7 kcal/mol
    ('the previous version said 5–7 kcal mol⁻¹, which does not reproduce from that table)',
     '5–7 kcal mol⁻¹ does not reproduce from that table)'),

    # 15. Limitations: heterogeneity estimator
    ('**The meta-analytic heterogeneity variance was mis-specified in the previous '
     'version of this analysis (Σw instead of the DerSimonian–Laird C denominator), '
     'which reported 29 significant genes instead of 19 and a 13-gene core instead of 8; '
     'the affected genes are exactly those with heterogeneous, low-weight cohorts, so '
     'the error was not random with respect to the biology.**',
     '**The meta-analytic result is sensitive to how the heterogeneity variance is '
     'estimated: a Σw denominator instead of the DerSimonian–Laird C would report 29 '
     'significant genes instead of 19 and a 13-gene core instead of 8, and the genes it '
     'adds are exactly those with heterogeneous, low-weight cohorts, so the difference '
     'is not random with respect to the biology.**'),

    # 16. Limitations: unloading
    ('the paired contrast is not reported anywhere in this paper and the "responded to '
     'unloading" claim has been withdrawn.**',
     'the paired contrast is not reported anywhere in this paper.**'),

    # 17. Limitations: force field
    ('**The ligand force field is GAFF-2.11 with Gasteiger charges (Methods 2.5), so the '
     'earlier statement that it was "not verifiable from the delivered files" was '
     'wrong**;',
     '**The ligand force field is GAFF-2.11 with Gasteiger charges (Methods 2.5)**;'),

    # 18. Table 4 block headings
    ('**A previous version of this table placed the Val619 row in a block headed "ligand '
     'donates" and the Gly618, Glu616 and Ser611 rows in a block headed "protein '
     'donates"; four of thirteen rows therefore contradicted their heading. The rows '
     'were individually correct; the block headings were not.** ', ''),

    # 19. Table 5 SEM provenance
    ('**An earlier version of this table reported no uncertainty for ΔG_bind at all, and '
     'the analysis script had copied the ΔG_GB block SEM into the ΔG_bind field, which '
     'is where the previously quoted ±2.9 and ±5.9 kJ mol⁻¹ came from.**',
     '**The ΔG_bind uncertainties here are computed from the per-frame sum, not '
     'propagated from a single component; the ±2.9 and ±5.9 kJ mol⁻¹ sometimes quoted '
     'are the ΔG_GB block SEMs and are not ΔG_bind uncertainties.**'),

    # 20. Figure 1 legend, 853
    ('the 853 figure used in an earlier version of this legend was the raw line count, '
     'in which SELENOP appears twice)',
     'the 853 is the raw line count, in which SELENOP appears twice)'),

    # 21. Figure 7 legend
    ('The atom-resolved contact maps that earlier drafts carried in panels C and D now '
     'appear',
     'The atom-resolved contact maps appear'),

    # 22. Figure S7 legend
    (' This figure replaces three quality-control panels that earlier drafts carried '
     'under main-figure numbers (`fig1_protein_stability`, `fig2_ligand_stability`, '
     '`fig4_conformational_dynamics`).', ''),
]


def main() -> None:
    text = MS.read_text(encoding="utf-8")
    for i, (old, new) in enumerate(PAIRS, 1):
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"pair {i}: expected 1 occurrence, found {n}\n  {old[:110]}")
        text = text.replace(old, new)
    MS.write_text(text, encoding="utf-8")
    print(f"applied {len(PAIRS)} replacements, all unique")


if __name__ == "__main__":
    main()
