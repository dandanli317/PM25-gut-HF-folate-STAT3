#!/usr/bin/env python -X utf8
"""review_fix_19_c_group_rest.py -- close the remaining C-group items.

C3  name the three meta-analytic specifications actually computed
C4  state the HPA -> GSE183852 provenance chain; report the CTC that was defined
C5  disclose that the metabolite-target evidence is three-quarters murine
C6  stop calling aspirin and resveratrol "microbial metabolites"
C8  give the (2S) all-atom minimum distance an SD and correct it to the
    recomputed value
C9  report the buried-area change behind the MM-GBSA nonpolar term
C10 state which toolkit produced each drug-likeness descriptor
C12 state the predicted direction of STAT3 SH2 occupancy
C13 position the three methodological traps against existing practice
C14 state the docking margin, the single-run problem and the control mismatch

Every replacement asserts a unique match.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"

PAIRS: list[tuple[str, str]] = [

    # ---------- C3 ----------
    ("The ten genes the correct estimator removes are identified in Table 2 and "
     "Supplementary Table S1.",
     "The ten genes the correct estimator removes are identified in Table 2 and "
     "Supplementary Table S1. **All three specifications that were computed are "
     "reported here: the DerSimonian–Laird estimator (primary; 21 nominal, 19 at "
     "BH-FDR < 0.05, 8-gene core), a fixed-effect inverse-variance model (41, 41, "
     "15) and the Σw variant (32, 29, 13). The primary model is the more "
     "conservative of the two defensible choices, because a fixed-effect model "
     "discards between-cohort heterogeneity that Cochran's Q shows to be "
     "substantial.**"),

    # ---------- C4 (provenance chain + disease contrast) ----------
    ("Healthy-heart cell-type expression used the Human Protein Atlas v25.1 cardiac "
     "single-nucleus data (40,388 nuclei, 12 cell types) [26]. For each gene we "
     "report nCPM per cell type and the cell-type contribution (CTC, the share of "
     "summed expression across the 12 cardiac cell types). HF cell-type differential "
     "expression used the pre-computed DESeq2 pseudobulk results of the "
     "dilated-cardiomyopathy atlas (18 DCM vs 27 donors, 8 cell types); raw "
     "single-cell data were not reanalysed.",
     "Healthy-heart cell-type expression used the Human Protein Atlas (HPA) v25.1 "
     "single-cell-type resource. That resource aggregates nCPM across 36 tissues, "
     "and the cardiac subset used here is HPA's heart-muscle dataset, which is "
     "snRNA-seq from **GSE183852 (Koenig et al. 2022; 40,388 nuclei, 12 cardiac "
     "cell types)** [26] — so the two names that appear for this layer describe the "
     "same heart data at two levels of one provenance chain, not two datasets. For "
     "each gene we report nCPM per cell type and the cell-type contribution (CTC, "
     "the share of a gene's summed expression across the 12 cardiac cell types that "
     "falls in its peak cell type; per-gene values in Supplementary Table S1). HF "
     "cell-type differential expression used the pre-computed DESeq2 pseudobulk "
     "results **from the same study (GSE183852; 18 DCM versus 27 donors, 8 cell "
     "types)**, so the healthy reference and the disease contrast share one cohort "
     "and one annotation; raw single-cell data were not reanalysed."),

    # ---------- C4 (report the CTC) ----------
    ("45.8% nevertheless had cardiomyocyte expression ≥ 10 nCPM (Figure 3A–B).",
     "45.8% nevertheless had cardiomyocyte expression ≥ 10 nCPM (Figure 3A–B). "
     "**Expression is diffuse across cell types rather than partitioned between "
     "them: the median CTC is only 36.2% (IQR 21.6–60.3%, range 13.6–91.7%), 21 of "
     "59 genes reach 50% in their peak cell type and only 7 reach 75%. A gene's "
     "cell type in this section is therefore a peak, not an assignment, and the two "
     "HDAC genes are the extreme case of no assignment at all (HDAC3 13.6%, "
     "HDAC1 14.0%).**"),

    # ---------- C5 ----------
    ("folate enters this analysis as a **microbially derived metabolite**, not as a "
     "folate-metabolism gene.",
     "folate enters this analysis as a **microbially derived metabolite**, not as a "
     "folate-metabolism gene. **The evidence base behind these 214 genes is mostly "
     "not human: of the 1,049 curated metabolite–gene rows in gutMGene v2.0, 784 "
     "(75%) are mouse and 265 are human, 73 of the 214 shipped genes (34%) have no "
     "human row at all, and 13 of the 59 panel genes fall in that group (ACTC1, "
     "CDK4, CXCL1, CXCL10, DEFB4A, ENO1, IL18, LDHA, MGAT3, PLIN2, PTGS2, RELA, "
     "TGFB1). IL18 — one of the eight core genes — rests entirely on mouse "
     "experiments. A metabolite–target record in this paper therefore means that "
     "the relationship was observed in an animal model, not in human tissue, and "
     "Section 4.7 treats this as a limitation of the layer rather than of any "
     "single gene.**"),

    # ---------- C6 ----------
    ("The screen comprised **six receptors and twelve microbial metabolites (72 "
     "combinations)**: STAT3 SH2 (PDB 1BG1), KEAP1 Kelch domain, PPARγ LBD (2PRG), "
     "NF-κB p50/p65 DNA-binding domain (1SVC), AhR and FOXO3, each docked with "
     "folate, cholic acid, indole-3-propionic acid, indole, GABA, lactic acid, "
     "butyric acid, propionic acid, acetic acid, hydrogen sulfide, aspirin and "
     "resveratrol.",
     "The screen comprised **six receptors and twelve small-molecule ligands (72 "
     "combinations)**: STAT3 SH2 (PDB 1BG1), KEAP1 Kelch domain, PPARγ LBD (2PRG), "
     "NF-κB p50/p65 DNA-binding domain (1SVC), AhR and FOXO3, each docked with "
     "twelve ligands that are **not all microbial metabolites**: eight microbially "
     "derived short-chain and indole metabolites (indole-3-propionic acid, indole, "
     "GABA, lactic acid, butyric acid, propionic acid, acetic acid, hydrogen "
     "sulfide), the host bile acid **cholic acid**, the vitamin **folate** and the "
     "two drugs **aspirin and resveratrol**. The last four are included because they "
     "are gut-luminal and were proposed in the same literature, and they are "
     "labelled by class wherever the screen is discussed."),

    # ---------- C8 ----------
    ("| Minimum P–L distance (heavy / all-atom) | 2.81 ± 0.16 / 1.96 Å | "
     "2.94 ± 0.12 / 2.02 ± 0.17 Å |",
     "| Minimum P–L distance (heavy / all-atom) | 2.82 ± 0.17 / **1.84 ± 0.16** Å | "
     "2.95 ± 0.13 / 2.04 ± 0.17 Å |"),

    # ---------- C9 ----------
    ("Neither value includes an entropy term",
     "**The nonpolar term corresponds to a buried area of −958 ± 76 Å² in (2S) and "
     "−891 ± 105 Å² in (2R), computed directly as SASA(complex) − SASA(receptor) − "
     "SASA(ligand) with the 0.14 nm probe of Section 2.6; gmx_MMPBSA's default "
     "surface term (γ = 0.0072 kcal mol⁻¹ Å⁻²) applied to those areas reproduces "
     "−28.9 and −26.8 kJ mol⁻¹, within 3% of the ΔG_np values reported here, so the "
     "polar/nonpolar split is internally consistent.** Neither value includes an "
     "entropy term"),

    # ---------- C10 ----------
    ("1. **Drug-likeness.** Folate violates three of four filters (Lipinski: 6 H-bond "
     "donors, 11 acceptors; Veber: TPSA 209 Å²; Muegge) with QED 0.26 — as expected "
     "for a nutrient, not an optimized ligand (Figure 4C).",
     "1. **Drug-likeness.** Folate violates three of four filters — 6 H-bond donors "
     "and a polar surface area far above the Veber limit — with QED 0.26, as "
     "expected for a nutrient rather than an optimized ligand (Figure 4C). "
     "**Descriptors are quoted with the toolkit that produced them, because RDKit "
     "and PubChem disagree on exactly the two quantities that matter here: RDKit "
     "gives 6 H-bond donors, **9** acceptors and TPSA **213.3 Å²**, while the "
     "PubChem convention gives 11 acceptors and 209 Å² (molecular weight 441.4 and "
     "QED 0.259 agree in both). The disagreement straddles the Lipinski acceptor "
     "limit of 10 — 9 passes, 11 fails — and does not touch the conclusion, which "
     "rests on the donor count (6 > 5) and on a polar surface area more than 50% "
     "above the Veber threshold under either convention. This paper uses RDKit "
     "values everywhere else and quotes the PubChem pair here only because that is "
     "the source the descriptor table was built from.**"),

    # ---------- C12 ----------
    ("— a testable claim (surface plasmon resonance or NMR at physiological "
     "concentrations), not an affinity claim.",
     "— a testable claim (surface plasmon resonance or NMR at physiological "
     "concentrations), not an affinity claim. **The predicted direction is not "
     "arbitrary and should be stated before the experiment is run: the STAT3 SH2 "
     "pocket is the phosphotyrosine-dependent dimerization interface, so a ligand "
     "that occupied it at a relevant concentration would be expected to inhibit "
     "STAT3 signalling — reducing dimerization, DNA binding and target-gene output "
     "— rather than to activate it. The readout that would test this is therefore a "
     "decrease in STAT3-dependent transcription after IL-6 stimulation, and a "
     "reporter assay designed without that direction would be unable to distinguish "
     "a specific effect from a general one.**"),

    # ---------- C13 ----------
    ("The most transferable result is methodological. Folate carries one stereocentre",
     "**None of the three failure modes documented in this paper is new on its own: "
     "unreliable scoring in docking, interaction maps that report proximity without "
     "donor direction, and the confounding of network degree with biological "
     "importance are each recognised hazards in their respective fields, and this "
     "paper claims no novelty for any of them individually. What it adds is a "
     "quantitative demonstration that they compound inside one pipeline assembled "
     "from public resources, where every step is defensible on its own terms and "
     "the composite is not — and that the compounding is detectable with statistics "
     "the same pipeline already produces, without new experiments.** The most "
     "transferable result is methodological. Folate carries one stereocentre"),

    # ---------- C14 ----------
    ("Folate–STAT3 is therefore a hypothesis with a rank, not a binding claim — "
     "which is precisely the kind of claim that explicit-solvent dynamics can test.",
     "**Three features of this ranking limit what it can support, and all three are "
     "properties of the screen rather than of the target. First, the margin is "
     "small: folate–STAT3 (−8.67 kcal mol⁻¹) leads folate–KEAP1 (−8.38) by only "
     "0.29 kcal mol⁻¹, which is inside the run-to-run variation of a docking search "
     "and inside the error of the scoring function, so the identity of the top "
     "receptor is not resolved — folate is equally compatible with KEAP1 at this "
     "precision. Second, each combination was docked once, with the Vina default "
     "search and no replicate runs, no seed variation and no second scoring "
     "function, so no score distribution exists and the uncertainty on any single "
     "score cannot be stated. Third, the control-target redocking used a target "
     "with a deep, enclosed ligand pocket, whereas the STAT3 SH2 site is a shallow "
     "surface groove; reproducing a crystal pose in a buried pocket does not "
     "validate a protocol on a surface groove, so the control bounds performance "
     "optimistically for the site actually used.** Folate–STAT3 is therefore a "
     "hypothesis with a rank, not a binding claim — which is precisely the kind of "
     "claim that explicit-solvent dynamics can test."),

    # ---------- C14 in the limitations ----------
    ("Docking used isolated domains and hypothesis-driven boxes, and control-target "
     "redocking failed at rank 1.",
     "Docking used isolated domains and hypothesis-driven boxes, each combination "
     "was docked once with no replicate runs or seed variation, the top margin was "
     "0.29 kcal mol⁻¹, control-target redocking failed at rank 1, and that control "
     "was a buried pocket rather than a surface groove."),
]


def main() -> None:
    text = MS.read_text(encoding="utf-8")
    for i, (old, new) in enumerate(PAIRS, 1):
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"pair {i}: expected 1 occurrence, found {n}\n  {old[:120]}")
        text = text.replace(old, new)
    MS.write_text(text, encoding="utf-8")
    print(f"applied {len(PAIRS)} replacements, all unique")


if __name__ == "__main__":
    main()
