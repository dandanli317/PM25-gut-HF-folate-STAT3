# Analysis and figure code

Every script that generates a figure or a reported number in this manuscript is here,
`167` Python files in total. Nothing in the paper was produced by code that is not in
this directory.

## The fifteen figure scripts

| Output | Script |
|---|---|
| Figure 1 | `editor_23_fig1_discovery.py` |
| Figure 2 | `editor_08_fig3_composite.py` |
| Figure 3 | `editor_24_fig3_singlecell.py` |
| Figure 4 | `editor_19_fig5_docking.py` |
| Figure 5 | `editor_18_fig7_energetics.py` |
| Figure 7 | `editor_17_fig8_mmgbsa.py` |
| Figure 6 | `editor_13_fig_criteria.py` |
| Figure 8 | `editor_20_fig10_framework.py` |
| Supplementary Figure S1, S2 | `md50_05_figures.py` |
| Supplementary Figure S3 | `editor_09_supp_figures.py` |
| Supplementary Figure S4 | `editor_07_fig_forest.py` |
| Supplementary Figure S5 | `editor_25_fig_s5_retention.py` |
| Supplementary Figure S6 | `editor_26_fig_s6_2dmap.py` |
| Supplementary Figure S7 | `editor_27_fig_s7_dynamics.py` |

`figure_ticks.py` is imported by the figure scripts; it removes tick values that fall
outside a panel's axis limits.

## The table-building scripts

| Output | Script |
|---|---|
| Supplementary Table S1 | `review_fix_06_s1_core_columns.py` |
| Supplementary Table S2 | `editor_09_supp_figures.py` |
| Supplementary Table S3 | `review_fix_05_s3_hbond.py` |
| Supplementary Table S5 | `editor_04_meta_variants.py` |
| Supplementary Table S6 | `review_fix_07_mmgbsa_uncertainty.py` |
| Supplementary Table S7 | `build_s7_docking_table.py` |
| Supplementary Data SD1 | `review_fix_11_primary_gene_lists.py` |

The MD metrics behind Table 3 and Supplementary Figures S1 and S2 come from the
`md50_0*.py` series, which reads the trajectories and writes the per-frame series
those scripts then consume.

## Running them

The scripts expect the project layout they were written in, with a workspace root
holding `workspace_split/` (public dataset exports), `audit/results/` (per-frame MD
series) and `manuscript/`. They are shipped for inspection and for reproduction from
the deposited trajectories, not as a turnkey package: paths are absolute-relative to
that root. Each script writes its output into `manuscript/figures/` or
`manuscript/supplementary/` and prints what it wrote.

Python 3.14 with matplotlib, numpy, scipy, mdtraj 1.11.1, RDKit and Pillow. The
molecular dynamics used GROMACS 2026.3. `gmx_MMPBSA` was not used: Methods Section 2.5
records that the identical MM-GBSA model was implemented natively instead, so the
end-point numbers come from the shipped Python code, not from that package.
