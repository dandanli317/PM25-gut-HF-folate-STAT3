#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_09_supp_figures.py -- build the supplementary artefacts that the
manuscript promises, so that no "Supplementary Fig./Table Sn" is left without a
file (the defect that had to be fixed once already for Supplementary Table S1).

Produces
  Supplementary Figure S3   docking score matrix for all 96 receptor-ligand
                            combinations, including the 24 failed AhR/FOXO3 runs
                            (main Figure 5A deliberately plots only the 48 that
                            succeeded)
  Supplementary Table  S2   cohort-level limma results for the panel genes in all
                            five contrasts (GSE57338 IDCM/ICM/pooled, GSE76701,
                            GSE21610)
  Supplementary Table  S3   per-residue interaction energies and occupancies for
                            both MD runs

The other supplementary items already exist and are not regenerated here:
  Fig. S1  medical MD quality control        manuscript/figures/Supplementary_Figure_S1_simulation_quality_control.png
  Fig. S2  contact / H-bond occupancy        manuscript/figures/Supplementary_Figure_S2_contacts_hbonds.png
  Fig. S4  full-size forest + value table    manuscript/figures/Supplementary_Figure_S4_forest_fullsize.png
  Table S1 59-gene per-gene evidence         audit/results/Supplementary_Table_S1_59genes.csv
  Table S4 gmx_MMPBSA inputs                 gromacs_50ns/mmpbsa_2S/
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import meta_shared as MS  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "manuscript" / "figures"
RES = ROOT / "audit" / "results"
OUT = ROOT / "manuscript" / "supplementary"
OUT.mkdir(parents=True, exist_ok=True)
DATA = ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission" / "datasets"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 7, "axes.linewidth": 0.7, "axes.labelsize": 7,
    "xtick.labelsize": 6.2, "ytick.labelsize": 6.2,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "legend.fontsize": 6,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"up": "#B71C1C", "down": "#0F4C81", "grey": "#9E9E9E", "dark": "#111111",
     "shade": "#EFEFEF", "orange": "#E07B39"}

# ==========================================================================
# Supplementary Figure S3: docking matrix including the failed runs
# ==========================================================================
rows = list(csv.DictReader(
    open(ROOT / "audit" / "corrected" / "vina_docking_full_results.original96.tsv",
         encoding="utf-8"), delimiter="\t"))
OK = {(r["Receptor"], r["Ligand"]): float(r["Best_Affinity_kcal_mol"])
      for r in rows if r["Docking_Status"] == "ok"}
FAILED = {(r["Receptor"], r["Ligand"]) for r in rows if r["Docking_Status"] != "ok"}

# four structures produced poses, four returned no output modes; the first four are
# ordered by folate score, the empty ones follow
rec_ok = sorted({x for (x, _) in OK}, key=lambda x: OK.get((x, "folate"), 0.0))
rec_fail = sorted({x for (x, _) in FAILED} - set(rec_ok))
rec = rec_ok + rec_fail
lig = [l for l in ("folate", "cholic_acid", "resveratrol", "indole_3_propionic", "aspirin",
                   "lactic_acid", "indole", "GABA", "butyric_acid", "propionic_acid",
                   "acetic_acid", "hydrogen_sulfide")]

n_fail = len(FAILED)
fig, ax = plt.subplots(figsize=(6.9, 3.0))
for j, l in enumerate(lig):
    for i, x in enumerate(rec):
        if (x, l) in FAILED:
            ax.scatter(j, i, marker="x", s=9, color=C["grey"], lw=0.6, zorder=2)
        else:
            v = OK[(x, l)]
            ax.scatter(j, i, s=8 + 62 * min(abs(v) / 9.0, 1.0),
                       c=[plt.cm.Blues(min(1.0, abs(v) / 9.0))],
                       edgecolor="black", linewidth=0.35, zorder=3)
            # values are tabulated (Supplementary Table S3 of the docking set and
            # main Table) rather than printed inside the bubbles, which collide
            # with the row labels at this width
ax.set_xticks(range(len(lig)))
ax.set_xticklabels([l.replace("_", " ") for l in lig], rotation=42, ha="right",
                   fontsize=6)
ax.set_yticks(range(len(rec)))
ax.set_yticklabels(rec, fontsize=6.4)
ax.set_xlim(-0.6, len(lig) - 0.4)
ax.set_ylim(-0.6, len(rec) - 0.4)
ax.invert_yaxis()
ax.grid(color=C["shade"], lw=0.4, zorder=0)
ax.set_xlabel("microbial metabolite / comparator ligand")
ax.set_ylabel("receptor")
ax.text(1.005, 0.5, f"{len(rows) - n_fail} of {len(rows)} combinations\n"
                    f"docked successfully;\n{n_fail} failed (×)",
        transform=ax.transAxes, va="center", fontsize=6.2)
# No panel letter: S3 is a single-panel figure and the caption already names it.
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"Supplementary_Figure_S3_docking_matrix.{ext}")
plt.close(fig)
print(f"  wrote {FIG / 'Supplementary_Figure_S3_docking_matrix.png'}"
      f"  ({len(rows)} combinations, {n_fail} failed)")

# ==========================================================================
# Supplementary Table S2: cohort-level limma results
# ==========================================================================
strat = MS.load_stratified()
coh = MS.load_cohorts()
panel = MS.load_panel()
CONTRASTS = [("GSE57338_IDCM_vs_NF", strat["IDCM_vs_NF"]),
             ("GSE57338_ICM_vs_NF", strat["ICM_vs_NF"]),
             ("GSE57338_HF_vs_NF", strat["HF_vs_NF"]),
             ("GSE76701_HF_vs_NF", coh["GSE76701"]),
             ("GSE21610_NF_vs_preLVAD", coh["GSE21610"])]
head = ["gene"] + [f"{name}_{k}" for name, _ in CONTRASTS
                   for k in ("log2FC", "t", "p", "fdr")]
with open(OUT / "Supplementary_Table_S2_cohort_limma.csv", "w", newline="",
          encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(head)
    for g in sorted(panel):
        row = [g]
        for _, res in CONTRASTS:
            r = res.get(g) if isinstance(res.get(g), dict) else None
            if not r or "log2FC" not in r:
                row += ["", "", "", ""]
            else:
                fdr = r.get("bh_fdr")
                if fdr is None:
                    fdr = r.get("significant_bh")
                row += [round(float(r["log2FC"]), 4),
                        round(float(r.get("t_statistic", float("nan"))), 4),
                        f"{float(r.get('p_value', float('nan'))):.3e}",
                        (f"{float(fdr):.3e}" if isinstance(fdr, (int, float))
                         else str(fdr))]
        w.writerow(row)
print(f"  wrote {OUT / 'Supplementary_Table_S2_cohort_limma.csv'}")

# ==========================================================================
# Supplementary Table S3: per-residue energies and occupancies, both runs
# ==========================================================================
runs = {"2S": RES, "2R": ROOT / "audit" / "results_2R"}
mm = {k: {r["residue"]: r for r in
          json.loads((v / "md50_mm_interaction.json").read_text(encoding="utf-8"))["per_residue"]}
      for k, v in runs.items()}
met = {k: json.loads((v / "md50_metrics.json").read_text(encoding="utf-8"))["window"]
       for k, v in runs.items()}
labels = met["2S"]["residue_labels"]
with open(OUT / "Supplementary_Table_S3_per_residue.csv", "w", newline="",
          encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["residue", "residue_1_based",
                "contact_pct_2S", "hbond_pct_2S", "E_MM_2S", "E_vdW_2S", "E_coul_2S",
                "contact_pct_2R", "hbond_pct_2R", "E_MM_2R", "E_vdW_2R", "E_coul_2R"])
    for i, lab in enumerate(labels):
        nfr_s = met["2S"]["n_frames"]
        nfr_r = met["2R"]["n_frames"]
        w.writerow([
            lab, int(lab[3:]) - 579,
            round(met["2S"]["residue_contact_freq_pct"][i], 1),
            round(100.0 * met["2S"]["residue_hbond_frames"][i] / nfr_s, 1),
            round(mm["2S"].get(lab, {}).get("E_MM_kJ", 0.0), 2),
            round(mm["2S"].get(lab, {}).get("E_vdw_kJ", 0.0), 2),
            round(mm["2S"].get(lab, {}).get("E_coul_kJ", 0.0), 2),
            round(met["2R"]["residue_contact_freq_pct"][i], 1),
            round(100.0 * met["2R"]["residue_hbond_frames"][i] / nfr_r, 1),
            round(mm["2R"].get(lab, {}).get("E_MM_kJ", 0.0), 2),
            round(mm["2R"].get(lab, {}).get("E_vdw_kJ", 0.0), 2),
            round(mm["2R"].get(lab, {}).get("E_coul_kJ", 0.0), 2)])
print(f"  wrote {OUT / 'Supplementary_Table_S3_per_residue.csv'}")
