#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_19_fig4_docking.py -- Figure 5: docking screen and the reliability ceiling.

  A  binding-score matrix for the 48 successful receptor-ligand combinations
  B  control-target redocking: Vina pose rank against RMSD to the crystal pose
  C  drug-likeness of the two docked metabolites that were assessed

The 24 AhR and FOXO3 entries are 0.00 placeholders from failed runs; they are
marked, never ranked.  Panel C states its coverage (2 of the 12 docked
metabolites) rather than implying a full ADMET screen.

Data  audit/corrected/vina_docking_full_results.original96.tsv
      workspace_split/redocking_validation/redocking_{rmsd_results,vina_scores}.csv
      workspace_split/admet-analysis/admet_data.json
      audit/results/admet_audit.json
output  manuscript/figures/fig4_docking.png / .pdf  (delivered 171.4 x 159.7 mm, 300 dpi; canvas 172.3 mm, tight bbox)
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
RES = ROOT / "audit" / "results"
FIG = ROOT / "manuscript" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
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
C = {"dark": "#111111", "grey": "#9E9E9E", "shade": "#EFEFEF",
     "pass": "#2E7D32", "fail": "#B71C1C", "best": "#B71C1C",
     "accent": "#0F4C81"}

# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
rows = list(csv.DictReader(
    (ROOT / "audit" / "corrected" / "vina_docking_full_results.original96.tsv")
    .open(encoding="utf-8"), delimiter="\t"))
# The eight target structures of the original screen. The four that produced poses come
# first, ordered by their folate score; the four that returned no output modes follow.
REC = ["STAT3", "PPARG", "NFKB1", "TP53", "AHR", "FOXO3", "SP1", "GATA4"]
REC_LABEL = {"STAT3": "STAT3 SH2", "PPARG": "PPARγ LBD", "NFKB1": "NF-κB p50/p65",
             "TP53": "p53 DNA-binding", "AHR": "AhR PAS-B", "FOXO3": "FOXO3 Forkhead",
             "SP1": "Sp1 zinc finger", "GATA4": "GATA4 zinc finger"}
LIG = ["folate", "cholic_acid", "resveratrol", "indole_3_propionic", "aspirin",
       "lactic_acid", "indole", "GABA", "butyric_acid", "propionic_acid",
       "acetic_acid", "hydrogen_sulfide"]
LIG_LABEL = {"folate": "folate", "cholic_acid": "cholic acid",
             "resveratrol": "resveratrol", "indole_3_propionic": "indole-3-propionic",
             "aspirin": "aspirin", "lactic_acid": "lactic acid", "indole": "indole",
             "GABA": "GABA", "butyric_acid": "butyric acid",
             "propionic_acid": "propionic acid", "acetic_acid": "acetic acid",
             "hydrogen_sulfide": "H₂S"}

SCORE = {}
FAILED = set()
for r in rows:
    raw = (r.get("Best_Affinity_kcal_mol") or "").strip()
    status = (r.get("Docking_Status") or "").strip()
    key = (r["Receptor"], r["Ligand"])
    if raw in ("", "N/A", "NA") or status != "ok":
        FAILED.add(key)
        continue
    SCORE[key] = float(raw)
assert len(SCORE) == 48 and len(FAILED) == 48, (len(SCORE), len(FAILED))
BEST = min(SCORE.items(), key=lambda kv: kv[1])

rd = list(csv.DictReader(
    (WS / "redocking_validation" / "redocking_rmsd_results.csv").open(encoding="utf-8")))
POSE = [int(r["Pose"]) for r in rd]
RMSD = [float(r["RMSD_A"]) for r in rd]

admet = json.loads(
    (WS / "admet-analysis" / "admet_data.json").read_text(encoding="utf-8"))
audit = json.loads((RES / "admet_audit.json").read_text(encoding="utf-8"))
FA = next(c for c in admet if "叶酸" in c["name"])
CA = next(c for c in admet if "胆酸" in c["name"])

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
fig = plt.figure(figsize=(170.4 * MM, 178 * MM))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.28, 0.92],
              width_ratios=[1.28, 0.95], hspace=0.46, wspace=0.24,
              left=0.115, right=0.975, top=0.945, bottom=0.115)


def letter(ax, s, dx=-0.115, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


# ===== A: score matrix ====================================================
axA = fig.add_subplot(gs[0, 0])
letter(axA, "A", dx=-0.24)
cmap = LinearSegmentedColormap.from_list(
    "vina", ["#0F4C81", "#4A7FB5", "#F2F2F2"])
vmax = max(SCORE.values())
vmin = min(SCORE.values())
for i, rec in enumerate(REC):
    for j, lig in enumerate(LIG):
        key = (rec, lig)
        if key in FAILED:
            axA.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1,
                                    facecolor="#F7F7F7", edgecolor="white",
                                    linewidth=0.6))
            axA.text(j, i, "×", ha="center", va="center", fontsize=6.4,
                     color=C["grey"])
            continue
        v = SCORE[key]
        axA.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1,
                                facecolor=cmap((v - vmin) / (vmax - vmin)),
                                edgecolor="white", linewidth=0.6))
        dark = v < -6.0
        axA.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=4.9,
                 color="white" if dark else "#222222")
        if key == BEST[0]:
            axA.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False,
                                    edgecolor=C["best"], linewidth=1.4))
            axA.text(j, i - 0.34, "best", ha="center", va="center",
                     fontsize=4.6, color="white", fontweight="bold")
axA.set_xlim(-0.5, len(LIG) - 0.5)
axA.set_ylim(len(REC) - 0.5, -0.5)
axA.set_xticks(range(len(LIG)))
axA.set_xticklabels([LIG_LABEL[l] for l in LIG], rotation=42, ha="right",
                    fontsize=5.8)
axA.set_yticks(range(len(REC)))
axA.set_yticklabels([REC_LABEL[r] for r in REC], fontsize=6.0)
axA.tick_params(length=0)
for s in ("top", "right", "left", "bottom"):
    axA.spines[s].set_visible(False)
axA.axhline(3.5, color=C["dark"], lw=0.8)   # after the four rows that produced poses
# (the "0.00 placeholders" note was removed: it was also factually wrong — the
#  shipped table records those runs as N/A with status FAILED_no_vina_output_modes,
#  and the caption now says so)
# No in-figure panel title: the manuscript caption carries the score-matrix
# description (unit, how many of the 72 combinations succeeded, and the best pair).

# ===== B: redocking ======================================================
axB = fig.add_subplot(gs[0, 1])
letter(axB, "B", dx=-0.16)
axB.axhspan(0, 2.0, color="#E8F1E4", zorder=0)
axB.axhline(2.0, color=C["pass"], lw=0.8, ls=(0, (3, 2)))
for p, rmsd in zip(POSE, RMSD):
    ok = rmsd <= 2.0 and p != 1
    marginal = 2.0 < rmsd <= 2.1 and p != 1
    axB.scatter(p, rmsd, s=22, zorder=3,
                color=C["pass"] if ok else (C.get("warn", "#E07B39") if marginal
                                            else C["fail"]),
                marker="o" if ok or not marginal else "s",
                edgecolor="white", linewidth=0.5)
n_within = sum(1 for r in RMSD if r <= 2.0)
axB.annotate(f"rank 1: {RMSD[0]:.2f} Å\n(top-1 criterion fails)",
             xy=(1, RMSD[0]), xytext=(2.1, 3.55), fontsize=5.8,
             color=C["fail"], fontweight="bold",
             arrowprops=dict(arrowstyle="-", color=C["fail"], lw=0.6))
if len(RMSD) > 1:
    axB.annotate(f"rank 2: {RMSD[1]:.2f} Å (marginal)",
                 xy=(2, RMSD[1]), xytext=(2.3, 2.62), fontsize=5.4,
                 color="#E07B39",
                 arrowprops=dict(arrowstyle="-", color="#E07B39", lw=0.5))
axB.annotate(f"{n_within} of 10 poses within 2 Å\n(ranks 3–5: 1.35–1.79 Å)",
             xy=(4, RMSD[3]), xytext=(4.3, 3.05), fontsize=5.6,
             color=C["pass"], arrowprops=dict(arrowstyle="-", color=C["pass"],
                                              lw=0.6))
# score-versus-RMSD rank correlation over the poses that were scored
try:
    from scipy.stats import spearmanr
    sc = {}
    for r in csv.DictReader(
            (WS / "redocking_validation" / "redocking_vina_scores.csv")
            .open(encoding="utf-8")):
        m = (r.get("Mode") or r.get("Pose") or "").strip()
        a = (r.get("Affinity_kcal_per_mol") or r.get("Score") or "").strip()
        if m and a:
            sc[int(m)] = float(a)
    common = [p for p in POSE if p in sc]
    if len(common) >= 4:
        rho, pval = spearmanr([sc[p] for p in common],
                              [RMSD[POSE.index(p)] for p in common])
        # the first-five-pose subset gives a much stronger (and misleading)
        # correlation, so both are worth showing rather than only the flattering one
        first5 = [p for p in common if p <= 5]
        sub = ""
        if len(first5) >= 4:
            r5, p5 = spearmanr([sc[p] for p in first5],
                               [RMSD[POSE.index(p)] for p in first5])
            sub = f"; poses 1–5 only: ρ = {r5:+.2f} (p = {p5:.3f})"
        # the values are reported in the caption, not drawn in the panel
        print(f"  Spearman rho = {rho:+.3f} (p = {pval:.4f}) over {len(common)} poses"
              + (f"; first 5: {r5:+.3f} (p = {p5:.4f})" if len(first5) >= 4 else ""))
except Exception as exc:                                   # pragma: no cover
    print(f"  (Spearman annotation skipped: {exc})")
axB.set_xlabel("Vina pose rank")
axB.set_ylabel("RMSD to crystal pose (Å)")
axB.set_xlim(0.4, 10.6)
axB.set_ylim(0, 4.2)
axB.set_xticks(range(1, 11))
for s in ("top", "right"):
    axB.spines[s].set_visible(False)
# (the "rosiglitazone → PPARγ (2PRG), 10 poses over 25 heavy atoms" note is in
#  the Figure 4 caption, so it is not repeated under the panel)

# ===== C: drug-likeness ==================================================
axC = fig.add_subplot(gs[1, :])
letter(axC, "C", dx=-0.055)
axC.set_axis_off()
axC.set_xlim(0, 1)
axC.set_ylim(0, 1)

FILTERS = ["Lipinski", "Veber", "Ghose", "Muegge"]
x0, x1 = 0.20, 0.60
axC.text(0.015, 0.88, "drug-likeness", fontsize=6.6, fontweight="bold",
         va="center")
axC.text(x0, 0.88, "folic acid", fontsize=6.4, ha="center", va="center",
         fontweight="bold", color=C["fail"])
axC.text(x1, 0.88, "cholic acid", fontsize=6.4, ha="center", va="center",
         fontweight="bold", color=C["pass"])
axC.plot([0.0, 0.98], [0.78, 0.78], color=C["dark"], lw=0.6)
for k, f in enumerate(FILTERS):
    yy = 0.62 - k * 0.155
    axC.text(0.015, yy, f, fontsize=6.0, va="center")
    for xx, cmp_, col in ((x0, FA, C["fail"]), (x1, CA, C["pass"])):
        info = cmp_["filters"][f]
        n = info["violations"]
        txt = "pass" if info["pass"] else f"fail ({n})"
        axC.text(xx, yy, txt, fontsize=6.0, ha="center", va="center",
                 color=C["pass"] if info["pass"] else C["fail"],
                 fontweight="normal" if info["pass"] else "bold")
yy = 0.62 - 4 * 0.155
axC.text(0.015, yy, "QED", fontsize=6.0, va="center")
for xx, cmp_, ok in ((x0, FA, False), (x1, CA, True)):
    axC.text(xx, yy, f"{cmp_['qed']:.2f}", fontsize=6.0, ha="center",
             va="center", color=C["pass"] if ok else C["fail"],
             fontweight="bold")

axC.text(0.66, 0.62, "folic acid violates three of four filters:", fontsize=6.0,
         va="center", fontweight="bold")
for k, s in enumerate(("H-bond donors 6 > 5",
                       "H-bond acceptors 11 > 10",
                       "TPSA 209 > 140 Å²")):
    axC.text(0.68, 0.49 - k * 0.11, f"· {s}", fontsize=5.9, va="center")
# (the "only N of M docked metabolites were screened" caveat is in the caption)

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig4_docking.png")
fig.savefig(FIG / "fig4_docking.pdf")
print("  wrote", FIG / "fig4_docking.png")
print("  wrote", FIG / "fig4_docking.pdf")
print()
print("  successful %d, failed %d, best %s %s = %.2f kcal/mol"
      % (len(SCORE), len(FAILED), BEST[0][0], BEST[0][1], BEST[1]))
print("  redocking: rank1 %.2f A, ranks 3-5 %s"
      % (RMSD[0], [RMSD[i] for i in (2, 3, 4)]))
print("  folate QED %.2f, filter fails %d; cholic acid QED %.2f, fails %d"
      % (FA["qed"], FA["total_filter_fails"], CA["qed"], CA["total_filter_fails"]))
