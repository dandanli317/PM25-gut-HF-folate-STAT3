#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_18_fig5_energetics.py -- Figure 7: energetics of the interface.

  A  per-residue decomposition of dE_MM for the 15 largest contributors in (2S),
     split into van der Waals and Coulomb.  The bars come from the COMPLETE
     109-residue decomposition (Supplementary Table S3); this panel plots only
     the leading 15, states its coverage, and says it is not summable.
  B  dE_MM time series (exact, unfiltered pair sum) with the 20-50 ns mean
  C  per-residue dE_MM in both runs for the same residues, showing the ranking
     change (Lys685, Tyr686, Phe650, Ala682)

Data  manuscript/supplementary/Supplementary_Table_S3_per_residue.csv
      audit/results/md50_mm_interaction.npz        (2S per-frame exact pair sum)
      audit/results_2R/md50_mm_interaction.npz     (2R)
output  manuscript/figures/fig5_energetics.png / .pdf  (delivered 171.6 x 179.2 mm, 300 dpi; canvas 171.4 mm, tight bbox)
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
RES2R = ROOT / "audit" / "results_2R"
S3 = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S3_per_residue.csv"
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
C = {"S": "#0F4C81", "R": "#B71C1C", "dark": "#111111", "shade": "#EFEFEF",
     "vdw": "#4A6FA5", "coul": "#C97B3C", "grey": "#9E9E9E"}

# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
ROWS = list(csv.DictReader(S3.open(encoding="utf-8")))
assert len(ROWS) == 109, f"expected 109 residues, got {len(ROWS)}"
for r in ROWS:
    for k in ("E_MM_2S", "E_vdW_2S", "E_coul_2S",
              "E_MM_2R", "E_vdW_2R", "E_coul_2R"):
        r[k] = float(r[k])
TOTAL = {"2S": sum(r["E_MM_2S"] for r in ROWS),
         "2R": sum(r["E_MM_2R"] for r in ROWS)}

zS = np.load(RES / "md50_mm_interaction.npz", allow_pickle=True)
zR = np.load(RES2R / "md50_mm_interaction.npz", allow_pickle=True)
TS, ES = zS["time_ns"], zS["e_mm"]
TR, ER = zR["time_ns"], zR["e_mm"]
win = (TS >= 20) & (TS <= 50)
MEAN_S, SD_S = float(ES[win].mean()), float(ES[win].std(ddof=1))

# the two panels that plot subsets must quote the coverage, not assume it
TOP = sorted(ROWS, key=lambda r: r["E_MM_2S"])[:15]
COVER_SUM = sum(r["E_MM_2S"] for r in TOP)
COVER_PCT = 100.0 * COVER_SUM / TOTAL["2S"]

# ranking of every residue under each run (1 = largest contribution)
RANK_S = {r["residue"]: i + 1 for i, r in
          enumerate(sorted(ROWS, key=lambda r: r["E_MM_2S"]))}
RANK_R = {r["residue"]: i + 1 for i, r in
          enumerate(sorted(ROWS, key=lambda r: r["E_MM_2R"]))}

NAMED = ["LYS685", "TYR686", "PHE650", "ALA682"]
sel = {r["residue"] for r in TOP[:12]} | {r["residue"] for r in ROWS
                                         if RANK_R[r["residue"]] <= 8} | set(NAMED)
SEL = sorted((r for r in ROWS if r["residue"] in sel), key=lambda r: r["E_MM_2S"])

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
fig = plt.figure(figsize=(171.4 * MM, 196 * MM))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.35],
              width_ratios=[1.05, 1.0], hspace=0.40, wspace=0.30,
              left=0.135, right=0.985, top=0.935, bottom=0.135)


def letter(ax, s, dx=-0.16, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


# ===== A: per-residue decomposition of the 15 largest ====================
axA = fig.add_subplot(gs[0, 0])
letter(axA, "A", dx=-0.30)
y = np.arange(len(TOP))[::-1]
vdw = [r["E_vdW_2S"] for r in TOP]
coul = [r["E_coul_2S"] for r in TOP]
axA.barh(y, vdw, height=0.66, color=C["vdw"], edgecolor="none",
         label="van der Waals")
axA.barh(y, coul, left=vdw, height=0.66, color=C["coul"], edgecolor="none",
         label="Coulomb")
for yi, r in zip(y, TOP):
    axA.text(r["E_MM_2S"] - 0.7, yi, f"{r['E_MM_2S']:.1f}", va="center",
             ha="right", fontsize=5.5)
axA.axvline(0, color=C["dark"], lw=0.6)
axA.set_yticks(y)
axA.set_yticklabels([r["residue"].capitalize() for r in TOP], fontsize=5.8)
axA.set_xlim(-36, 3)
axA.set_xlabel("kJ mol⁻¹")
axA.tick_params(axis="y", length=0)
for s in ("top", "right"):
    axA.spines[s].set_visible(False)
axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.135), ncol=2,
           handlelength=1.2, columnspacing=1.6)
# The coverage figure (15 of 109 residues, 83.2% of ΔE_MM) and the warning that
# this is a filtered view are both in the Figure 5 caption.

# ===== B: dE_MM time series ==============================================
axB = fig.add_subplot(gs[0, 1])
letter(axB, "B", dx=-0.17)
axB.plot(TS, ES, color=C["S"], lw=0.5, alpha=0.85)
axB.axvspan(20, 50, color=C["shade"], zorder=0)
# the mean and its spread are properties of the production window only, so the
# lines are drawn over that window rather than across the whole trajectory
axB.hlines(MEAN_S, 20, 50, color=C["S"], lw=1.1)
axB.hlines([MEAN_S + SD_S, MEAN_S - SD_S], 20, 50, color=C["S"], lw=0.5,
           ls=(0, (2, 2)))
axB.vlines(20, -460, 60, color=C["dark"], lw=0.6, ls=(0, (2, 2)))
axB.set_xlim(0, 50)
axB.set_ylim(-460, 60)
axB.set_xlabel("time (ns)")
axB.set_ylabel("ΔE_MM (kJ mol⁻¹)")
for s in ("top", "right"):
    axB.spines[s].set_visible(False)
axB.text(15.0, 38, f"20–50 ns mean {MEAN_S:.1f} ± {SD_S:.1f}",
         fontsize=5.8, color=C["S"], ha="center", va="top",
         fontweight="bold")
axB.text(21, -330, "production window", fontsize=5.6, ha="left", va="bottom",
         style="italic", color="#444444")
# (the "(2S) natural · exact, unfiltered pair sum" note is in the caption)

# ===== C: per-residue dE_MM in both runs, ranking change =================
axC = fig.add_subplot(gs[1, :])
letter(axC, "C", dx=-0.075)
yc = np.arange(len(SEL))[::-1]
h = 0.36
axC.barh(yc + h / 2 + 0.01, [r["E_MM_2S"] for r in SEL], height=h,
         color=C["S"], edgecolor="none", label="(2S) natural")
axC.barh(yc - h / 2 - 0.01, [r["E_MM_2R"] for r in SEL], height=h,
         color=C["R"], edgecolor="none", alpha=0.55, label="(2R) control")
axC.axvline(0, color=C["dark"], lw=0.6)
axC.set_yticks(yc)
labels = []
for r in SEL:
    name = r["residue"].capitalize()
    mark = " ●" if r["residue"] in NAMED else ""
    labels.append(name + mark)
axC.set_yticklabels(labels, fontsize=5.9)
axC.tick_params(axis="y", length=0)
axC.set_xlim(-36, 12)
axC.set_xlabel("per-residue ΔE_MM (kJ mol⁻¹)")
for s in ("top", "right"):
    axC.spines[s].set_visible(False)
axC.legend(loc="upper center", bbox_to_anchor=(0.5, -0.105), ncol=2,
           handlelength=1.2, columnspacing=1.6)
# (the note explaining the ● markers and the Lys685 / Ala682 rank changes is in
#  the Figure 5 caption)

# rank annotations on the right
for yi, r in zip(yc, SEL):
    rs, rr = RANK_S[r["residue"]], RANK_R[r["residue"]]
    arrow = "→" if rr > rs else ("←" if rr < rs else "=")
    col = C["R"] if rr > rs else (C["S"] if rr < rs else "#666666")
    axC.text(6.4, yi, f"{rs:>3d} {arrow} {rr:<3d}", fontsize=5.4, va="center",
             ha="left", color=col, family="monospace")
axC.text(6.4, len(SEL) - 0.25, "rank 2S → 2R", fontsize=5.3, va="bottom",
         ha="left", color="#444444", fontweight="bold")

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig5_energetics.png")
fig.savefig(FIG / "fig5_energetics.pdf")
print("  wrote", FIG / "fig5_energetics.png")
print("  wrote", FIG / "fig5_energetics.pdf")
print()
print("  complete decomposition: sum 2S %.2f, sum 2R %.2f kJ/mol"
      % (TOTAL["2S"], TOTAL["2R"]))
print("  top-15 coverage: %.2f kJ/mol = %.1f%%" % (COVER_SUM, COVER_PCT))
print("  dE_MM 20-50 ns mean %.1f +- %.1f (n=%d frames)"
      % (MEAN_S, SD_S, int(win.sum())))
for name in NAMED:
    print("  %-8s 2S %7.2f (rank %3d)   2R %7.2f (rank %3d)"
          % (name, next(r["E_MM_2S"] for r in ROWS if r["residue"] == name),
             RANK_S[name],
             next(r["E_MM_2R"] for r in ROWS if r["residue"] == name),
             RANK_R[name]))
