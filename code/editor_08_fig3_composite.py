#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_08_fig3_composite.py -- rebuild Figure 3 (validation + meta-analysis) in full.

The old Figure 3 was a montage of independently produced images whose panels
disagreed with each other and with the text (panel E alone was fixed-effects,
top-20 and printed p = 0.001 for every gene).  This script draws the whole figure
from the underlying per-gene statistics, in one style, one gene order and one
meta-analysis implementation (audit/scripts/meta_shared.py).

Panels
  A  cross-cohort effect matrix: 59 genes x 5 contrasts (GSE57338 IDCM, ICM and
     pooled HF vs NF; GSE76701; GSE21610), symbol size = |log2FC|, colour = sign,
     ring = BH-FDR < 0.05.  The 8-gene core is flagged at the left.
  B  directional concordance: IDCM vs ICM per-gene log2FC with the identity line.
  C  heterogeneity: distribution of I^2 across the 59 genes.
  D  random-effects forest of the 19 genes reaching BH-FDR < 0.05.

Legends
  panels A and D carry their legends BELOW the axes (anchors -0.055 and
  -0.052 in axes fraction), tuned so each clears the panel's x tick labels
  and the x-axis label by about 7 pt.

outputs
  manuscript/figures/fig2_validation_meta.png / .pdf  (169.2 x 207.9 mm)
  audit/results/fig3_composite_data.csv
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import meta_shared as MS  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "manuscript" / "figures"
OUT = ROOT / "audit" / "results"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 6.4, "axes.linewidth": 0.7, "axes.labelsize": 6.4,
    "xtick.labelsize": 5.8, "ytick.labelsize": 5.2,
    "xtick.direction": "in", "ytick.direction": "out",
    "xtick.major.width": 0.8, "ytick.major.width": 0.6,
    "xtick.minor.visible": True, "xtick.minor.width": 0.5,
    "legend.frameon": False, "legend.fontsize": 5.2,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"up": "#B71C1C", "down": "#0F4C81", "grey": "#8A8A8A",
     "shade": "#EFEFEF", "dark": "#111111", "teal": "#00796B",
     "orange": "#E07B39", "green": "#2E7D32"}

panel = MS.load_panel()
core = MS.load_core()
hubs = MS.load_hubs()
rec = MS.compute(panel)
strat = MS.load_stratified()
coh = MS.load_cohorts()

order = sorted(rec, key=lambda g: rec[g]["theta"])       # most negative at the top
nrow = len(order)
ypos = {g: i for i, g in enumerate(order)}

# consistency gate against the standalone Figure 3E data
ref = OUT / "fig3E_forest_data.csv"
if ref.exists():
    with open(ref, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    diffs = [abs(float(r["theta_random"]) - rec[r["gene"]]["theta"]) for r in rows
             if r["gene"] in rec]
    print(f"  consistency vs fig3E_forest_data.csv: max |dtheta| = {max(diffs):.2e} "
          f"over {len(diffs)} genes")
    # the reference CSV stores 4 decimals, so compare at that precision
    assert max(diffs) < 2e-4, "meta implementations diverged"

# --------------------------------------------------------------------------
# print size 180 mm wide x 230 mm high (Cardiovascular Toxicology full page)
fig = plt.figure(figsize=(7.09, 9.06))
gs = fig.add_gridspec(2, 3, width_ratios=[1.02, 0.56, 0.98],
                      height_ratios=[1.55, 0.72],
                      wspace=0.34, hspace=0.28)
axA = fig.add_subplot(gs[:, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 1])
axD = fig.add_subplot(gs[:, 2])


def letter(ax, s):
    ax._dsh_letter = s
    ax.text(-0.015, 1.02, s, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=11, fontweight="bold")


# ---------------------------------------------------------------- panel A
CONTRASTS = [
    ("IDCM", strat["IDCM_vs_NF"], "82 vs 136"),
    ("ICM", strat["ICM_vs_NF"], "95 vs 136"),
    ("HF", strat["HF_vs_NF"], "177 vs 136"),
    ("76701", coh["GSE76701"], "4 vs 4"),
    ("21610", coh["GSE21610"], "30 vs 8"),
]
xs = np.arange(len(CONTRASTS))
for j, (lab, res, note) in enumerate(CONTRASTS):
    for g in order:
        r = res.get(g)
        if not r:
            continue
        lfc = r.get("log2FC")
        if lfc is None:
            continue
        fdr = r.get("bh_fdr") or r.get("significant_bh")
        sig = bool(r.get("significant_bh"))
        y = ypos[g]
        size = 6 + 62 * min(abs(lfc) / 1.0, 1.0)
        axA.scatter(j, y, s=size, marker="o",
                    facecolor=C["up"] if lfc > 0 else C["down"],
                    edgecolor="black" if sig else "none",
                    linewidths=0.55 if sig else 0, alpha=0.95, zorder=3)
axA.set_xlim(-0.6, len(CONTRASTS) - 0.4)
axA.set_ylim(-0.7, nrow - 0.3)
axA.invert_yaxis()
axA.set_xticks(xs)
labels_two = []
for j, (lab, res, note) in enumerate(CONTRASTS):
    n_sig = sum(1 for r in res.values() if isinstance(r, dict) and r.get("significant_bh"))
    n_g = sum(1 for r in res.values() if isinstance(r, dict) and "log2FC" in r)
    labels_two.append(f"{lab}\n{n_sig}/{n_g}")
axA.set_xticklabels(labels_two, fontsize=5.7, rotation=42, ha="right",
                    rotation_mode="anchor")
axA.set_yticks(range(nrow))
axA.set_yticklabels([f"{'\u25B8 ' if g in core else ''}{g}" for g in order],
                    fontsize=5.8)
for lbl, g in zip(axA.get_yticklabels(), order):
    if g in core:
        lbl.set_fontweight("bold")
axA.set_ylabel("")
axA.grid(axis="y", color=C["shade"], lw=0.45, zorder=0)
axA.legend(handles=[
    Line2D([], [], marker="o", ls="", ms=4.5, mfc=C["up"], mec="none", label="up in HF"),
    Line2D([], [], marker="o", ls="", ms=4.5, mfc=C["down"], mec="none", label="down in HF"),
    Line2D([], [], marker="o", ls="", ms=4.5, mfc="white", mec="black", mew=0.6,
           label="FDR < 0.05"),
    Line2D([], [], marker="o", ls="", ms=2.4, mfc="white", mec=C["grey"], mew=0.6,
           label="large / small |log$_2$FC|")],
    loc="upper center", bbox_to_anchor=(0.5, -0.055), ncol=2, columnspacing=0.6,
    handletextpad=0.25, fontsize=4.8, labelspacing=0.2, borderpad=0.1)
letter(axA, "A")


# ---------------------------------------------------------------- panel B
idcm = strat["IDCM_vs_NF"]
icm = strat["ICM_vs_NF"]
xs_b, ys_b, sig_b, core_b = [], [], [], []
for g in order:
    if g in idcm and g in icm:
        xs_b.append(idcm[g]["log2FC"])
        ys_b.append(icm[g]["log2FC"])
        sig_b.append(idcm[g]["significant_bh"] or icm[g]["significant_bh"])
        core_b.append(g in core)
xs_b, ys_b = np.array(xs_b), np.array(ys_b)
conc = np.mean(np.sign(xs_b) == np.sign(ys_b))
n_conc = int(round(conc * len(xs_b)))
axB.axhline(0, color=C["grey"], lw=0.6, zorder=1)
axB.axvline(0, color=C["grey"], lw=0.6, zorder=1)
lim = max(np.abs(xs_b).max(), np.abs(ys_b).max()) * 1.12
axB.plot([-lim, lim], [-lim, lim], color=C["grey"], lw=0.6, ls=(0, (4, 2)), zorder=1)
axB.fill_between([0, lim], 0, lim, color=C["shade"], zorder=0)
axB.fill_between([-lim, 0], -lim, 0, color=C["shade"], zorder=0)
axB.scatter(xs_b, ys_b, s=np.where(sig_b, 22, 12),
            facecolor=np.where(core_b, C["dark"], "white"),
            edgecolor="black" if True else C["grey"], linewidth=0.6, zorder=3,
            alpha=0.9)
axB.set_xlim(-lim, lim)
axB.set_ylim(-lim, lim)
axB.set_xlabel("log$_2$ fold change,\nIDCM vs NF")
axB.set_ylabel("log$_2$ fold change,\nICM vs NF")
axB.set_aspect("equal")
# Ticks must stay inside the limits: the default locator put ticks at +-1.5 while
# the axes stop at +-1.1, and matplotlib still draws the labels of off-range ticks,
# so "1.5" floated above the box (over the panel letter) and "-1.5" below it.
axB.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
# The summary statistic goes in the empty lower-right corner of the scatter (no gene
# falls there) rather than below the axis, where it collided with the x label.  Kept
# on two lines because the panel is narrower than the one-line string.
axB.text(0.97, 0.03, f"concordant\n{n_conc}/{len(xs_b)} = {100 * conc:.0f}%",
         transform=axB.transAxes, ha="right", va="bottom", fontsize=6.0)
letter(axB, "B")

# ---------------------------------------------------------------- panel C
i2 = np.array([rec[g]["I2"] for g in order])
sig_mask = np.array([rec[g]["fdr"] < 0.05 for g in order])
axC.hist([i2[sig_mask], i2[~sig_mask]], bins=np.arange(0, 105, 10),
         stacked=True, color=[C["dark"], C["grey"]], edgecolor="white",
         linewidth=0.5, rwidth=0.86, zorder=3)
axC.set_xlabel("I$^2$ (%)")
axC.set_ylabel("genes")
axC.set_xlim(0, 100)
axC.text(0.975, 0.60, f"median {np.median(i2):.0f}%",
         transform=axC.transAxes, ha="right", va="center", fontsize=6.8)
axC.legend(handles=[Patch(facecolor=C["dark"], label="FDR < 0.05"),
                    Patch(facecolor=C["grey"], label="not significant")],
           loc="upper right", handlelength=1.0, fontsize=6.2)
letter(axC, "C")

# ---------------------------------------------------------------- panel D (forest)
shown = [g for g in rec if rec[g]["fdr"] < 0.05]
shown.sort(key=lambda g: rec[g]["theta"])
COHCOL = {"GSE57338": C["down"], "GSE76701": C["orange"], "GSE21610": C["green"]}
OFF = {"GSE57338": -0.24, "GSE76701": 0.0, "GSE21610": 0.24}
MARK = {"GSE57338": "o", "GSE76701": "s", "GSE21610": "^"}
for y, g in enumerate(shown):
    r = rec[g]
    for name, (b, s) in r["cohorts"].items():
        yy = y + OFF[name]
        axD.plot([b - 1.96 * s, b + 1.96 * s], [yy, yy], color=COHCOL[name],
                 lw=0.5, alpha=0.75, solid_capstyle="butt", zorder=2)
        axD.plot(b, yy, MARK[name], ms=2.7, mfc=COHCOL[name], mec="white",
                 mew=0.25, zorder=3)
    lo, hi = r["theta"] - 1.96 * r["se"], r["theta"] + 1.96 * r["se"]
    is_core = g in core
    axD.plot([lo, hi], [y, y], color=C["dark"] if is_core else C["grey"],
             lw=1.1 if is_core else 0.7, zorder=4, solid_capstyle="butt")
    axD.plot(r["theta"], y, "D", ms=4.0 if is_core else 3.0,
             mfc=C["dark"] if is_core else "white",
             mec=C["dark"] if is_core else C["grey"], mew=0.8, zorder=5)
axD.axvline(0, color="black", lw=0.7, zorder=1)
axD.set_yticks(range(len(shown)))
axD.set_yticklabels([f"{g}{' \u2020' if g in hubs else ''}" for g in shown],
                    fontsize=5.9)
for lbl, g in zip(axD.get_yticklabels(), shown):
    if g in core:
        lbl.set_fontweight("bold")
axD.yaxis.tick_right()
axD.tick_params(axis="y", labelright=True, pad=1.5, length=0)
axD.set_ylim(-0.75, len(shown) - 0.25)
axD.invert_yaxis()
axD.set_xlabel("log$_2$ fold change, pooled (95% CI)")
axD.grid(axis="x", color=C["shade"], lw=0.55, zorder=0)
letter(axD, "D")
axD.legend(handles=[Line2D([], [], marker=MARK[k], ls="", ms=2.6,
                           mfc=COHCOL[k], mec="white", mew=0.25,
                           label=f"{k} ({coh[k]['__note__']})") for k in MARK]
           + [Line2D([], [], marker="D", ls="", ms=4.0, mfc=C["dark"],
                     mec=C["dark"], label="combined (core gene)"),
              Line2D([], [], marker="D", ls="", ms=3.0, mfc="white",
                     mec=C["grey"], label="combined"),
              Line2D([], [], ls="", marker="", label="\u2020 network hub")],
           loc="upper left", bbox_to_anchor=(0.0, -0.052), ncol=2,
           columnspacing=0.8, handletextpad=0.35, labelspacing=0.3)

# No in-figure A/B/C/D description: every panel is described in the manuscript
# caption of Figure 2, so repeating it inside the figure only duplicates it.

for ext in ("png", "pdf"):
    keep_ticks_in_range(fig)
    fig.savefig(FIG / f"fig2_validation_meta.{ext}", bbox_inches="tight")
plt.close(fig)
print(f"  wrote {FIG / 'fig2_validation_meta.png'} and .pdf")

with open(OUT / "fig3_composite_data.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "in_core", "hub", "theta_random", "ci_low", "ci_high",
                "fdr", "I2_pct", "log2FC_IDCM", "log2FC_ICM", "log2FC_HFpooled",
                "fdr_IDCM", "fdr_ICM", "fdr_HFpooled",
                "log2FC_GSE76701", "fdr_GSE76701", "log2FC_GSE21610", "fdr_GSE21610"])
    for g in order:
        r = rec[g]
        def s(d, key):
            v = d.get(g, {}).get(key) if isinstance(d.get(g), dict) else None
            return round(float(v), 4) if isinstance(v, (int, float)) else ""
        w.writerow([g, int(g in core), int(g in hubs), round(r["theta"], 4),
                    round(r["theta"] - 1.96 * r["se"], 4),
                    round(r["theta"] + 1.96 * r["se"], 4),
                    f"{r['fdr']:.3e}", round(r["I2"], 1),
                    s(strat["IDCM_vs_NF"], "log2FC"), s(strat["ICM_vs_NF"], "log2FC"),
                    s(strat["HF_vs_NF"], "log2FC"),
                    s(strat["IDCM_vs_NF"], "bh_fdr"), s(strat["ICM_vs_NF"], "bh_fdr"),
                    s(strat["HF_vs_NF"], "bh_fdr"),
                    s(coh["GSE76701"], "log2FC"), s(coh["GSE76701"], "bh_fdr"),
                    s(coh["GSE21610"], "log2FC"), s(coh["GSE21610"], "bh_fdr")])
print(f"  wrote {OUT / 'fig3_composite_data.csv'}")
print(f"  concordance IDCM vs ICM: {n_conc}/{len(xs_b)} = {100 * conc:.0f}%")
print(f"  I2 median {np.median(i2):.0f}% (range {i2.min():.0f}-{i2.max():.0f})")



