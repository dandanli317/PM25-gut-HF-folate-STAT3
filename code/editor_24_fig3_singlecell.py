#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_24_fig3_singlecell.py -- Figure 3: single-cell localization of the panel.

  A  which cell type carries each gene's highest expression (57 of 59 genes peak
     outside cardiomyocytes)
  B  cardiomyocyte expression of every panel gene, with the 10 nCPM floor
     (27 of 59 stay above it)
  C  the full 59 x 12 matrix, log10 nCPM, genes grouped by their peak cell type

Units are nCPM (normalized counts per million) as delivered by the Human Protein
Atlas single-cell type group table; the dataset is GSE183852, 40,388 healthy
nuclei, and this is a localization result in healthy hearts.

Data  workspace_split/scRNA_data/hpa_all_59genes_expression.json
output  manuscript/figures/fig3_singlecell.png / .pdf  (delivered 171.7 x 181.4 mm, 300 dpi; canvas 163.0 mm, tight bbox)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "workspace_split" / "scRNA_data" / "hpa_all_59genes_expression.json"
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
C = {"dark": "#111111", "grey": "#9E9E9E", "cm": "#B71C1C", "other": "#5A8FB8",
     "accent": "#C97B3C", "shade": "#F2F2F2"}

D = json.loads(SRC.read_text(encoding="utf-8"))
CT = D["cell_types"]
GENES = D["genes"]
N = len(GENES)
print(f"  {N} genes x {len(CT)} cell types; source {D['source'].get('name', '')}")

# ---- per-gene peak cell type
peaks = {}
for g, v in GENES.items():
    peaks[g] = v["primary_ct"]
CM = [v["cardiomyocyte_nCPM"] for v in GENES.values()]
N_NON_CM = sum(1 for p in peaks.values() if p.upper() not in ("CM", "CARDIOMYOCYTE"))
N_CM_ABOVE = sum(1 for x in CM if x >= 10)
print(f"  peak outside cardiomyocytes: {N_NON_CM}/{N} = {100*N_NON_CM/N:.1f}%")
print(f"  cardiomyocyte nCPM >= 10: {N_CM_ABOVE}/{N} = {100*N_CM_ABOVE/N:.1f}%")
assert N_NON_CM == 57, N_NON_CM
assert N_CM_ABOVE == 27, N_CM_ABOVE

fig = plt.figure(figsize=(163.0 * MM, 185 * MM))
gs = GridSpec(2, 2, figure=fig, height_ratios=[0.66, 1.34],
              width_ratios=[1.0, 1.16], hspace=0.36, wspace=0.20,
              left=0.075, right=0.955, top=0.945, bottom=0.085)


def letter(ax, s, dx=-0.16, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


# ===== A: peak cell type ================================================
axA = fig.add_subplot(gs[0, 0])
letter(axA, "A", dx=-0.24)
order = [ct for ct in CT]
cnt = [sum(1 for p in peaks.values() if p == ct) for ct in order]
order = [ct for _, ct in sorted(zip(cnt, order), reverse=True)]
cnt = [sum(1 for p in peaks.values() if p == ct) for ct in order]
xx = np.arange(len(order))
cols = [C["cm"] if ct.upper() in ("CARDIOMYOCYTE",) else C["other"] for ct in order]
axA.bar(xx, cnt, color=cols, edgecolor="none", width=0.66)
axA.set_xticks(xx)
axA.set_xticklabels(order, rotation=40, ha="right", fontsize=5.8)
axA.set_ylabel("genes peaking in each cell type")
axA.set_ylim(0, max(cnt) * 1.30)
for xi, v in zip(xx, cnt):
    if v:
        axA.text(xi, v + max(cnt) * 0.03, str(v), ha="center", fontsize=5.6)
for s in ("top", "right"):
    axA.spines[s].set_visible(False)
# No in-figure notes: the 57-of-59 statistic and the definition of a peak cell
# type are both in the Figure 3 caption.


# ===== B: cardiomyocyte expression =======================================
axB = fig.add_subplot(gs[0, 1])
letter(axB, "B", dx=-0.14)
vals = np.array(sorted(CM))
yy = np.arange(len(vals)) / (len(vals) - 1)
axB.plot(vals, yy, color=C["cm"], lw=1.0)
axB.scatter(vals, yy, s=4.2, color=C["cm"], zorder=3, linewidth=0)
axB.axvline(10, color=C["dark"], lw=0.6, ls=(0, (2, 2)))
axB.set_xscale("symlog", linthresh=1)
axB.set_xlim(0, 1200)
axB.set_ylim(0, 1.0)
axB.set_xlabel("cardiomyocyte expression (nCPM, symlog)")
axB.set_ylabel("fraction of panel genes")
# No in-figure notes: the 27-of-59 statistic and the panel description are in
# the Figure 3 caption.
for s in ("top", "right"):
    axB.spines[s].set_visible(False)
# (panel B description removed; it is in the Figure 3 caption)

# ===== C: the full matrix ===============================================
# Drawn as TWO side-by-side blocks rather than one 59-row strip.  At this
# figure height a single block gives each gene about 1.3 mm of row height while
# a 4.6 pt label needs about 1.6 mm, so the labels overlapped.  Splitting at a
# cell-type group boundary roughly doubles the row height and keeps every gene
# name readable without dropping any.
arr = np.array([GENES[g]["expression"] for g in GENES], float)
genenames = list(GENES)
grp_order, group_sizes = [], []
for ct in CT:
    grp = [g for g in genenames if peaks[g] == ct]
    grp.sort(key=lambda g: -GENES[g]["primary_val"])
    if grp:
        grp_order += grp
        group_sizes.append(len(grp))

# choose the group boundary that splits the 59 genes most evenly, rather than
# the first one past the midpoint (which overshoots badly here, because the
# macrophage, epicardial and neutrophil groups are large)
prefixes, acc = [], 0
for n in group_sizes:
    acc += n
    prefixes.append(acc)
split = min(prefixes, key=lambda p: abs(p - len(grp_order) / 2.0))
blocks = [grp_order[:split], grp_order[split:]]
name_index = {g: i for i, g in enumerate(genenames)}
logarr = np.log10(arr + 0.1)
cmap = LinearSegmentedColormap.from_list("n", ["#FFFFFF", "#C7D8E8", "#5A8FB8",
                                               "#1F5378", "#0B2440"])

subC = gs[1, :].subgridspec(1, 2, wspace=0.18)
axesC = []
im = None
for bi, block in enumerate(blocks):
    ax = fig.add_subplot(subC[0, bi])
    axesC.append(ax)
    if bi == 0:
        letter(ax, "C", dx=-0.16, dy=1.03)
    else:
        # The two blocks are one panel, but side by side with their own row
        # labels each; without this the right-hand block reads as an unlabelled
        # fourth panel.  Marked as a continuation rather than given a new letter.
        ax.text(-0.02, 1.03, "C (cont.)", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=6.8, fontweight="bold")
    im = ax.imshow(logarr[[name_index[g] for g in block]], aspect="auto",
                   cmap=cmap, vmin=0, vmax=np.log10(1200),
                   interpolation="nearest")
    ax.set_xticks(range(len(CT)))
    ax.set_xticklabels(CT, rotation=40, ha="right", fontsize=5.8)
    ax.set_yticks(range(len(block)))
    ax.set_yticklabels(block, fontsize=5.4)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=2, pad=1.5)
    # group separators, computed within this block
    for i in range(1, len(block)):
        if peaks[block[i]] != peaks[block[i - 1]]:
            ax.axhline(i - 0.5, color=C["dark"], lw=0.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

cb = fig.colorbar(im, ax=axesC, fraction=0.020, pad=0.012)
cb.set_label("log₁₀ nCPM", fontsize=5.8)
cb.ax.tick_params(labelsize=5.2)
# No in-figure panel title: the manuscript caption carries the matrix description.

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig3_singlecell.png")
fig.savefig(FIG / "fig3_singlecell.pdf")
print("  wrote", FIG / "fig3_singlecell.png")
print("  wrote", FIG / "fig3_singlecell.pdf")

