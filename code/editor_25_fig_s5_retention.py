#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_25_fig_s5_retention.py -- Supplementary Figure S5: ligand retention.

This is the material that used to be main Figure 6.  It is supporting evidence
(the ligand does not leave the groove), so it belongs in the supplement now that
the main figure list is capped at eight.

  A  ligand displacement RMSD (no ligand fit)
  B  ligand centre-of-mass drift
  C  minimum protein-ligand distance
  D  protein atoms within 4.5 Å of the ligand
  E  protein-ligand hydrogen bonds per frame (Baker-Hubbard)

All five panels share the same time axis; the 10 ps sampling is the native
trajectory stride and the 20-50 ns production window is shaded.

Data  audit/results/md50_series.npz , audit/results_2R/md50_series.npz
output  manuscript/figures/Supplementary_Figure_S5_ligand_retention.png / .pdf
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MaxNLocator  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
RES2R = ROOT / "audit" / "results_2R"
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
C = {"S": "#0F4C81", "R": "#B71C1C", "dark": "#111111", "shade": "#EFEFEF"}

Z = {"2S": np.load(RES / "md50_series.npz", allow_pickle=True),
     "2R": np.load(RES2R / "md50_series.npz", allow_pickle=True)}
WIN = (20.0, 50.0)

# NOTE the column names in md50_series.npz are not self-explanatory and two of
# them are easy to swap: lig_rmsd is the displacement RMSD quoted in Table 3
# (4.85 / 2.81 A) and lig_disp is the centre-of-mass drift (3.02 / 1.90 A).
# com_dist, in contrast, is the ligand-to-protein centre-of-mass DISTANCE
# (~10-12 A), which is not a drift and is not plotted.
PANELS = [
    ("lig_rmsd", "A", "displacement RMSD (Å)", "no ligand fit", True),
    ("lig_disp", "B", "centre-of-mass\ndrift (Å)", "from the starting pose",
     True),
    ("mind", "C", "min. protein–ligand\ndistance (Å)", "heavy atoms", False),
    ("ncont", "D", "protein atoms ≤ 4.5 Å", "any ligand heavy atom",
     False),
    ("hbonds", "E", "protein–ligand\nH-bonds per frame", "Baker–Hubbard",
     False),
]

fig = plt.figure(figsize=(180 * MM, 205 * MM))
gs = GridSpec(5, 1, figure=fig, hspace=0.30, left=0.095, right=0.985,
              top=0.955, bottom=0.065)


def letter(ax, s):
    ax.text(-0.085, 1.02, s, transform=ax.transAxes, fontsize=9.0,
            fontweight="bold", va="bottom", ha="left")


for k, (key, lab, ylab, note, running) in enumerate(PANELS):
    ax = fig.add_subplot(gs[k])
    letter(ax, lab)
    ax.axvspan(*WIN, color=C["shade"], zorder=0)
    for tag, col, ms in (("S", C["S"], 0.55), ("R", C["R"], 0.55)):
        z = Z["2S" if tag == "S" else "2R"]
        t = z["time_ns"]
        v = np.asarray(z[key], float)
        if running:                      # 0.5 ns running mean, native 10 ps
            w = 50
            v = np.convolve(v, np.ones(w) / w, mode="same")
        ax.plot(t, v, color=col, lw=ms, alpha=0.9,
                label="(2S) natural" if tag == "S" else "(2R) control")
    ax.set_xlim(0, 50)
    # Ticks must lie inside the view interval: the auto locator left ticks outside
    # ylim and matplotlib draws the labels of off-range ticks anyway, outside the
    # axes, so the bottom label of one panel collided with the top label of the
    # panel below.  Force the limits first, then keep only in-range nice values.
    ax.autoscale_view()
    _lo, _hi = ax.get_ylim()
    _loc = MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10], min_n_ticks=3)
    ax.set_yticks([v for v in _loc.tick_values(_lo, _hi) if _lo <= v <= _hi])
    ax.set_ylabel(ylab, fontsize=6.4)
    ax.text(0.995, 0.93, note, transform=ax.transAxes, fontsize=5.4,
            ha="right", va="top", style="italic", color="#555555")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if k == len(PANELS) - 1:
        ax.set_xlabel("time (ns)")
    else:
        ax.set_xticklabels([])

handles = [Line2D([], [], color=C["S"], lw=1.0, label="(2S) natural"),
           Line2D([], [], color=C["R"], lw=1.0, label="(2R) control")]
fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False,
           bbox_to_anchor=(0.55, 0.982), handlelength=1.8, columnspacing=1.6,
           fontsize=6.4)
# No in-figure explanatory footer: the sampling and window conventions are in the
# manuscript caption of Supplementary Figure S5.

fig.savefig(FIG / "Supplementary_Figure_S5_ligand_retention.png")
fig.savefig(FIG / "Supplementary_Figure_S5_ligand_retention.pdf")
print("  wrote Supplementary_Figure_S5_ligand_retention.png / .pdf")
for key, _l, ylab, _n, _r in PANELS:
    for tag in ("2S", "2R"):
        z = Z[tag]
        m = (z["time_ns"] >= WIN[0]) & (z["time_ns"] <= WIN[1])
        v = np.asarray(z[key], float)[m]
        print(f"  {key:9s} {tag}: {v.mean():8.2f} ± {v.std(ddof=1):6.2f}  {ylab}")
