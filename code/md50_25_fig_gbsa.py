#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_25_fig_gbsa.py -- Figure 9: energy decomposition of both enantiomers.

Two panels:
  A  stacked waterfall of the MM-GBSA terms for (2S) and (2R), ending at dG_bind
  B  per-frame dG_GB distribution for both runs (the honest spread)

Reads audit/results/md50_mmpbsa_gb_2S.json + .csv and the (2R) counterparts in
audit/results_2R.  House style as md50_05_figures.py.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
R2R = ROOT / "audit" / "results_2R"
FIG = ROOT / "audit" / "figures_md50"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9, "axes.linewidth": 0.8, "axes.labelsize": 9,
    "axes.titlesize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "legend.frameon": False, "legend.fontsize": 7.5,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"blue": "#0F4C81", "orange": "#E07B39", "green": "#2E7D32",
     "red": "#B71C1C", "grey": "#555555", "purple": "#6A3D9A",
     "teal": "#00796B", "shade": "#EFEFEF"}
KCAL = 4.184

D = {"2S": json.loads((RES / "md50_mmpbsa_gb_2S.json").read_text(encoding="utf-8")),
     "2R": json.loads((R2R / "md50_mmpbsa_gb_2R.json").read_text(encoding="utf-8"))}
CS = {"2S": RES / "md50_mmpbsa_gb_2S.csv",
      "2R": R2R / "md50_mmpbsa_gb_2R.csv"}


def panel(ax, letter, xlabel=None, ylabel=None):
    ax.text(0.015, 0.975, letter, transform=ax.transAxes, ha="left", va="top",
            fontsize=10.5, fontweight="bold", zorder=10,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)


fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.6))

# ---------------------------------------------------------------- panel A
ax = axes[0]
order = [("dE_MM", "ΔE$_{MM}$", C["blue"]),
         ("dG_GB", "ΔG$_{GB}$", C["red"]),
         ("dG_np", "ΔG$_{np}$", C["teal"])]
labels = ["ΔE$_{MM}$", "ΔG$_{GB}$", "ΔG$_{np}$", "ΔG$_{bind}$"]
for tag, xx in (("2S", 0.0), ("2R", 1.0)):
    d = D[tag]
    vals = [d["dE_MM_kJ"]["mean"] / KCAL, d["dG_GB_kJ"]["mean"] / KCAL,
            d["dG_np_kJ"]["mean"] / KCAL]
    cum = 0.0
    for k, (v, col) in enumerate(zip(vals, [c for _, _, c in order])):
        x = xx + (k - 1.5) * 0.24
        ax.bar(x, v, 0.22, bottom=cum, color=col, edgecolor="black",
               linewidth=0.5, zorder=3)
        ax.text(x, cum + v / 2.0, f"{v:+.1f}", ha="center", va="center",
                fontsize=7.0, color="white", zorder=4)
        lo, hi = sorted((cum, cum + v))
        ax.plot([x + 0.11, x + 0.13], [hi, hi], color=C["grey"], lw=0.5, zorder=2)
        cum += v
    x = xx + 1.5 * 0.24
    ax.bar(x, cum, 0.22, color="#333333", edgecolor="black", linewidth=0.5,
           zorder=3)
    ax.text(x, cum / 2.0, f"{cum:.1f}", ha="center", va="center", fontsize=7.5,
            color="white", fontweight="bold", zorder=4)
ax.axhline(0, color="black", lw=0.8, zorder=5)
ax.set_xticks([0.0, 1.0])
ax.set_xticklabels(["(2S) natural", "(2R) control"])
ax.set_xlim(-0.55, 1.55)
ax.set_ylim(-72, 32)
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in order]
handles.append(plt.Rectangle((0, 0), 1, 1, color="#333333"))
ax.legend(handles, ["gas phase", "polar solvation", "nonpolar solvation",
                    "net ΔG$_{bind}$"],
          loc="lower center", bbox_to_anchor=(0.5, 0.02), handlelength=1.0,
          ncol=2, columnspacing=0.8, fontsize=6.8, framealpha=0.9,
          frameon=True, edgecolor="none", facecolor="white")
ax.grid(axis="y", color=C["shade"], lw=0.6, zorder=0)
panel(ax, "A", None, "Energy (kcal mol$^{-1}$)")

# ---------------------------------------------------------------- panel B
ax = axes[1]
data = {}
for tag in ("2R", "2S"):
    with open(CS[tag], encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    data[tag] = np.array([float(r["dG_GB_kJ"]) / KCAL for r in rows])
bins = np.linspace(min(d.min() for d in data.values()) - 2,
                   max(d.max() for d in data.values()) + 2, 26)
for tag, col, lab in (("2R", C["red"], "(2R)"), ("2S", C["blue"], "(2S)")):
    ax.hist(data[tag], bins=bins, density=True, histtype="step", lw=1.1,
            color=col, label=f"{lab}  {data[tag].mean():.1f} $\\pm$ "
                             f"{data[tag].std(ddof=1):.1f}")
    ax.axvline(data[tag].mean(), color=col, lw=0.9, ls=(0, (4, 2)))
ax.set_xlabel("ΔG$_{GB}$ per frame (kcal mol$^{-1}$)")
ax.set_ylabel("Probability density")
ax.legend(loc="upper right", handlelength=1.2)
ax.grid(axis="y", color=C["shade"], lw=0.6, zorder=0)
panel(ax, "B")

fig.tight_layout()
fig.savefig(FIG / "fig9_gbsa_decomposition.png")
fig.savefig(FIG / "fig9_gbsa_decomposition.pdf")
plt.close(fig)
print(f"  wrote {FIG / 'fig9_gbsa_decomposition.png'}")
print(f"  wrote {FIG / 'fig9_gbsa_decomposition.pdf'}")
