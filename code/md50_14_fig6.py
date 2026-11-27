#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_14_fig6.py -- figure 6: intermolecular MM interaction energy.

Kept as a separate module because the annotation choices here (direct curve
labels instead of a legend box, a colour key instead of a legend in the bar
panel) are specific to this figure: the curves and bars fill their axes, so any
legend box lands on top of data.

This is the gas-phase MM interaction energy (van der Waals + Coulomb), i.e. the
Delta-E_MM term of MM-PBSA.  It is NOT a binding free energy and the figure is
labelled accordingly.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
FIG = ROOT / "audit" / "figures_md50"
FIG.mkdir(parents=True, exist_ok=True)

MINUS = "\u2212"
SQUARE = "\u25a0"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.minor.width": 0.5,
    "ytick.minor.width": 0.5,
    "legend.frameon": False,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "figure.facecolor": "white",
    "axes.unicode_minus": False,
})
C = {"blue": "#0F4C81", "orange": "#E07B39", "red": "#B71C1C",
     "purple": "#6A3D9A", "grey": "#555555", "shade": "#EFEFEF"}

MM = np.load(RES / "md50_mm_interaction.npz")
MJ = json.loads((RES / "md50_mm_interaction.json").read_text(encoding="utf-8"))
EQ = MJ["window_ns"][0]

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.4))

# ---- A: per-residue decomposition ---------------------------------------
ax = axes[0]
pr = MJ["per_residue"][:15]
y = np.arange(len(pr))[::-1]
vdw = np.array([r["E_vdw_kJ"] for r in pr])
cou = np.array([r["E_coul_kJ"] for r in pr])
ax.barh(y, vdw, height=0.72, color=C["blue"], alpha=0.9)
ax.barh(y, cou, left=vdw, height=0.72, color=C["red"], alpha=0.75)
ax.set_yticks(y)
ax.set_yticklabels([r["residue"] for r in pr], fontsize=7)
ax.axvline(0, color="k", lw=0.6)
ax.set_xlim(min(vdw.min(), (vdw + cou).min()) * 1.10, 18.0)
ax.set_xlabel("Interaction energy (kJ mol$^{-1}$)")
ax.set_ylabel("Residue")
# colour key to the right of the bars, where the axes are empty
ax.text(9.5, len(pr) - 1.4, f"{SQUARE} van der Waals", color=C["blue"],
        fontsize=7.5, va="center")
ax.text(9.5, len(pr) - 3.0, f"{SQUARE} Coulomb", color=C["red"], fontsize=7.5,
        va="center")
ax.text(0.015, 0.975, "A", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold", zorder=10,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))

# ---- B: time series with direct curve labels ----------------------------
ax = axes[1]
ax.plot(MM["time_ns"], MM["e_coul"], color=C["red"], lw=0.6, alpha=0.9)
ax.plot(MM["time_ns"], MM["e_vdw"], color=C["blue"], lw=0.6, alpha=0.9)
ax.plot(MM["time_ns"], MM["e_mm"], color=C["purple"], lw=0.8)
m = MJ["e_mm_kJ"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--")
ax.axvspan(MM["time_ns"][0], EQ, color=C["shade"], zorder=0, lw=0)
ax.axvline(EQ, color=C["grey"], lw=0.6, ls=(0, (4, 2)), zorder=1)

# direct labels: no legend box, because every corner of this axes has data
ax.text(2.0, -300, "$\\Delta E_{MM}$ total", color=C["purple"], fontsize=7.5)
ax.text(2.0, -95, "Coulomb", color=C["red"], fontsize=7.5)
ax.text(30.0, -160, "van der Waals", color=C["blue"], fontsize=7.5)
ax.annotate(f"{m['mean']:.0f} {MINUS} {m['sd']:.0f} kJ mol$^{{-1}}$",
            xy=(49.0, m["mean"]), xytext=(1.5, m["mean"] + 22),
            color=C["orange"], fontsize=7.5,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.0))
ax.set_xlim(MM["time_ns"][0], MM["time_ns"][-1])
ax.set_xlabel("Time (ns)")
ax.set_ylabel("$\\Delta E_{MM}$ (kJ mol$^{-1}$)")
ax.text(0.015, 0.975, "B", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold", zorder=10,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))

fig.tight_layout()
fig.savefig(FIG / "fig6_mm_interaction.png")
fig.savefig(FIG / "fig6_mm_interaction.pdf")
plt.close(fig)
print(f"  wrote {FIG / 'fig6_mm_interaction.png'}")
print("  gas-phase MM interaction energy - not a binding free energy")
