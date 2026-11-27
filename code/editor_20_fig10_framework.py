#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_20_fig8_framework.py -- Figure 8: two tracks and their evidence hierarchy.

REWRITTEN.  The previous version drew five SEQUENTIAL layers (discovery →
replication → target selection → stress test → synthesis), i.e. a chain from
the PM2.5 intersection to the STAT3 edge.  The manuscript's own results
contradict that chain: the exposure arm adds no constraint, the panel is not a
signature, and the receptor taken into MD (STAT3) is not in the 59-gene panel.
Drawing a chain therefore misrepresents what was done.

This version draws the two tracks as PARALLEL COLUMNS and marks the link
between them as methodological only.  Content follows Section 1.2 (tracks
A1/A2 and B1/B2, and the synthesis row) and Section 4.6 (what to measure next);
nothing is invented for the figure.  The red band at the bottom still carries
the causal layer this paper does not have.

output  manuscript/figures/fig8_framework.png / .pdf  (delivered 171.5 x 173.2 mm, 300 dpi; canvas 172.5 mm, tight bbox)
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "manuscript" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 7, "axes.linewidth": 0.7,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})

C = {"dark": "#111111", "grey": "#6B7280", "shade": "#F5F6F7",
     "A1": "#8FB0CB", "A2": "#4D7CA5",
     "B1": "#9AC29A", "B2": "#4E8B4E",
     "C": "#16456A", "missing": "#B71C1C", "line": "#C3C8CE",
     "test": "#1F5378"}

# layer, evidence class, what it supports, what it cannot, the test experiment
TRACK_A = [
    ("A1", "Panel assembly",
     "curated database intersection\n(CTD, gutMGene v2.0, HF meta)",
     "a candidate set inside the\nmetabolite–HF relationship",
     "any causal or exposure-specific claim;\nthe intersection is arithmetically a double",
     "prospective cohort with the\nexposure measured"),
    ("A2", "Panel in tissue",
     "re-analysis of three human\nmyocardial cohorts + snRNA-seq",
     "tissue presence, cellular context,\nconsistency conditional on one cohort",
     "independent replication",
     "cell-type-resolved perturbation\nwith NF-κB/STAT3 reporters"),
]
TRACK_B = [
    ("B1", "Edge selection",
     "docking + drug-likeness +\ncontrol-target redocking",
     "a ranked hypothesis with a\nstated reliability ceiling",
     "affinity; pocket existence;\nanything about the 59 genes",
     "direct binding measurement\n(SPR/ITC), both enantiomers"),
    ("B2", "Edge stress test",
     "two 50 ns explicit trajectories,\nexact pair sum, MM-GBSA",
     "physical plausibility; driving-force\ncomposition; stereochemical sensitivity",
     "affinity ranking; inter-replicate error;\nthe physiological protonation state",
     "≥3 × 200 ns replicates from\nindependently docked poses,\nplus umbrella sampling"),
]
SYNTH = ("C", "Synthesis",
         "the evidence hierarchy\nin this figure",
         "a testable programme and an\nexplicit list of what not to claim",
         "a mechanism for PM2.5-induced HF",
         "—")
MISSING = ("?",
           "Causal layer\nnot performed",
           "two-sample Mendelian\nrandomization + colocalization",
           "the only design that can support\na causal direction in humans",
           "no ancestry-matched, adequately\npowered GWAS was available",
           "obtain such a GWAS, then run\nMR + coloc on folate → HF")

fig = plt.figure(figsize=(172.5 * MM, 178 * MM))
ax = fig.add_axes([0.02, 0.030, 0.965, 0.945])
ax.set_axis_off()
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)

COL = {"layer": (0.000, 0.150), "evidence": (0.158, 0.392),
       "supports": (0.400, 0.718), "test": (0.726, 1.000)}
ROW_H = 0.118
GAP = 0.030           # vertical gap between track A and track B


def header():
    ax.text(COL["layer"][0], 0.985, "track / layer", fontsize=6.5,
            fontweight="bold", va="bottom")
    ax.text(COL["evidence"][0], 0.985, "evidence class", fontsize=6.5,
            fontweight="bold", va="bottom")
    ax.text(COL["supports"][0], 0.985,
            "what it supports — and what it cannot", fontsize=6.5,
            fontweight="bold", va="bottom")
    ax.text(COL["test"][0], 0.985, "the experiment that would test it",
            fontsize=6.5, fontweight="bold", va="bottom")
    ax.plot([0, 1], [0.972, 0.972], color=C["dark"], lw=0.9)


def row(y0, num, name, ev, sup, cannot, test, missing=False):
    ymid = y0 + ROW_H / 2
    if missing:
        ax.add_patch(Rectangle((0, y0 + 0.004), 1, ROW_H - 0.008,
                               facecolor="#FDF1F1", edgecolor=C["missing"],
                               lw=0.8, ls=(0, (3, 2)), zorder=0))
    ax.add_patch(Rectangle((COL["layer"][0], y0 + 0.010), 0.021, ROW_H - 0.020,
                           facecolor=C["missing"] if missing else C.get(num, C["dark"]),
                           edgecolor="none", zorder=1))
    ax.text(COL["layer"][0] + 0.0105, ymid, num, fontsize=6.6,
            color="white", fontweight="bold", ha="center", va="center",
            zorder=2)
    ax.text(COL["layer"][0] + 0.028, ymid, name, fontsize=6.5,
            fontweight="bold", va="center", linespacing=1.3,
            color=C["missing"] if missing else C["dark"], zorder=2)
    ax.text(COL["evidence"][0], ymid, ev, fontsize=5.8, va="center",
            linespacing=1.45, zorder=2)
    ax.text(COL["supports"][0], ymid + 0.012, sup, fontsize=5.8, va="center",
            linespacing=1.45, zorder=2)
    ax.text(COL["supports"][0], ymid - 0.030, f"but not: {cannot}", fontsize=5.6,
            va="center", color=C["missing"], style="italic", zorder=2,
            linespacing=1.35)
    ax.text(COL["test"][0], ymid, test, fontsize=5.8, va="center",
            linespacing=1.45, color=C["test"], zorder=2)
    if not missing:
        ax.plot([0, 1], [y0, y0], color=C["line"], lw=0.5)


def track_label(y, text, colour):
    ax.text(COL["layer"][0], y, text, fontsize=6.8, fontweight="bold",
            color=colour, va="bottom", ha="left")


header()

# ---------------------------------------------------------------- track A
y = 0.952
track_label(y - 0.004, "TRACK A — the gut-metabolite–HF gene panel", C["A2"])
y -= ROW_H
for layer in TRACK_A:
    row(y, *layer)
    y -= ROW_H

# ------------------------------------------------- connector (methodological)
y -= GAP / 2
ax.plot([0.5, 0.5], [y + GAP * 0.46, y - GAP * 0.46], color=C["grey"],
        lw=0.7, ls=(0, (2, 1.5)))
# (the textual explanation of this dashed link is in the Figure 8 caption)
y -= GAP / 2

# ---------------------------------------------------------------- track B
track_label(y - 0.004, "TRACK B — the docked folate–STAT3 edge", C["B2"])
y -= ROW_H
for layer in TRACK_B:
    row(y, *layer)
    y -= ROW_H

# ---------------------------------------------------------------- synthesis
y -= 0.006
row(y, *SYNTH)
y -= ROW_H

# ---------------------------------------------------------------- causal band
y -= 0.010
row(y, *MISSING, missing=True)
band_y = y

# (the closing explanatory sentence about the two tracks and the red band is in
#  the Figure 8 caption)

fig.savefig(FIG / "fig8_framework.png")
fig.savefig(FIG / "fig8_framework.pdf")
print("  wrote", FIG / "fig8_framework.png")
print("  wrote", FIG / "fig8_framework.pdf")
print(f"  layout: track A={len(TRACK_A)} layers, track B={len(TRACK_B)} layers, "
      f"synthesis 1, causal band at y={band_y:.3f}")
