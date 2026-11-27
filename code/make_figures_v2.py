#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
make_figures.py (v2) - publication-quality figures for the 5 ns MD trajectory.

Style follows what MD papers in pharmacology/toxicology journals use:
serif typeface, 8-9 pt, thin axes, no chart junk, panels lettered A/B/C inside
the axes, units on every axis, mean annotated.

Figure set
----------
  fig1_protein_stability : Ca-RMSD, Rg, RMSF, RMSD histogram
  fig2_ligand_stability  : ligand RMSD, COM drift, closest contact
  fig3_interactions      : interface size, H-bond count, top residues
  fig4_summary_overview  : six-panel overview for the main text

Output: audit/figures/*.png (300 dpi) and *.pdf (vector)

NOTE  Every non-ASCII glyph is written as an escape (\u00c5 etc.) so this file
      stays pure ASCII and cannot be corrupted by shell round-trips.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "audit" / "figures"
OUT = ROOT / "audit" / "results"
FIG.mkdir(parents=True, exist_ok=True)

ANG = "\u00c5"        # Angstrom
ALPHA = "\u03b1"      # alpha
GE = "\u2265"         # >=
ENDASH = "\u2013"     # en dash

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.labelsize": 9.5,
    "axes.titlesize": 9.5,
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
    "legend.fontsize": 8,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "figure.facecolor": "white",
    "axes.unicode_minus": False,
})

C = {"blue": "#0F4C81", "orange": "#E07B39", "green": "#2E7D32",
     "red": "#B71C1C", "grey": "#555555", "purple": "#6A3D9A"}

metrics = json.loads((OUT / "md_metrics.json").read_text(encoding="utf-8"))
S = metrics["series"]
t = np.array(S["time_ns"])
ca_rmsd = np.array(S["ca_rmsd_A"])
rg = np.array(S["rg_A"])
lig_rmsd = np.array(S["ligand_rmsd_A"])
lig_disp = np.array(S["ligand_disp_A"])
mind = np.array(S["min_distance_A"])
contacts = np.array(S["contacts"])
hbonds = np.array(S["hbonds"])
rmsf = np.array(S["rmsf_A"])


def panel_label(ax, letter, x=0.015, y=1.02):
    """Bold panel letter just inside the top-left corner of the axes."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5,
            fontweight="bold", va="bottom", ha="left", zorder=10)


def style(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(alpha=0.22, linewidth=0.5)
    ax.set_axisbelow(True)


def save(fig, stem):
    p = FIG / f"{stem}.png"
    fig.savefig(p, dpi=300)
    fig.savefig(FIG / f"{stem}.pdf")
    print(f"  wrote {stem}.png / .pdf  ({p.stat().st_size/1024:.0f} KB)")
    plt.close(fig)


# ===========================================================================
# Figure 1 - protein stability
# ===========================================================================
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4))

ax = axs[0, 0]
ax.plot(t, ca_rmsd, lw=1.1, color=C["blue"])
ax.axhline(ca_rmsd.mean(), ls="--", lw=0.9, color=C["red"],
           label="mean %.2f %s" % (ca_rmsd.mean(), ANG))
ax.fill_between(t, ca_rmsd.mean() - ca_rmsd.std(), ca_rmsd.mean() + ca_rmsd.std(),
                color=C["red"], alpha=0.10, lw=0)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("C%s RMSD (%s)" % (ALPHA, ANG))
ax.set_title("Backbone deviation")
ax.legend(loc="lower right")
style(ax); panel_label(ax, "A")

ax = axs[0, 1]
ax.plot(t, rg, lw=1.1, color=C["green"])
ax.axhline(rg.mean(), ls="--", lw=0.9, color=C["red"],
           label="mean %.2f %s" % (rg.mean(), ANG))
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Radius of gyration (%s)" % ANG)
ax.set_title("Compactness")
ax.set_ylim(rg.mean() - 3, rg.mean() + 3)
ax.legend(loc="lower right")
style(ax); panel_label(ax, "B")

ax = axs[1, 0]
ax.plot(np.arange(len(rmsf)), rmsf, lw=1.0, color=C["purple"])
ax.axhline(rmsf.mean(), ls="--", lw=0.9, color=C["red"],
           label="mean %.2f %s" % (rmsf.mean(), ANG))
ax.set_xlabel("C%s residue index" % ALPHA)
ax.set_ylabel("RMSF (%s)" % ANG)
ax.set_title("Residue flexibility")
ax.legend(loc="upper left")
style(ax); panel_label(ax, "C")

ax = axs[1, 1]
ax.hist(ca_rmsd, bins=28, color=C["blue"], alpha=0.75, edgecolor="white", lw=0.4)
ax.axvline(ca_rmsd.mean(), ls="--", lw=1.0, color=C["red"])
ax.set_xlabel("C%s RMSD (%s)" % (ALPHA, ANG))
ax.set_ylabel("Frame count")
ax.set_title("RMSD distribution")
style(ax); panel_label(ax, "D")

fig.suptitle("Protein stability over 5 ns of explicit-solvent MD", fontsize=10.5,
             y=0.995)
fig.tight_layout(rect=[0, 0, 1, 0.97])
save(fig, "fig1_protein_stability")

# ===========================================================================
# Figure 2 - ligand stability
# ===========================================================================
fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.3))

ax = axs[0]
ax.plot(t, lig_rmsd, lw=1.1, color=C["orange"])
ax.axhline(lig_rmsd.mean(), ls="--", lw=0.9, color=C["red"],
           label="mean %.2f %s" % (lig_rmsd.mean(), ANG))
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Ligand RMSD (%s)" % ANG)
ax.set_title("Folate RMSD")
ax.legend(loc="lower right")
style(ax); panel_label(ax, "A")

ax = axs[1]
ax.plot(t, lig_disp, lw=1.1, color=C["green"])
ax.set_xlabel("Time (ns)")
ax.set_ylabel("COM displacement (%s)" % ANG)
ax.set_title("Ligand centre-of-mass drift")
style(ax); panel_label(ax, "B")

ax = axs[2]
ax.plot(t, mind, lw=1.1, color=C["blue"])
ax.axhline(3.5, ls=":", lw=0.9, color=C["grey"], label="3.5 %s" % ANG)
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Min. L%sP distance (%s)" % (ENDASH, ANG))
ax.set_title("Closest contact")
ax.legend(loc="lower right")
style(ax); panel_label(ax, "C")

fig.suptitle("Folate remains bound to the STAT3 SH2 domain", fontsize=10.5)
fig.tight_layout(rect=[0, 0, 1, 0.94])
save(fig, "fig2_ligand_stability")

# ===========================================================================
# Figure 3 - interactions
# ===========================================================================
fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.1))

ax = axs[0]
ax.plot(t, contacts, lw=1.1, color=C["purple"])
ax.set_xlabel("Time (ns)")
ax.set_ylabel("Protein atoms within 4.5 %s" % ANG)
ax.set_title("Contact interface")
ax.yaxis.set_major_locator(MaxNLocator(5))
style(ax); panel_label(ax, "A")

ax = axs[1]
ax.plot(t, hbonds, lw=1.0, color=C["blue"], drawstyle="steps-mid")
ax.set_xlabel("Time (ns)")
ax.set_ylabel("H-bonds per frame")
ax.set_title("Protein%sligand H-bonds" % ENDASH)
ax.set_ylim(-0.3, max(4.5, hbonds.max() + 0.5))
ax.yaxis.set_major_locator(MaxNLocator(integer=True))
occ = 100.0 * (hbonds > 0).sum() / len(hbonds)
ax.text(0.97, 0.95, "%.0f%% of frames\nwith %s1 H-bond" % (occ, GE),
        transform=ax.transAxes, va="top", ha="right", fontsize=7)
style(ax); panel_label(ax, "B")

ax = axs[2]
top_res = metrics["pl_hbonds"]["top_residues"][:7][::-1]
labels = [r[0] for r in top_res]
vals = [r[1] for r in top_res]
ax.barh(np.arange(len(vals)), vals, color=C["green"], height=0.62)
ax.set_yticks(np.arange(len(vals)))
ax.set_yticklabels(labels, fontsize=8)
ax.set_xlabel("Frames with an H-bond")
ax.set_title("Top contacting residues")
style(ax); panel_label(ax, "C")

fig.suptitle("Protein%sligand interaction profile" % ENDASH, fontsize=10.5)
fig.tight_layout(rect=[0, 0, 1, 0.93])
save(fig, "fig3_interactions")

# ===========================================================================
# Figure 4 - overview
# ===========================================================================
fig = plt.figure(figsize=(7.4, 6.6))
gs = fig.add_gridspec(3, 2, hspace=0.52, wspace=0.34)

ax1 = fig.add_subplot(gs[0, 0])
ax1.plot(t, ca_rmsd, lw=1.1, color=C["blue"])
ax1.set_ylabel("C%s RMSD (%s)" % (ALPHA, ANG)); ax1.set_xlabel("Time (ns)")
style(ax1); panel_label(ax1, "A")

ax2 = fig.add_subplot(gs[0, 1])
ax2.plot(t, lig_rmsd, lw=1.1, color=C["orange"])
ax2.set_ylabel("Ligand RMSD (%s)" % ANG); ax2.set_xlabel("Time (ns)")
ax2.set_ylim(0, max(4.0, lig_rmsd.max() + 0.4))
style(ax2); panel_label(ax2, "B")

ax3 = fig.add_subplot(gs[1, 0])
ax3.plot(t, mind, lw=1.1, color=C["green"])
ax3.axhline(3.5, ls=":", lw=0.8, color=C["grey"])
ax3.set_ylabel("Min. distance (%s)" % ANG); ax3.set_xlabel("Time (ns)")
style(ax3); panel_label(ax3, "C")

ax4 = fig.add_subplot(gs[1, 1])
ax4.plot(t, contacts, lw=1.1, color=C["purple"])
ax4.set_ylabel("Contacts <4.5 %s" % ANG); ax4.set_xlabel("Time (ns)")
ax4.yaxis.set_major_locator(MaxNLocator(5))
style(ax4); panel_label(ax4, "D")

ax5 = fig.add_subplot(gs[2, 0])
ax5.plot(t, hbonds, lw=1.0, color=C["blue"], drawstyle="steps-mid")
ax5.set_ylabel("H-bonds / frame"); ax5.set_xlabel("Time (ns)")
ax5.yaxis.set_major_locator(MaxNLocator(integer=True))
style(ax5); panel_label(ax5, "E")

ax6 = fig.add_subplot(gs[2, 1])
ax6.plot(np.arange(len(rmsf)), rmsf, lw=1.0, color=C["grey"])
ax6.set_ylabel("RMSF (%s)" % ANG); ax6.set_xlabel("C%s residue index" % ALPHA)
style(ax6); panel_label(ax6, "F")

fig.suptitle("STAT3 SH2 %s folate complex: 5 ns explicit-solvent MD" % ENDASH,
             fontsize=11)
save(fig, "fig4_summary_overview")

print("\n" + "=" * 74)
print("figure set complete")
print("=" * 74)
for p in sorted(FIG.glob("*.png")):
    print(f"  {p.name:38} {p.stat().st_size/1024:8.0f} KB")
