#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_27_fig_s7_dynamics.py -- Supplementary Figure S7: fold stability,
flexibility and conformational landscape.

This replaces the three MD quality-control figures that the analysis pipeline
produced under main-figure numbers (`fig1_protein_stability`,
`fig2_ligand_stability`, `fig4_conformational_dynamics`, now parked in
`manuscript/figures/_legacy_md_source/`).  Nothing new is analysed here; every
panel is redrawn from this project's own per-frame series so that the window,
units and criterion are on the figure.

  A  C\u03b1 RMSD of the folded domain                    (\u00c5, vs the first frame)
  B  radius of gyration                                (\u00c5)
  C  solvent-accessible surface area of the protein    (nm\u00b2, 0.14 nm probe)
  D  per-residue C\u03b1 RMSF                            (\u00c5, 109 residues)
  E  PCA scree: variance explained by the first ten modes
  F  PC1\u2013PC2 projection of the (2S) run, coloured by time
  G, H  free-energy landscape on PC1\u2013PC2 for (2S) and (2R) (kT at 310 K)

Data  audit/results/md50_series.npz , audit/results_2R/md50_series.npz
      audit/results/md50_native_contacts.json  (two summary-only quantities)
output  manuscript/figures/Supplementary_Figure_S7_dynamics.png / .pdf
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
C = {"S": "#0F4C81", "R": "#B71C1C", "dark": "#111111", "shade": "#EFEFEF",
     "iface": "#C97B3C"}

Z = {"2S": np.load(RES / "md50_series.npz", allow_pickle=True),
     "2R": np.load(RES2R / "md50_series.npz", allow_pickle=True)}
NAT = json.loads((RES / "md50_native_contacts.json").read_text(encoding="utf-8"))
WIN = (20.0, 50.0)
COL = {"2S": C["S"], "2R": C["R"]}
LAB = {"2S": "(2S) natural", "2R": "(2R) control"}

fig = plt.figure(figsize=(180 * MM, 240 * MM))
gs = GridSpec(3, 3, figure=fig, hspace=0.46, wspace=0.44,
              left=0.075, right=0.975, top=0.945, bottom=0.105)


def letter(ax, s, dx=-0.20, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


def ts_panel(ax, key, ylab, tag, running=False, scale=1.0):
    for run in ("2S", "2R"):
        z = Z[run]
        v = np.asarray(z[key], float) * scale
        t = z["time_ns"]
        if running:
            w = 50
            v = np.convolve(v, np.ones(w) / w, mode="same")
        ax.plot(t, v, color=COL[run], lw=0.45, alpha=0.9, label=LAB[run])
    ax.axvspan(*WIN, color=C["shade"], zorder=0)
    ax.set_xlim(0, 50)
    ax.set_ylabel(ylab, fontsize=6.4)
    letter(ax, tag)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


# ===== A-C: fold stability ==============================================
axA = fig.add_subplot(gs[0, 0])
ts_panel(axA, "ca_rmsd", "C\u03b1 RMSD (\u00c5)", "A", running=True)
axA.set_xticklabels([])
axA.text(0.5, -0.20, "vs the first frame, 0.5 ns running mean", ha="center",
         va="top", transform=axA.transAxes, fontsize=5.3, style="italic",
         color="#555555")

axB = fig.add_subplot(gs[0, 1])
ts_panel(axB, "rg", "radius of gyration (\u00c5)", "B", running=True)
axB.set_xticklabels([])
axB.text(0.5, -0.20, "fold compactness, 0.5 ns running mean", ha="center",
         va="top", transform=axB.transAxes, fontsize=5.3, style="italic",
         color="#555555")

axC = fig.add_subplot(gs[0, 2])
for run in ("2S", "2R"):
    z = Z[run]
    idx = z["sasa_frames"]
    axC.plot(np.asarray(z["time_ns"])[idx], np.asarray(z["sasa"], float),
             color=COL[run], lw=0.5, alpha=0.9, label=LAB[run])
axC.axvspan(*WIN, color=C["shade"], zorder=0)
axC.set_xlim(0, 50)
axC.set_ylabel("protein SASA (nm\u00b2)", fontsize=6.4)
letter(axC, "C")
for s in ("top", "right"):
    axC.spines[s].set_visible(False)
axC.set_xticklabels([])
axC.text(0.5, -0.20, "Shrake\u2013Rupley, 0.14 nm probe, every 50 ps",
         ha="center", va="top", transform=axC.transAxes, fontsize=5.3,
         style="italic", color="#555555")
axA.legend(loc="lower left", bbox_to_anchor=(0.0, -0.02), ncol=1)

# ===== D: RMSF ==========================================================
axD = fig.add_subplot(gs[1, 0])
for run in ("2S", "2R"):
    r = Z[run]["rmsf"]
    axD.plot(np.arange(1, len(r) + 1), r, color=COL[run], lw=0.7,
             label=LAB[run])
lab = Z["2S"]["res_labels"]
for name in ("TYR584", "ALA651", "PHE650", "ALA682", "LYS642"):
    hit = [i for i, s in enumerate(lab) if s.strip().upper() == name]
    if hit:
        axD.axvline(hit[0] + 1, color=C["iface"], lw=0.5, ls=(0, (2, 2)),
                    zorder=0)
axD.set_xlabel("residue index (1\u2013109)")
axD.set_ylabel("C\u03b1 RMSF (\u00c5)", fontsize=6.4)
letter(axD, "D")
for s in ("top", "right"):
    axD.spines[s].set_visible(False)
# the colour key is carried by panels A and E; D does not need its own
# No in-figure note: the five interface residues marked by the dashed verticals
# are named in the caption of Supplementary Figure S7, which is where every other
# description lives in this paper.

# ===== E: PCA scree =====================================================
axE = fig.add_subplot(gs[1, 1])
for run in ("2S", "2R"):
    v = np.asarray(Z[run]["variance"], float)
    axE.plot(np.arange(1, len(v) + 1), v, "o-", ms=2.6, lw=0.7,
             color=COL[run], label=LAB[run])
axE.set_xlabel("principal component")
axE.set_ylabel("variance explained (%)", fontsize=6.4)
axE.set_xticks(range(1, 11))
letter(axE, "E")
for s in ("top", "right"):
    axE.spines[s].set_visible(False)
axE.legend(loc="upper right")

# ===== F: PC1-PC2 of the (2S) run =======================================
axF = fig.add_subplot(gs[1, 2])
z = Z["2S"]
t = np.asarray(z["time_ns"], float)
sc = axF.scatter(z["pc1"], z["pc2"], c=t, s=1.4, cmap="viridis", linewidth=0)
axF.set_xlabel("PC1 (\u00c5)", fontsize=6.4)
axF.set_ylabel("PC2 (\u00c5)", fontsize=6.4)
letter(axF, "F")
for s in ("top", "right"):
    axF.spines[s].set_visible(False)
cb = fig.colorbar(sc, ax=axF, fraction=0.038, pad=0.015)
cb.set_label("time (ns)", fontsize=5.8)
cb.ax.tick_params(labelsize=5.2)
axF.text(0.02, 0.04, "(2S) natural, all 5,001 frames", transform=axF.transAxes,
         fontsize=5.2, va="bottom", style="italic", color="#555555")

# ===== G, H: free-energy landscapes =====================================
for k, run in enumerate(("2S", "2R")):
    ax = fig.add_subplot(gs[2, k])
    z = Z[run]
    fel = np.asarray(z["fel"], float)
    xe = np.asarray(z["fel_xe"], float)
    ye = np.asarray(z["fel_ye"], float)
    fel = np.where(np.isfinite(fel), fel, np.nan)
    cmap = LinearSegmentedColormap.from_list(
        "fel", ["#0B2440", "#1F5378", "#5A8FB8", "#C7D8E8", "#F2C14E"])
    im = ax.pcolormesh(xe, ye, fel, cmap=cmap, shading="auto")
    ax.set_xlabel("PC1 (\u00c5)", fontsize=6.4)
    ax.set_ylabel("PC2 (\u00c5)", fontsize=6.4)
    letter(ax, "GH"[k], dx=-0.22)
    ax.set_title(LAB[run], fontsize=6.4, fontweight="bold", color=COL[run],
                 pad=3)
    cb = fig.colorbar(im, ax=ax, fraction=0.038, pad=0.030)
    cb.ax.tick_params(labelsize=5.2)

# ===== footer ===========================================================
# No in-figure explanatory footer: the sampling convention, the free-energy units
# and the two summary-only quantities (Q and the intra-protein hydrogen-bond count)
# are carried by the manuscript caption of Supplementary Figure S7.

keep_ticks_in_range(fig)
fig.savefig(FIG / "Supplementary_Figure_S7_dynamics.png")
fig.savefig(FIG / "Supplementary_Figure_S7_dynamics.pdf")
print("  wrote Supplementary_Figure_S7_dynamics.png / .pdf")
for run in ("2S", "2R"):
    z = Z[run]
    m = (z["time_ns"] >= WIN[0]) & (z["time_ns"] <= WIN[1])
    print(f"  {run}: C\u03b1 RMSD {np.mean(np.asarray(z['ca_rmsd'])[m]):.2f} \u00b1 "
          f"{np.std(np.asarray(z['ca_rmsd'])[m], ddof=1):.2f} \u00c5, "
          f"Rg {np.mean(np.asarray(z['rg'])[m]):.2f} \u00c5, "
          f"PC1 {np.asarray(z['variance'])[0]:.1f}%")
