#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_05_figures.py -- publication figures for the 50 ns production run.

House style (same as audit/scripts/make_figures_v2.py): serif type, 8-9 pt,
thin axes, ticks inward, minor ticks on, no chart junk, panel letter inside the
axes at the top left, units on every axis, statistics annotated, and the
discarded equilibration window shaded rather than silently cropped.

Outputs (audit/figures_md50/):
  fig1_protein_stability       Ca-RMSD, Rg, SASA, native contact fraction,
                               intra-protein H-bonds, per-residue RMSF
  fig2_ligand_stability        ligand RMSD, COM drift, min distance, internal
  fig3_interactions            contacts, H-bonds, per-residue occupancy
  fig4_conformational_dynamics PCA scree, PC1/PC2, free-energy landscape
  fig5_thermodynamics          T, density, potential energy, pressure

Every non-ASCII glyph is written as an escape (\\u00c5 etc.) so this file stays
pure ASCII and cannot be corrupted by a shell round-trip.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
FIG = ROOT / "audit" / "figures_md50"
FIG.mkdir(parents=True, exist_ok=True)

ANG = "\u00c5"
ALPHA = "\u03b1"
GE = "\u2265"
ENDASH = "\u2013"
MINUS = "\u2212"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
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
    "legend.fontsize": 7.5,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "figure.facecolor": "white",
    "axes.unicode_minus": False,
})

C = {"blue": "#0F4C81", "orange": "#E07B39", "green": "#2E7D32",
     "red": "#B71C1C", "grey": "#555555", "purple": "#6A3D9A",
     "teal": "#00796B", "shade": "#EFEFEF"}

S = np.load(RES / "md50_series.npz")
M = json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))
X = np.load(RES / "md50_extra.npz") if (RES / "md50_extra.npz").exists() else None
TPL = np.load(RES / "md50_energy.npz")

EQ = M["window"]["from_ns"]
T = S["time_ns"]
TE = TPL["time_ns"]
WIN = M["window"]


def panel(ax, letter, xlabel=None, ylabel=None):
    # Letter outside the axes, above the top-left corner: inside the plot it sat on
    # top of the data (it needed a translucent white box to stay readable), which is
    # the one place a panel letter should not be.
    ax.text(0.0, 1.02, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=10.5, fontweight="bold", zorder=10)
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)


def shade_eq(ax):
    ax.axvspan(T[0], EQ, color=C["shade"], zorder=0, lw=0)
    ax.axvline(EQ, color=C["grey"], lw=0.6, ls=(0, (4, 2)), zorder=1)


def save(fig, name, alias=None):
    keep_ticks_in_range(fig)
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.pdf")
    if alias:
        # Two of these figures are also supplementary files under their submission
        # names; written here so the package cannot drift from the source figure.
        DEST = ROOT / "manuscript" / "figures"
        DEST.mkdir(parents=True, exist_ok=True)
        fig.savefig(DEST / f"{alias}.png")
        fig.savefig(DEST / f"{alias}.pdf")
        print(f"  wrote {DEST / (alias + '.png')}")
    plt.close(fig)
    print(f"  wrote {FIG / (name + '.png')}")


# ==========================================================================
# Figure 1 - protein stability (6 panels)
# ==========================================================================
fig, axes = plt.subplots(2, 3, figsize=(10.4, 5.4),
                        gridspec_kw=dict(hspace=0.62))

ax = axes[0, 0]
shade_eq(ax)
ax.plot(T, S["ca_rmsd"], color=C["blue"], lw=0.7)
m = WIN["ca_rmsd_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {MINUS} {m['sd']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.set_ylim(0, max(5.0, S["ca_rmsd"].max() * 1.12))
ax.legend(loc="lower right")
panel(ax, "A", "Time (ns)", f"C{ALPHA} RMSD ({ANG})")

ax = axes[0, 1]
shade_eq(ax)
ax.plot(T, S["rg"], color=C["green"], lw=0.7)
m = WIN["rg_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {MINUS} {m['sd']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.legend(loc="lower right")
panel(ax, "B", "Time (ns)", f"Radius of gyration ({ANG})")

ax = axes[0, 2]
if X is not None:
    sf = X["sasa_frames"]
    sasa = X["sasa_nm2"]
    ok = X["sasa_ok"]
    shade_eq(ax)
    ax.plot(T[sf][ok], sasa[ok], color=C["teal"], lw=0.7, marker="o", ms=0.8)
    if (~ok).any():
        ax.scatter(T[sf][~ok], sasa[~ok], s=14, facecolor="none",
                   edgecolor=C["red"], lw=0.7, zorder=4,
                   label="outlier, excluded")
    mm = M.get("sasa_nm2", {})
    med = float(np.median(sasa[ok]))
    ax.axhline(med, color=C["orange"], lw=0.8, ls="--",
               label=f"median {med:.0f} nm$^2$")
    ax.set_xlim(T[0], T[-1])
    ax.set_ylim(min(sasa[ok]) * 0.95, max(sasa[ok]) * 1.05)
    ax.legend(loc="lower right")
panel(ax, "C", "Time (ns)", "SASA (nm$^2$)")

ax = axes[1, 0]
if X is not None:
    shade_eq(ax)
    ax.plot(X["time_ns"], X["q"], color=C["purple"], lw=0.7)
    qm = float(np.mean(X["q"][X["time_ns"] >= EQ]))
    ax.axhline(qm, color=C["orange"], lw=0.8, ls="--",
               label=f"{qm:.3f}")
    ax.set_ylim(min(0.9, X["q"].min() - 0.01), 1.005)
    ax.set_xlim(T[0], T[-1])
    ax.legend(loc="lower right")
panel(ax, "D", "Time (ns)", "Native contact fraction Q")

ax = axes[1, 1]
if X is not None:
    shade_eq(ax)
    ax.plot(X["time_ns"], X["hbonds_int"], color=C["red"], lw=0.5, alpha=0.5)
    k = 51
    ax.plot(X["time_ns"], np.convolve(X["hbonds_int"], np.ones(k) / k,
                                      mode="same"), color=C["red"], lw=1.0,
            label="0.5 ns running mean")
    ax.set_xlim(T[0], T[-1])
    ax.legend(loc="lower right")
panel(ax, "E", "Time (ns)", "Intra-protein H-bonds")

ax = axes[1, 2]
labels = S["res_labels"]
x = np.arange(len(labels))
ax.fill_between(x, S["rmsf"], color=C["purple"], alpha=0.22, lw=0)
ax.plot(x, S["rmsf"], color=C["purple"], lw=0.8)
hf = np.asarray(WIN["residue_contact_freq_pct"])
hot = hf >= 50
if hot.any():
    ax.scatter(x[hot], S["rmsf"][hot], s=11, color=C["red"], zorder=3,
               label=f"interface, {GE}50% occupancy")
    ax.legend(loc="upper right")
ax.set_xlim(0, len(labels) - 1)
ax.set_xticks(np.arange(0, len(labels), 20))
ax.set_xticks(np.arange(0, len(labels), 10), minor=True)
panel(ax, "F", "Residue index", f"C{ALPHA} RMSF ({ANG})")
fig.tight_layout()
save(fig, "fig1_protein_stability")

# ==========================================================================
# Figure 2 - ligand stability
# ==========================================================================
fig, axes = plt.subplots(2, 2, figsize=(7.99, 5.4),
                        gridspec_kw=dict(hspace=0.62))
ax = axes[0, 0]
shade_eq(ax)
ax.plot(T, S["lig_rmsd"], color=C["red"], lw=0.6, label="all 51 atoms")
ax.plot(T, S["lig_rmsd_heavy"], color=C["blue"], lw=0.5, alpha=0.85,
        label="heavy atoms only")
m = WIN["ligand_rmsd_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {MINUS} {m['sd']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.set_ylim(0, max(3.0, S["lig_rmsd"].max() * 1.15))
ax.legend(loc="upper left", ncol=2)
panel(ax, "A", "Time (ns)", f"Ligand RMSD ({ANG})")

ax = axes[0, 1]
shade_eq(ax)
ax.plot(T, S["lig_disp"], color=C["purple"], lw=0.7)
m = WIN["ligand_com_drift_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {MINUS} {m['sd']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.legend(loc="upper left")
panel(ax, "B", "Time (ns)", f"Ligand COM drift ({ANG})")

ax = axes[1, 0]
shade_eq(ax)
ax.plot(T, S["mind"], color=C["green"], lw=0.7)
ax.axhline(4.5, color=C["grey"], lw=0.6, ls=":")
m = WIN["min_distance_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {MINUS} {m['sd']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.set_ylim(0, 5.0)
ax.legend(loc="lower right")
panel(ax, "C", "Time (ns)", f"Min. protein{ENDASH}ligand distance ({ANG})")

ax = axes[1, 1]
shade_eq(ax)
ax.plot(T, S["lig_internal"], color=C["teal"], lw=0.7)
m = M["ligand_internal_rmsd_A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.2f} {ANG}")
ax.set_xlim(T[0], T[-1])
ax.legend(loc="upper left")
panel(ax, "D", "Time (ns)", f"Ligand internal RMSD ({ANG})")
fig.tight_layout()
save(fig, "fig2_ligand_stability")

# ==========================================================================
# Figure 3 - interactions
# ==========================================================================
fig, axes = plt.subplots(2, 2, figsize=(8.16, 5.8),
                        gridspec_kw=dict(hspace=0.62))
ax = axes[0, 0]
shade_eq(ax)
ax.plot(T, S["ncont"], color=C["blue"], lw=0.6)
m = WIN["contacts_4p5A"]
ax.axhline(m["mean"], color=C["orange"], lw=0.8, ls="--",
           label=f"{m['mean']:.0f} {MINUS} {m['sd']:.0f}")
ax.set_xlim(T[0], T[-1])
ax.legend(loc="lower right")
panel(ax, "A", "Time (ns)", f"Protein atoms within\n4.5 {ANG} of ligand")

ax = axes[0, 1]
shade_eq(ax)
ax.plot(T, S["hbonds"], color=C["red"], lw=0.5, alpha=0.45)
k = 51
frac = WIN["pl_hbonds"]["fraction_with_any"] * 100
ax.plot(T, np.convolve(S["hbonds"], np.ones(k) / k, mode="same"),
        color=C["red"], lw=1.0, label="0.5 ns running mean")
ax.text(0.99, 1.02, f"{frac:.0f}% of frames have {GE}1 H-bond",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5)
ax.set_xlim(T[0], T[-1])
ax.set_ylim(-0.2, max(4.0, S["hbonds"].max() * 1.1))
ax.legend(loc="upper right", fontsize=7.5)
panel(ax, "B", "Time (ns)", "Protein" + ENDASH + "ligand H-bonds")

ax = axes[1, 0]
lbl = np.asarray(WIN["residue_labels"])
cf = np.asarray(WIN["residue_contact_freq_pct"])
order = np.argsort(cf)[::-1][:12]
y = np.arange(len(order))[::-1]
ax.barh(y, cf[order], height=0.72, color=C["blue"], alpha=0.85)
hbf = np.asarray(WIN["residue_hbond_frames"]) / max(1, WIN["n_frames"]) * 100
ax.barh(y, hbf[order], height=0.72, color=C["red"], alpha=0.75)
ax.set_ylim(-0.6, len(order) - 0.4)
ax.set_xlim(0, 100)
panel(ax, "C", "Occupancy (% of production frames)\n"
      "blue: any contact    red: hydrogen bonded")
# after panel(): it installs a MaxNLocator, which would thin the categorical
# y labels down to five.  Re-assert the per-bar ticks.
ax.set_yticks(y)
ax.set_yticklabels([lbl[k] for k in order], fontsize=7.5)
ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())

ax = axes[1, 1]
ax.vlines(np.arange(len(lbl)), 0, cf, color=C["blue"], lw=0.5)
ax.scatter(np.arange(len(lbl)), cf, s=9, color=C["blue"], zorder=3)
for k in order[:6]:
    ax.annotate(lbl[k], (k, cf[k]), textcoords="offset points",
                xytext=(0, 2), ha="center", va="bottom", fontsize=6.5,
                rotation=90)
ax.axhline(50, color=C["grey"], lw=0.6, ls=":")
ax.set_xlim(-3, len(lbl) + 2)
ax.set_ylim(0, 130)
ax.set_xticks(np.arange(0, len(lbl), 20))
ax.set_xticks(np.arange(0, len(lbl), 10), minor=True)
panel(ax, "D", "Residue index", "Contact occupancy (%)")
fig.tight_layout()
save(fig, "fig3_interactions", alias="Supplementary_Figure_S2_contacts_hbonds")

# ==========================================================================
# Figure 4 - conformational dynamics
# ==========================================================================
fig, axes = plt.subplots(1, 3, figsize=(9.8, 3.1))
ax = axes[0]
var = np.asarray(S["variance"])
ax.bar(np.arange(1, len(var) + 1), var, color=C["blue"], alpha=0.85, width=0.7,
       label="individual")
ax.plot(np.arange(1, len(var) + 1), np.cumsum(var), color=C["orange"],
        marker="o", ms=2.5, lw=0.8, label="cumulative")
ax.set_xticks(np.arange(1, len(var) + 1))
ax.legend(loc="center right")
panel(ax, "A", "Principal component", "Variance explained (%)")

ax = axes[1]
sc = ax.scatter(S["pc1"], S["pc2"], c=T, s=1.5, cmap="viridis", alpha=0.6,
                lw=0)
cb = fig.colorbar(sc, ax=ax, pad=0.02)
cb.set_label("Time (ns)", fontsize=8)
cb.ax.tick_params(labelsize=7)
panel(ax, "B", f"PC1 ({var[0]:.0f}%)", f"PC2 ({var[1]:.0f}%)")

ax = axes[2]
# Recompute the free-energy landscape here rather than reusing the stored one:
# 5,001 frames spread over an 80x80 grid leave most bins with a single sample,
# which turns -kT ln(P) into noise.  A 45x45 grid with a light Gaussian
# smoothing is the conventional choice and gives basins that mean something.
from scipy.ndimage import gaussian_filter  # noqa: E402
kT = 0.0083145 * 310.0
H2, xe, ye = np.histogram2d(S["pc1"], S["pc2"], bins=45)
H2 = gaussian_filter(H2, sigma=1.2)
P = H2 / H2.sum()
with np.errstate(divide="ignore", invalid="ignore"):
    fel = -kT * np.log(P / P.max())
    fel = fel.T
fel[np.isnan(fel)] = np.nan
masked = np.ma.masked_invalid(fel)
cmap = LinearSegmentedColormap.from_list(
    "fel", ["#0F4C81", "#2E7D32", "#F2C744", "#E07B39", "#B71C1C"])
fin = fel[np.isfinite(fel)]
im = ax.pcolormesh(xe, ye, masked, cmap=cmap, shading="auto", vmin=0,
                   vmax=float(np.percentile(fin, 98)) if fin.size else None)
cb = fig.colorbar(im, ax=ax, pad=0.02)
cb.set_label("Free energy (kJ mol$^{-1}$)", fontsize=8)
cb.ax.tick_params(labelsize=7)
panel(ax, "C", "PC1", "PC2")
fig.tight_layout()
save(fig, "fig4_conformational_dynamics")

# ==========================================================================
# Figure 5 - thermodynamics
# ==========================================================================
fig, axes = plt.subplots(2, 2, figsize=(7.99, 5.4),
                        gridspec_kw=dict(hspace=0.62))
ax = axes[0, 0]
w = TE >= EQ
ax.plot(TE, TPL["Temperature"], color=C["grey"], lw=0.25, alpha=0.45,
        label="system")
ax.plot(TE, TPL["T-Protein"], color=C["red"], lw=0.2, alpha=0.3,
        label="protein")
ax.plot(TE, TPL["T-non-Protein"], color=C["blue"], lw=0.2, alpha=0.3,
        label="solvent")
ax.axhline(310, color="k", lw=0.7, ls="--")
ax.text(0.98, 0.95, f"{TPL['Temperature'][w].mean():.1f} {MINUS} "
        f"{TPL['Temperature'][w].std(ddof=1):.1f} K", transform=ax.transAxes,
        ha="right", va="top", fontsize=7.5)
ax.set_xlim(TE[0], TE[-1])
ax.set_ylim(280, 340)
ax.legend(loc="lower right", ncol=3)
panel(ax, "A", "Time (ns)", "Temperature (K)")

ax = axes[0, 1]
d = TPL["Density"] / 1000.0
ax.plot(TE, d, color=C["green"], lw=0.25)
ax.axhline(1.0, color="k", lw=0.7, ls="--")
ax.set_xlim(TE[0], TE[-1])
ax.text(0.98, 0.95, f"{d[w].mean():.3f} {MINUS} {d[w].std(ddof=1):.3f} "
        f"g cm$^{{-3}}$", transform=ax.transAxes, ha="right", va="top",
        fontsize=7.5)
panel(ax, "B", "Time (ns)", "Density (g cm$^{-3}$)")

ax = axes[1, 0]
ax.plot(TE, TPL["Potential"] / 1000.0, color=C["purple"], lw=0.25)
ax.set_xlim(TE[0], TE[-1])
ax.text(0.98, 0.95, f"{TPL['Potential'][w].mean()/1000:.1f} {MINUS} "
        f"{TPL['Potential'][w].std(ddof=1)/1000:.1f} "
        f"$\\times 10^3$ kJ mol$^{{-1}}$", transform=ax.transAxes, ha="right",
        va="top", fontsize=7.5)
panel(ax, "C", "Time (ns)", "Potential energy\n($10^3$ kJ mol$^{-1}$)")

ax = axes[1, 1]
ax.plot(TE, TPL["Pressure"], color=C["orange"], lw=0.2, alpha=0.8)
ax.axhline(1.0, color="k", lw=0.7, ls="--")
ax.set_xlim(TE[0], TE[-1])
ax.set_ylim(-600, 600)
ax.text(0.98, 0.95, f"{TPL['Pressure'][w].mean():.1f} {MINUS} "
        f"{TPL['Pressure'][w].std(ddof=1):.0f} bar", transform=ax.transAxes,
        ha="right", va="top", fontsize=7.5)
panel(ax, "D", "Time (ns)", "Pressure (bar)")
fig.tight_layout()
save(fig, "fig5_thermodynamics",
     alias="Supplementary_Figure_S1_simulation_quality_control")

print(f"\nall figures written to {FIG}")

