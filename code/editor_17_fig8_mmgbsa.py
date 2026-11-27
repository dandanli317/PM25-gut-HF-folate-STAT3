#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_17_fig6_mmgbsa.py -- Figure 8: MM-GBSA and the stereochemical control.

  A  waterfall of dE_MM -> dG_GB -> dG_np -> dG_bind for both enantiomers
  B  per-frame distribution of the polar solvation term, both runs
  C  hydrogen-bond identity map, drawn as a diverging bar chart so that the
     DIRECTION of each bond (ligand donates vs protein donates) is explicit
  D  window dependence of dE_MM, drawn as a dot plot so no bar is truncated

Reporting discipline, enforced by editor_16: the panels report components, the
vertical axis is kJ/mol and is never an affinity scale, no entropy term enters
either configuration, and the two runs share one protocol.

Data
  audit/results/md50_mmpbsa_gb_2S.json              (20-50 ns)
  audit/results_2R/md50_mmpbsa_gb_2R.json           (20-50 ns)
  audit/results/md50_mmpbsa_gb_2S.csv               (per-frame dG_GB, 301 rows)
  audit/results_2R/md50_mmpbsa_gb_2R_full.csv       (0-50 ns; 20-50 ns taken)
  audit/results/md50_hbond_identity.csv             (2S, image-repaired)
  audit/results/md50_hbond_identity2R.csv           (2R, image-repaired)
  manuscript Table 6 window values (asserted against the energy arrays)

output  manuscript/figures/fig6_mmgbsa.png / .pdf  (delivered 171.4 x 207.0 mm, 300 dpi; canvas 172.0 mm, tight bbox)
"""
from __future__ import annotations

import csv
import json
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
C = {"S": "#0F4C81", "R": "#B71C1C", "grey": "#9E9E9E", "dark": "#111111",
     "shade": "#EFEFEF", "lig": "#B71C1C", "prot": "#0F4C81"}

# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
gbS = json.loads((RES / "md50_mmpbsa_gb_2S.json").read_text(encoding="utf-8"))
gbR = json.loads((RES2R / "md50_mmpbsa_gb_2R.json").read_text(encoding="utf-8"))
D_EMM = [gbS["dE_MM_kJ"]["mean"], gbR["dE_MM_kJ"]["mean"]]
D_GB = [gbS["dG_GB_kJ"]["mean"], gbR["dG_GB_kJ"]["mean"]]
D_NP = [gbS["dG_np_kJ"]["mean"], gbR["dG_np_kJ"]["mean"]]
D_BIND = [gbS["dG_bind_kJ"]["mean"], gbR["dG_bind_kJ"]["mean"]]


def per_frame_gb():
    out = {}
    rows = list(csv.DictReader((RES / "md50_mmpbsa_gb_2S.csv").open(encoding="utf-8")))
    out["2S"] = np.array([float(r["dG_GB_kJ"]) for r in rows])
    rows = list(csv.DictReader(
        (RES2R / "md50_mmpbsa_gb_2R_full.csv").open(encoding="utf-8")))
    t = np.array([float(r["time_ns"]) for r in rows])
    sel = (t >= 20.0) & (t <= 50.0)
    out["2R"] = np.array([float(r["dG_GB_kJ"]) for r in rows])[sel]
    return out


def hbond_rows(fname):
    with (RES / fname).open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return [r for r in rows if float(r["pct_of_window"]) >= 1.0]


GBPF = per_frame_gb()
HB = {"2S": hbond_rows("md50_hbond_identity.csv"),
      "2R": hbond_rows("md50_hbond_identity2R.csv")}

WIN_LABELS = ["0–10", "10–20", "20–30", "30–50", "0–50", "20–50"]
WIN = {"2S": [-197.2, -232.5, -266.6, -255.0, -241.3, -259.0],
       "2R": [-250.6, -288.3, -277.1, -231.6, -255.7, -246.7]}

# ---- consistency guard: Table 6 must match the shipped energy arrays -------
for tag, path in (("2S", RES / "md50_mm_interaction.npz"),
                  ("2R", RES2R / "md50_mm_interaction.npz")):
    z = np.load(path, allow_pickle=True)
    t, e = z["time_ns"], z["e_mm"]
    recomputed = []
    for lab in WIN_LABELS:
        if lab == "0–50":
            m = (t >= 0) & (t <= 50)
        elif lab == "20–50":
            m = (t >= 20) & (t <= 50)
        else:
            lo, hi = [float(x) for x in lab.split("–")]
            m = (t >= lo) & (t < hi)
        recomputed.append(float(e[m].mean()))
    diff = max(abs(a - b) for a, b in zip(recomputed, WIN[tag]))
    assert diff < 0.5, (f"Table 6 ({tag}) disagrees with the shipped e_mm "
                        f"array by {diff:.2f} kJ/mol")
    print(f"  {tag}: Table 6 reproduces the energy array (max |diff| "
          f"{diff:.2f} kJ/mol)")

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
fig = plt.figure(figsize=(170.1 * MM, 206 * MM))
gs = GridSpec(4, 2, figure=fig, height_ratios=[1.05, 1.00, 0.52, 0.66],
              width_ratios=[1.0, 1.0], hspace=0.78, wspace=0.30,
              left=0.085, right=0.985, top=0.968, bottom=0.045)


def letter(ax, s, dx=-0.14, dy=1.05):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


# ===== A: waterfall ========================================================
axA = fig.add_subplot(gs[0, 0])
letter(axA, "A", dx=-0.16)
steps = [0.0, D_EMM[0], D_EMM[0] + D_GB[0], D_EMM[0] + D_GB[0] + D_NP[0]]
steps2 = [0.0, D_EMM[1], D_EMM[1] + D_GB[1], D_EMM[1] + D_GB[1] + D_NP[1]]
names = ["ΔE_MM", "ΔG_GB", "ΔG_np", "ΔG_bind"]
xpos = np.arange(len(names))
wbar = 0.32
dx = wbar / 2 + 0.012
for k in range(3):
    axA.bar(xpos[k] - dx, steps[k + 1] - steps[k], bottom=steps[k],
            width=wbar, color=C["S"], edgecolor="none")
    axA.bar(xpos[k] + dx, steps2[k + 1] - steps2[k], bottom=steps2[k],
            width=wbar, color=C["R"], edgecolor="none", alpha=0.55)
axA.bar(xpos[3] - dx, D_BIND[0], width=wbar, color=C["S"], edgecolor="none")
axA.bar(xpos[3] + dx, D_BIND[1], width=wbar, color=C["R"], edgecolor="none",
        alpha=0.55)
for st, col in ((steps, C["S"]), (steps2, C["R"])):
    for k in range(3):
        axA.plot([xpos[k] + dx + wbar / 2, xpos[k + 1] - dx - wbar / 2],
                 [st[k + 1]] * 2, color=col, lw=0.5, ls=(0, (1.5, 1.5)),
                 alpha=0.75)
axA.axhline(0, color=C["dark"], lw=0.6)
axA.set_xticks(xpos)
axA.set_xticklabels(names, fontsize=6.8)
axA.set_ylabel("kJ mol⁻¹")
axA.set_ylim(-350, 210)
axA.set_yticks([-300, -200, -100, 0, 100, 200])

# labels: totals below the bar, increments at their outer edge
for xx, v, col in ((xpos[0] - dx, D_EMM[0], C["S"]),
                   (xpos[0] + dx, D_EMM[1], C["R"]),
                   (xpos[3] - dx, D_BIND[0], C["S"]),
                   (xpos[3] + dx, D_BIND[1], C["R"])):
    axA.text(xx, v - 12, f"{v:.0f}", fontsize=5.8, ha="center", va="top",
             color=col, fontweight="bold")
for xx, v, edge, va in ((xpos[1] - dx, D_GB[0], steps[2], "bottom"),
                        (xpos[1] + dx, D_GB[1], steps2[2], "bottom"),
                        (xpos[2] - dx, D_NP[0], steps[3], "top"),
                        (xpos[2] + dx, D_NP[1], steps2[3], "top")):
    axA.text(xx, edge + (10 if va == "bottom" else -10), f"{v:+.0f}",
             fontsize=5.8, ha="center", va=va,
             color=C["S"] if xx == round(xx) - dx or abs(xx - (xpos[1] - dx)) < 1e-9
             or abs(xx - (xpos[2] - dx)) < 1e-9 else C["R"])
for s in ("top", "right"):
    axA.spines[s].set_visible(False)
axA.legend(handles=[Patch(facecolor=C["S"], label="(2S) natural"),
                    Patch(facecolor=C["R"], alpha=0.55, label="(2R) control")],
           loc="upper center", bbox_to_anchor=(0.5, 1.16), ncol=2,
           handlelength=1.2, columnspacing=1.4)
# (the "components only — not an affinity scale" warning is in the caption)

# ===== B: per-frame polar solvation =======================================
axB = fig.add_subplot(gs[0, 1])
letter(axB, "B", dx=-0.16)
data = [GBPF["2S"], GBPF["2R"]]
parts = axB.violinplot(data, positions=[0, 1], widths=0.62, showextrema=False)
for body, col in zip(parts["bodies"], (C["S"], C["R"])):
    body.set_facecolor(col)
    body.set_alpha(0.25)
    body.set_edgecolor(col)
    body.set_linewidth(0.6)
rng = np.random.default_rng(0)
for k, (vals, col) in enumerate(zip(data, (C["S"], C["R"]))):
    axB.scatter(np.full(len(vals), k) + rng.normal(0, 0.042, len(vals)), vals,
                s=1.6, color=col, alpha=0.42, linewidth=0)
    axB.plot([k - 0.26, k + 0.26], [vals.mean()] * 2, color=col, lw=1.7)
axB.set_xticks([0, 1])
axB.set_xticklabels(["(2S) natural", "(2R) control"], fontsize=6.8)
axB.set_ylabel("ΔG_GB per frame (kJ mol⁻¹)")
axB.set_xlim(-0.58, 1.58)
axB.set_ylim(40, 182)
for s in ("top", "right"):
    axB.spines[s].set_visible(False)
for k, (vals, col, nice) in enumerate(zip(data, (C["S"], C["R"]),
                                          ("(2S)", "(2R)"))):
    axB.text(k, 172, f"{nice}  {vals.mean():.1f} ± {vals.std(ddof=1):.1f}",
             fontsize=5.9, ha="center", va="top", color=col,
             fontweight="bold")
# (frame count and stride are stated in the caption)

# ===== C: hydrogen-bond identity map, direction explicit ==================
posC = gs[1, :].get_position(fig)
gsC = GridSpec(1, 2, left=posC.x0 + 0.130, right=posC.x1,
               bottom=posC.y0, top=posC.y1, wspace=0.62)
for k, tag in enumerate(("2S", "2R")):
    ax = fig.add_subplot(gsC[k])
    rows = HB[tag][:7]
    labels, vals, dirs = [], [], []
    for r in rows:
        res = r["protein_residue"].capitalize()
        labels.append(f"{res} {r['protein_atom']} ··· {r['ligand_atom']}")
        vals.append(float(r["pct_of_window"]))
        dirs.append(1 if r["role"] == "ligand donates" else -1)
    y = np.arange(len(rows))[::-1]
    for yi, v, d in zip(y, vals, dirs):
        ax.barh(yi, d * v, height=0.60,
                color=C["lig"] if d > 0 else C["prot"], edgecolor="none")
        ax.text(d * v + (2.5 if d > 0 else -2.5), yi, f"{v:.1f}", va="center",
                ha="left" if d > 0 else "right", fontsize=5.6,
                color=C["lig"] if d > 0 else C["prot"])
    ax.axvline(0, color=C["dark"], lw=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=5.8)
    ax.set_xlim(-95, 118)
    ax.set_ylim(-1.35, len(rows) - 0.4)
    ax.set_xticks([-60, -30, 0, 30, 60, 90])
    ax.set_xticklabels(["60", "30", "0", "30", "60", "90"], fontsize=5.6)
    ax.set_xlabel("frames (%)", fontsize=6.4, labelpad=1)
    ax.set_title("(2S) natural" if tag == "2S" else "(2R) control",
                 fontsize=6.8, fontweight="bold",
                 color=C["S"] if tag == "2S" else C["R"], pad=3)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.text(-90, -1.05, "◀ protein donates", fontsize=5.2, ha="left",
            va="center", color=C["prot"], fontweight="bold")
    ax.text(112, -1.05, "ligand donates ▶", fontsize=5.2, ha="right",
            va="center", color=C["lig"], fontweight="bold")
    if k == 0:
        letter(ax, "C", dx=-0.60, dy=1.09)

# ===== D: window dependence (dot plot, nothing truncated) ================
axD = fig.add_subplot(gs[2, :])
letter(axD, "D", dx=-0.075, dy=1.08)
xd = np.arange(len(WIN_LABELS))
axD.plot(xd, WIN["2S"], "o-", color=C["S"], ms=3.4, lw=0.8,
         label="(2S) natural", clip_on=False)
axD.plot(xd, WIN["2R"], "s--", color=C["R"], ms=3.0, lw=0.8, alpha=0.85,
         label="(2R) control", clip_on=False)
for i, (a, b) in enumerate(zip(WIN["2S"], WIN["2R"])):
    axD.annotate("", xy=(xd[i], b), xytext=(xd[i], a),
                 arrowprops=dict(arrowstyle="-", color="#BBBBBB", lw=0.5,
                                 shrinkA=3.2, shrinkB=3.2))
axD.axvspan(4.5, 5.5, color=C["shade"], zorder=0)
axD.set_xticks(xd)
axD.set_xticklabels([f"{w} ns" for w in WIN_LABELS], fontsize=6.4)
# Two lines: this row is only ~19 mm tall, and the single-line label was longer
# than that, so its top end reached up into the panel letter above it.
axD.set_ylabel("ΔE_MM\n(kJ mol⁻¹)")
axD.set_ylim(-305, -178)
axD.set_xlim(-0.45, 5.55)
for s in ("top", "right"):
    axD.spines[s].set_visible(False)
axD.legend(loc="lower right", ncol=2, handlelength=1.8, columnspacing=1.2)
# (the "this panel is arithmetic, not an ordering" note is in the caption)
axD.text(5.0, -182, "all statistics", fontsize=5.4, ha="center",
         style="italic", color="#444444", va="top")

# ===== E: charge-model sensitivity =====================================
# Same frames, same radii, same vdW term; only the ligand charges change.
CHG = {}
for tag in ("2S", "2R"):
    CHG[tag] = json.loads(
        (RES / f"md50_charge_sensitivity_{tag}.json").read_text(encoding="utf-8"))
MODEL_ORDER = ["gasteiger_neutral", "mmff94_neutral",
               "gasteiger_dianion", "mmff94_dianion"]
MODEL_LABEL = {"gasteiger_neutral": "Gasteiger\nneutral",
               "mmff94_neutral": "MMFF94\nneutral",
               "gasteiger_dianion": "Gasteiger\ndianion",
               "mmff94_dianion": "MMFF94\ndianion"}
axE = fig.add_subplot(gs[3, :])
letter(axE, "E", dx=-0.055, dy=1.12)
xe = np.arange(len(MODEL_ORDER))
for j, tag in enumerate(("2S", "2R")):
    vals = [CHG[tag]["models"][m]["dE_Coul_kJ"]["mean"] for m in MODEL_ORDER]
    errs = [CHG[tag]["models"][m]["dE_Coul_kJ"]["sem"] for m in MODEL_ORDER]
    axE.errorbar(xe + (-0.16 if j == 0 else 0.16), vals, yerr=errs, fmt="o",
                 ms=3.6, lw=0.8, capsize=1.8, elinewidth=0.6,
                 color=C["S"] if j == 0 else C["R"],
                 label="(2S) natural" if j == 0 else "(2R) control")
axE.axhline(0, color=C["dark"], lw=0.6)
axE.axvspan(1.5, 3.5, color="#FDF1F1", zorder=0)
axE.set_xticks(xe)
axE.set_xticklabels([MODEL_LABEL[m] for m in MODEL_ORDER], fontsize=6.0)
axE.set_ylabel("ΔE_Coul (kJ mol⁻¹)")
axE.set_xlim(-0.5, 3.5)
for s in ("top", "right"):
    axE.spines[s].set_visible(False)
ymax_e = axE.get_ylim()[1]
# label the two series at the right-hand end instead of carrying a legend box
axE.text(3.30, CHG["2S"]["models"]["mmff94_dianion"]["dE_Coul_kJ"]["mean"] + 14,
         "(2S)", fontsize=5.8, ha="right", va="bottom", color=C["S"],
         fontweight="bold")
axE.text(3.30, CHG["2R"]["models"]["mmff94_dianion"]["dE_Coul_kJ"]["mean"] - 14,
         "(2R)", fontsize=5.8, ha="right", va="top", color=C["R"],
         fontweight="bold")
axE.text(1.60, ymax_e * 0.96, "physiological protonation\n(substituted at fixed "
         "geometry)", fontsize=5.4, ha="left", va="top", style="italic",
         color=C["R"], linespacing=1.3)
spS = CHG["2S"]["spread_kJ"]["dE_Coul"]
# (the "same 301 frames, same radii, same vdW term" note is in the caption)

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig6_mmgbsa.png")
fig.savefig(FIG / "fig6_mmgbsa.pdf")
print("  wrote", FIG / "fig6_mmgbsa.png")
print("  wrote", FIG / "fig6_mmgbsa.pdf")
print()
print("  waterfall (kJ/mol)")
print("  %-14s %9s %9s %9s %9s" % ("run", "dE_MM", "dG_GB", "dG_np", "dG_bind"))
for nice, a, b, c, d in zip(("(2S) natural", "(2R) control"),
                            D_EMM, D_GB, D_NP, D_BIND):
    print("  %-14s %9.1f %9.1f %9.1f %9.1f" % (nice, a, b, c, d))
print("  dG_bind kcal: %.2f / %.2f" % (gbS["dG_bind_kcal"], gbR["dG_bind_kcal"]))
print("  per-frame dG_GB n: %d / %d" % (len(GBPF["2S"]), len(GBPF["2R"])))
