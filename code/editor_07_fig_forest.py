#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_07_fig_forest.py -- redraw Figure 3E (cross-cohort meta-analysis).

Why the old figure had to be replaced
-------------------------------------
`workspace_split/Cardiovascular_Toxicology_submission/figures/Figure_forest_plot.png`
is titled "Fixed-Effects, Inverse-Variance Weighting", shows a **top-20** selection,
and prints a combined p of 0.001 for every one of them — while the manuscript
Methods state that the **primary** model is random-effects (DerSimonian-Laird)
and that BH correction was applied across all 59 genes.  Three numbers therefore
disagreed with each other (20 in the figure, 23 in the old text, 29 in the
recomputation).

What this script draws instead
------------------------------
* primary model = DerSimonian-Laird random effects, recomputed from the per-gene
  limma statistics of the three cohorts (the same code path as
  audit/scripts/editor_03_core_subset.py);
* the **19 genes** with BH-FDR < 0.05 are shown, sorted by combined effect;
* per-cohort estimates are plotted as coloured points with 95% CI, the combined
  estimate as a black diamond;
* the 8 genes of the prioritised core (Table 2) are highlighted, and the
  network hubs are flagged;
* a right-hand panel gives theta [95% CI], FDR and I^2, so nothing has to be
  read off a position.

output
  manuscript/figures/Supplementary_Figure_S4_forest_fullsize.png / .pdf
  audit/results/fig3E_forest_data.csv   (the plotted numbers)
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission" / "datasets"
WS = ROOT / "workspace_split"
FIG = ROOT / "manuscript" / "figures"
OUT = ROOT / "audit" / "results"
FIG.mkdir(parents=True, exist_ok=True)
SUPP_STEM = "Supplementary_Figure_S4_forest_fullsize"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9, "axes.linewidth": 0.8, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 7,
    "xtick.direction": "in", "ytick.direction": "out",
    "xtick.major.width": 0.8, "ytick.major.width": 0.6,
    "xtick.minor.visible": True, "xtick.minor.width": 0.5,
    "legend.frameon": False, "legend.fontsize": 7,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"blue": "#0F4C81", "orange": "#E07B39", "green": "#2E7D32",
     "grey": "#8A8A8A", "shade": "#EFEFEF", "dark": "#111111"}

# --------------------------------------------------------------------------
# data: recompute the DL random-effects meta-analysis
# --------------------------------------------------------------------------
panel = [x.strip().upper() for x in
         (WS / "gutMGene_v2_triple_genes.txt").read_text(encoding="utf-8").splitlines()
         if x.strip()]
core = {r["gene"] for r in
        json.loads((OUT / "core_subset_derivation.json").read_text(encoding="utf-8"))["core"]}
hubs = set()
with open(WS / "network_pharmacology_59gene" / "hub_genes.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["Hub_Status"].strip() == "Hub":
            hubs.add(r["Gene"].strip().upper())

FILES = {"GSE57338": ("GSE57338_59gene_validation.json", "n=313"),
         "GSE76701": ("GSE76701_59gene_validation.json", "n=8"),
         "GSE21610": ("GSE21610_59gene_LVAD_validation.json", "n=68")}
COH = {}
for name, (fn, note) in FILES.items():
    d = json.loads((D / fn).read_text(encoding="utf-8"))
    COH[name] = {g.upper(): r for g, r in d["results"].items()}
    COH[name]["_note"] = note


def bh(p):
    n, o, out, prev = len(p), np.argsort(p), np.ones(len(p)), 1.0
    for r in range(n - 1, -1, -1):
        i = o[r]
        prev = min(prev, p[i] * n / (r + 1))
        out[i] = prev
    return out.tolist()


rec = {}
for g in panel:
    est, se, names = [], [], []
    for name in FILES:
        r = COH[name].get(g)
        if not r or not r.get("t_statistic") or not r.get("log2FC"):
            continue
        s = abs(r["log2FC"] / r["t_statistic"])
        if s <= 0 or not np.isfinite(s):
            continue
        est.append(float(r["log2FC"])); se.append(s); names.append(name)
    if len(est) < 2:
        continue
    est, se = np.array(est), np.array(se)
    w = 1 / se ** 2
    tf = float((w * est).sum() / w.sum())
    Q = float((w * (est - tf) ** 2).sum())
    k = len(est)
    # DerSimonian-Laird variance: tau2 = (Q - (k-1)) / C with
    # C = sum(w) - sum(w**2)/sum(w).  Using w.sum() instead of C understates
    # tau2 and turns the random-effects model into a near fixed-effect one.
    c_term = float(w.sum() - (w ** 2).sum() / w.sum())
    tau2 = max(0.0, (Q - (k - 1)) / c_term) if c_term > 0 else 0.0
    wr = 1 / (se ** 2 + tau2)
    tr = float((wr * est).sum() / wr.sum())
    sr = float(math.sqrt(1 / wr.sum()))
    rec[g] = {"theta": tr, "se": sr, "p": float(2 * stats.norm.sf(abs(tr / sr))),
              "Q": Q, "I2": max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0,
              "k": k, "theta_fixed": tf,
              "cohorts": {n: (float(COH[n][g]["log2FC"]),
                              abs(float(COH[n][g]["log2FC"] / COH[n][g]["t_statistic"])))
                          for n in names}}
ks = sorted(rec, key=lambda g: rec[g]["p"])
for g, q in zip(ks, bh([rec[g]["p"] for g in ks])):
    rec[g]["fdr"] = q

shown = [g for g in ks if rec[g]["fdr"] < 0.05]
shown.sort(key=lambda g: rec[g]["theta"])          # most negative at the top
n_nom = sum(1 for g in rec if rec[g]["p"] < 0.05)
print(f"  {len(rec)} genes with >=2 cohorts; {n_nom} nominal p<0.05; "
      f"{len(shown)} BH-FDR<0.05 -> plotted")
print(f"  core genes plotted: {len(set(shown) & core)}/{len(core)}; "
      f"hubs plotted: {len(set(shown) & hubs)}")

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
n = len(shown)
fig = plt.figure(figsize=(7.4, 0.215 * n + 1.55))
gs = fig.add_gridspec(1, 2, width_ratios=[3.0, 1.62], wspace=0.04)
ax = fig.add_subplot(gs[0, 0])
axt = fig.add_subplot(gs[0, 1], sharey=ax)
axt.axis("off")

COHCOL = {"GSE57338": C["blue"], "GSE76701": C["orange"], "GSE21610": C["green"]}
OFF = {"GSE57338": -0.26, "GSE76701": 0.0, "GSE21610": 0.26}
MARK = {"GSE57338": "o", "GSE76701": "s", "GSE21610": "^"}

for y, g in enumerate(shown):
    r = rec[g]
    for name, (b, s) in r["cohorts"].items():
        yy = y + OFF[name]
        ax.plot([b - 1.96 * s, b + 1.96 * s], [yy, yy], color=COHCOL[name],
                lw=0.55, alpha=0.75, solid_capstyle="butt", zorder=2)
        ax.plot(b, yy, MARK[name], ms=3.0, mfc=COHCOL[name], mec="white",
                mew=0.3, zorder=3)
    lo, hi = r["theta"] - 1.96 * r["se"], r["theta"] + 1.96 * r["se"]
    is_core = g in core
    ax.plot([lo, hi], [y, y], color=C["dark"] if is_core else C["grey"],
            lw=1.15 if is_core else 0.8, zorder=4, solid_capstyle="butt")
    ax.plot(r["theta"], y, "D", ms=4.2 if is_core else 3.2,
            mfc=C["dark"] if is_core else "white",
            mec=C["dark"] if is_core else C["grey"], mew=0.8, zorder=5)

ax.axvline(0, color="black", lw=0.7, zorder=1)
ax.set_yticks(range(n))
ax.set_yticklabels([f"{g}{' \u2020' if g in hubs else ''}" for g in shown],
                   fontsize=7.2)
for lbl, g in zip(ax.get_yticklabels(), shown):
    if g in core:
        lbl.set_fontweight("bold")
ax.set_ylim(-0.75, n - 0.25)
ax.invert_yaxis()
ax.set_xlabel("log$_2$ fold change, HF vs NF (95% CI)")
ax.grid(axis="x", color=C["shade"], lw=0.6, zorder=0)
# No panel letter: this is one figure (forest + value table), not a panel of a
# larger one. The stray "E" was left over from an earlier multi-panel layout.

# right-hand table
axt.set_ylim(ax.get_ylim())
x0, x1, x2, x3 = 0.02, 0.40, 0.68, 0.86
for lab, xx in (("\u03b8 (95% CI)", x0), ("FDR", x2), ("I$^2$ (%)", x3)):
    axt.text(xx, -0.95, lab, fontsize=7, fontweight="bold", va="bottom")
for y, g in enumerate(shown):
    r = rec[g]
    axt.text(x0, y, f"{r['theta']:+.2f} ({r['theta'] - 1.96 * r['se']:+.2f}, "
                    f"{r['theta'] + 1.96 * r['se']:+.2f})", fontsize=6.5, va="center")
    axt.text(x2, y, f"{r['fdr']:.1e}", fontsize=6.5, va="center")
    axt.text(x3, y, f"{r['I2']:.0f}", fontsize=6.5, va="center")

legend = [Line2D([], [], marker=MARK[k], ls="", ms=3.4, mfc=COHCOL[k],
                 mec="white", mew=0.3, label=f"{k} ({FILES[k][1]})")
          for k in FILES]
legend += [Line2D([], [], marker="D", ls="", ms=4.2, mfc=C["dark"], mec=C["dark"],
                  label="combined, random effects (core gene)"),
           Line2D([], [], marker="D", ls="", ms=3.2, mfc="white", mec=C["grey"],
                  label="combined, random effects"),
           Line2D([], [], ls="", marker="", label="\u2020 network hub (degree \u2265 37)")]
ax.legend(handles=legend, loc="lower left", frameon=True,
          facecolor="white", edgecolor="none", framealpha=0.95,
          handletextpad=0.4, borderaxespad=0.8, labelspacing=0.3, fontsize=6.4)

# No in-figure explanatory footer: methods, counts and the core membership are
# all carried by the manuscript caption of Supplementary Figure S4.

for ext in ("png", "pdf"):
    keep_ticks_in_range(fig)
    fig.savefig(FIG / f"{SUPP_STEM}.{ext}", bbox_inches="tight")
plt.close(fig)
print(f"  wrote {FIG / (SUPP_STEM + '.png')} and .pdf")

# plotted numbers
with open(OUT / "fig3E_forest_data.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "in_core", "hub", "theta_random", "ci_low", "ci_high",
                "fdr", "I2_pct", "k",
                "log2FC_GSE57338", "log2FC_GSE76701", "log2FC_GSE21610"])
    for g in shown:
        r = rec[g]
        w.writerow([g, int(g in core), int(g in hubs), round(r["theta"], 4),
                    round(r["theta"] - 1.96 * r["se"], 4),
                    round(r["theta"] + 1.96 * r["se"], 4),
                    f"{r['fdr']:.3e}", round(r["I2"], 1), r["k"]] +
                   [round(r["cohorts"][c][0], 4) if c in r["cohorts"] else ""
                    for c in FILES])
print(f"  wrote {OUT / 'fig3E_forest_data.csv'}")
