#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_23_fig1_discovery.py -- Figure 1: discovery layer.

  A  set arithmetic: the exposure arm adds no constraint, so the "triple"
     intersection is arithmetically a double one
  B  the 59-gene STRING network (58 retrieved, 712 edges, 12 hubs at degree >= 37)
  C  over-representation of the panel (top 12 KEGG terms)

Each panel states its units, the counts carry their source, and the network panel
records that degree is curated topology, not regulatory hierarchy.

Data
  workspace_split/PM25_HF_Project_Package_v3/02_Datasets/CTD_gutMGene/PM25_exposure_target_genes.txt
  workspace_split/gutMGene_v2_human_causal_genes.txt
  workspace_split/HF_DEGs_gene_list.txt
  workspace_split/PM25_gutMGene_v2_intersection_genes.txt
  workspace_split/gutMGene_v2_triple_genes.txt
  workspace_split/network_pharmacology_59gene/PPI_network.tsv
  workspace_split/network_pharmacology_59gene/hub_genes.tsv
  audit/corrected/enrichment/KEGG_enrichment.tsv   (header-corrected copy)

output  manuscript/figures/fig1_discovery.png / .pdf  (delivered 171.9 x 154.6 mm, 300 dpi; canvas 165.8 mm, tight bbox)
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from figure_ticks import keep_ticks_in_range  # noqa: E402
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import networkx as nx  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
NET = WS / "network_pharmacology_59gene"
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
C = {"pm25": "#7FA7C9", "gut": "#C97B3C", "hf": "#4D7CA5", "dark": "#111111",
     "hub": "#B71C1C", "node": "#5A8FB8", "shade": "#F2F2F2", "grey": "#9E9E9E"}


def read_list(p):
    return {ln.strip() for ln in Path(p).read_text(encoding="utf-8").splitlines()
            if ln.strip()}


PM25 = read_list(WS / "PM25_HF_Project_Package_v3" / "02_Datasets" / "CTD_gutMGene"
                 / "PM25_exposure_target_genes.txt")
GUT = read_list(WS / "gutMGene_v2_human_causal_genes.txt")
HF = read_list(WS / "HF_DEGs_gene_list.txt")
PM_GUT = read_list(WS / "PM25_gutMGene_v2_intersection_genes.txt")
TRIPLE = read_list(WS / "gutMGene_v2_triple_genes.txt")
assert len(TRIPLE) == 59, len(TRIPLE)
assert PM_GUT == (GUT & PM25), "the shipped intersection must equal the computed one"
GUT_IN_PM25 = len(GUT & PM25)
SHARE = 100.0 * GUT_IN_PM25 / len(GUT)
print(f"  PM2.5 {len(PM25)}, gutMGene {len(GUT)}, HF {len(HF)}, "
      f"PM2.5∩gut {len(PM_GUT)}, triple {len(TRIPLE)}")

fig = plt.figure(figsize=(165.8 * MM, 158 * MM))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 0.86],
              width_ratios=[0.86, 1.14], hspace=0.34, wspace=0.10,
              left=0.075, right=0.985, top=0.935, bottom=0.085)


def letter(ax, s, dx=-0.16, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9.2,
            fontweight="bold", va="bottom", ha="left")


# ===== A: set arithmetic =================================================
axA = fig.add_subplot(gs[0, 0])
letter(axA, "A", dx=-0.22)
labels = ["PM2.5\ntargets (CTD)", "PM2.5 ∩\ngutMGene", "∩ HF DEGs\n= the panel"]
counts = [len(PM25), len(PM_GUT), len(TRIPLE)]
x = np.arange(3)
axA.bar(x, counts, color=[C["pm25"], C["gut"], C["hf"]], edgecolor="none",
        width=0.60)
axA.set_yscale("log")
axA.set_ylim(30, 90000)
axA.set_xlim(-0.62, 2.62)
axA.set_xticks(x)
axA.set_xticklabels(labels, fontsize=5.9)
axA.set_ylabel("genes (count, log scale)")
for xi, v in zip(x, counts):
    axA.text(xi, v * 1.45, f"{v:,}", ha="center", fontsize=6.6,
             fontweight="bold")
for s in ("top", "right"):
    axA.spines[s].set_visible(False)
# No in-figure notes: the 202-of-214 containment, the "removes only 12 genes"
# statement and the network composition are all in the Figure 1 caption.


# ===== B: STRING network =================================================
axB = fig.add_subplot(gs[0, 1])
letter(axB, "B", dx=-0.10)
edges = list(csv.DictReader((NET / "PPI_network.tsv").open(encoding="utf-8"),
                            delimiter="\t"))
deg = {}
for r in csv.DictReader((NET / "hub_genes.tsv").open(encoding="utf-8"),
                        delimiter="\t"):
    deg[r["Gene"].strip().upper()] = (int(r["Degree"]),
                                      r["Hub_Status"].strip() == "Hub")
G = nx.Graph()
for r in edges:
    a, b = r["preferredName_A"], r["preferredName_B"]
    if a in deg and b in deg:
        G.add_edge(a, b, w=float(r["score"]))
present = list(G.nodes)
HUBS = sorted([g for g in present if deg[g][1]], key=lambda g: -deg[g][0])
pos = nx.spring_layout(G, seed=11, k=0.55 / np.sqrt(len(present)),
                       iterations=400)
for u, v in G.edges():
    axB.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
             color="#CDD1D6", lw=0.22, zorder=1)
axB.scatter([pos[g][0] for g in present], [pos[g][1] for g in present],
            s=[16 + 2.3 * deg[g][0] for g in present],
            c=[C["hub"] if deg[g][1] else C["node"] for g in present],
            edgecolor="white", linewidth=0.4, zorder=2)
axB.set_axis_off()
# No in-figure panel title: the manuscript caption carries the network
# description (version, retrieved count, edges, hub threshold).
# Legend placed BELOW the axes: inside the lower-left corner it sat on top of
# the network nodes.
axB.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.8, color=C["hub"],
                           label="hub (degree ≥ 37)"),
                    Line2D([], [], marker="o", ls="", ms=3.0, color=C["node"],
                           label="non-hub")],
           loc="upper left", bbox_to_anchor=(-0.02, -0.035), ncol=2,
           handletextpad=0.2, columnspacing=1.0, fontsize=5.6, frameon=False,
           borderaxespad=0.0)
# No in-figure notes under panel B: the hub list and the MGAT3 / VEGFA /
# COL18A1 composition are in the Figure 1 caption.


# ===== C: over-representation ===========================================
axC = fig.add_subplot(gs[1, :])
letter(axC, "C", dx=-0.42, dy=1.10)
pC = axC.get_position()
axC.set_position([0.315, pC.y0 - 0.012, 0.985 - 0.315, pC.height * 0.97])
# the shipped enrichment tables carry a header that does not match their columns;
# audit/results/enrichment_header_fix.json documents the true order and supplies
# a corrected copy, which is the one read here.
KEGG = ROOT / "audit" / "corrected" / "enrichment" / "KEGG_enrichment.tsv"
kegg = list(csv.DictReader(KEGG.open(encoding="utf-8"), delimiter="\t"))
assert {"Term", "Genes", "Adjusted_P_value"} <= set(kegg[0]), kegg[0].keys()
kegg.sort(key=lambda r: float(r["Adjusted_P_value"]))
TOP = kegg[:12][::-1]
lab = [r["Term"].replace(" - Homo sapiens (human)", "") for r in TOP]
val = [-np.log10(float(r["Adjusted_P_value"])) for r in TOP]
y = np.arange(len(TOP))
axC.barh(y, val, color="#8FB0CB", edgecolor="none", height=0.64)
axC.set_yticks(y)
axC.set_yticklabels(lab, fontsize=5.5)
axC.set_xlabel("−log₁₀ BH-adjusted p")
axC.set_xlim(0, max(val) * 1.16)
axC.set_ylim(-0.7, len(TOP) - 0.25)
fdr = -np.log10(0.05)
axC.axvline(fdr, color=C["hub"], lw=0.6, ls=(0, (2, 2)))
axC.text(fdr + 0.35, -0.55, "FDR 0.05", fontsize=5.3, color=C["hub"],
         va="center", ha="left")
for yi, v, r in zip(y, val, TOP):
    axC.text(v + max(val) * 0.012, yi, f"{len(eval(r['Genes']))}", fontsize=5.3,
             va="center")
axC.tick_params(axis="y", length=0)
for s in ("top", "right"):
    axC.spines[s].set_visible(False)
# No in-figure panel title: the manuscript caption carries the KEGG description.

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig1_discovery.png")
fig.savefig(FIG / "fig1_discovery.pdf")
print("  wrote", FIG / "fig1_discovery.png")
print("  wrote", FIG / "fig1_discovery.pdf")
print(f"  network: {len(present)} nodes, {G.number_of_edges()} edges, "
      f"{len(HUBS)} hubs; hubs = {HUBS}")
print(f"  set arithmetic: {len(PM25)} / {len(PM_GUT)} / {len(TRIPLE)}; "
      f"gutMGene inside PM2.5 = {GUT_IN_PM25}/{len(GUT)} ({SHARE:.1f}%)")
