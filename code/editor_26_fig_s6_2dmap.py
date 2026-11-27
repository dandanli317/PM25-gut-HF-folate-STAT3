#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_26_fig_s6_2dmap.py -- Supplementary Figure S6: the 2D interaction map,
redrawn under the strict criterion.

The delivered 2D maps (`STAT3_GROMACS/analysis/interaction_2d_*.png`) are drawn
under the loose N/O-N/O <= 3.5 A rule, label a carboxylic acid as a
"carboxylate", leave one contact as "GLY618 (O/N)" without resolving the atom,
and carry no direction, no window and no uncertainty.  This figure keeps what is
useful about that format -- one picture of who touches whom -- and rebuilds it
from this project's own strict-criterion numbers.

  solid line, red   a Baker-Hubbard hydrogen bond in which the LIGAND donates
  solid line, blue  a Baker-Hubbard hydrogen bond in which the PROTEIN donates
  dashed line, grey a contact that never satisfies the hydrogen-bond geometry
                    in any of the 3,001 production frames

Numbers are occupancy: the percentage of the 3,001 frames (20-50 ns, 10 ps) in
which that pair meets the criterion.  Identities below 5% occupancy are counted
in the panel footer but not drawn.

Data  audit/results/md50_hbond_identity.csv    (2S, strict, image-repaired)
      audit/results/md50_hbond_identity2R.csv (2R, strict, image-repaired)
      audit/results/md50_two_criteria_2S.csv  (both criteria, 2S)
      audit/results/md50_two_criteria_2R.csv  (both criteria, 2R)
      audit/results/md50_metrics.json         (ligand SMILES, for the 2D layout)
output  manuscript/figures/Supplementary_Figure_S6_2d_interaction.png / .pdf
"""
from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
import networkx as nx  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdDepictor  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
ITP = ROOT / "STAT3_GROMACS" / "run_2S" / "run_2S" / "folic.itp"
FIG = ROOT / "manuscript" / "figures"
FIG.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 7, "axes.linewidth": 0.7,
    "legend.frameon": False, "legend.fontsize": 6,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"lig": "#B71C1C", "prot": "#0F4C81", "contact": "#9AA3AC",
     "O": "#C62828", "N": "#1565C0", "C": "#37474F", "bond": "#8A8F96"}
MIN_OCC = 5.0

# --------------------------------------------------------------------------
# ligand 2D layout and the itp -> RDKit atom map
# --------------------------------------------------------------------------
meta = json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))
mol = Chem.AddHs(Chem.MolFromSmiles(meta["ligand"]["smiles"]))
rdDepictor.Compute2DCoords(mol)
CONF = mol.GetConformer()

el, adj, order, sect = {}, defaultdict(set), [], None
for ln in ITP.read_text(encoding="utf-8", errors="replace").splitlines():
    s = ln.split(";")[0].strip()
    if not s:
        continue
    if s.startswith("["):
        sect = s.strip("[] \t").lower()
        continue
    f = s.split()
    if sect == "atoms" and len(f) >= 8:
        i, m = int(f[0]), float(f[7])
        el[i] = ("O" if m > 15.5 else "N" if m > 13.5 else "C" if m > 11.5 else "H")
        order.append(i)
    elif sect == "bonds" and len(f) >= 2:
        a, b = int(f[0]), int(f[1])
        adj[a].add(b)
        adj[b].add(a)

cnt, NAME = Counter(), {}
for i in order:
    cnt[el[i]] += 1
    NAME[i] = f"{el[i]}{cnt[el[i]]}"
NAME2ITP = {v: k for k, v in NAME.items()}

gi = nx.Graph()
for i in order:
    gi.add_node(i, el=el[i])
for i in adj:
    for j in adj[i]:
        if i < j:
            gi.add_edge(i, j)
gm = nx.Graph()
for a in mol.GetAtoms():
    gm.add_node(a.GetIdx(), el=a.GetSymbol())
for b in mol.GetBonds():
    gm.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
matcher = nx.algorithms.isomorphism.GraphMatcher(
    gi, gm, node_match=lambda x, y: x["el"] == y["el"])
assert matcher.is_isomorphic(), "ligand graph does not match the shipped SMILES"
RD2ITP = {v: k for k, v in matcher.mapping.items()}

raw = {i: (CONF.GetAtomPosition(RD2ITP[i] if False else
                                matcher.mapping[i]).x,
           CONF.GetAtomPosition(matcher.mapping[i]).y) for i in order}
heavy = [i for i in order if el[i] != "H"]
cx = float(np.mean([raw[i][0] for i in heavy]))
cy = float(np.mean([raw[i][1] for i in heavy]))
ex = max(abs(raw[i][0] - cx) for i in heavy) or 1.0
ey = max(abs(raw[i][1] - cy) for i in heavy) or 1.0
# normalise into [-1, 1] x [-0.55, 0.55] so the label columns land predictably
POS = {i: ((raw[i][0] - cx) / ex, 0.55 * (raw[i][1] - cy) / ey) for i in order}
print(f"  ligand: {len(order)} atoms, {len(heavy)} heavy, mapped onto the SMILES")


def rows(fname):
    with (RES / fname).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def contacts(fname, loose_min=20.0):
    out = [r for r in rows(fname)
           if float(r["strict_pct"]) == 0.0 and float(r["loose_pct"]) >= loose_min]
    out.sort(key=lambda r: -float(r["loose_pct"]))
    return out


RUNS = [("2S", "(2S) natural", C["lig"], "md50_hbond_identity.csv",
         "md50_two_criteria_2S.csv"),
        ("2R", "(2R) control", C["prot"], "md50_hbond_identity2R.csv",
         "md50_two_criteria_2R.csv")]

fig = plt.figure(figsize=(180 * MM, 186 * MM))
gs = GridSpec(2, 1, figure=fig, hspace=0.34, left=0.02, right=0.98,
              top=0.885, bottom=0.135)


def skeleton(ax):
    for b in mol.GetBonds():
        n1 = mol.GetAtomWithIdx(b.GetBeginAtomIdx())
        n2 = mol.GetAtomWithIdx(b.GetEndAtomIdx())
        if n1.GetSymbol() == "H" or n2.GetSymbol() == "H":
            continue
        i1 = RD2ITP[b.GetBeginAtomIdx()]
        i2 = RD2ITP[b.GetEndAtomIdx()]
        ax.plot([POS[i1][0], POS[i2][0]], [POS[i1][1], POS[i2][1]],
                color=C["bond"], lw=1.0, solid_capstyle="round", zorder=2)
    for a in mol.GetAtoms():
        if a.GetSymbol() == "H":
            continue
        i = RD2ITP[a.GetIdx()]
        col = {"O": C["O"], "N": C["N"]}.get(a.GetSymbol(), C["C"])
        ax.add_patch(Circle(POS[i], 0.030, facecolor=col, edgecolor="none",
                            zorder=3))


for k, (tag, nice, tcol, sf, bf) in enumerate(RUNS):
    ax = fig.add_subplot(gs[k])
    ax.set_axis_off()
    ax.set_xlim(-2.55, 2.55)
    ax.set_ylim(-1.30, 1.30)
    # No panel letter: each block already carries its own title, and the caption
    # does not enumerate (A)/(B).
    ax.set_title(nice, fontsize=7.0, fontweight="bold", color=tcol, pad=4)
    skeleton(ax)

    ann, kept, dropped = [], 0, 0
    for r in rows(sf):
        lip = NAME2ITP.get(r["ligand_atom"])
        if lip is None:
            continue
        occ = float(r["pct_of_window"])
        if occ < MIN_OCC:
            dropped += 1
            continue
        kept += 1
        if r["role"] == "ligand donates":
            txt = (f"{r['ligand_atom']}–H → "
                   f"{r['protein_residue'].capitalize()} {r['protein_atom']}"
                   f"    {occ:.1f}")
            kind = "lig"
        else:
            txt = (f"{r['protein_residue'].capitalize()} {r['protein_atom']}"
                   f"–H → {r['ligand_atom']}    {occ:.1f}")
            kind = "prot"
        ann.append((lip, txt, kind))

    seen = {a[1].split("    ")[0] for a in ann}
    added = 0
    for r in contacts(bf):
        if added >= 4:
            break
        lip = NAME2ITP.get(r["ligand_atom"])
        if lip is None:
            continue
        base = (f"{r['protein_residue'].capitalize()} {r['protein_atom']} ··· "
                f"{r['ligand_atom']}")
        if base in seen:
            continue
        ann.append((lip, f"{base}    {float(r['loose_pct']):.1f}", "contact"))
        seen.add(base)
        added += 1

    left = sorted([a for a in ann if POS[a[0]][0] < 0], key=lambda a: -POS[a[0]][1])
    right = sorted([a for a in ann if POS[a[0]][0] >= 0], key=lambda a: -POS[a[0]][1])

    for col, sign in ((left, -1), (right, +1)):
        m = len(col)
        if not m:
            continue
        for (lip, txt, kind), ly in zip(col, np.linspace(1.06, -1.06, m)):
            x, y = POS[lip]
            colour = {"lig": C["lig"], "prot": C["prot"],
                      "contact": C["contact"]}[kind]
            lx = sign * 1.32
            ls = (0, (2, 1.6)) if kind == "contact" else "-"
            ax.plot([x, lx], [y, ly], color=colour, lw=0.6, ls=ls, zorder=1)
            ax.add_patch(Circle((x, y), 0.038, facecolor=colour,
                                edgecolor="none", zorder=5))
            ax.text(lx + sign * 0.05, ly, txt, fontsize=5.6, color=colour,
                    ha="left" if sign > 0 else "right", va="center", zorder=6)

    ax.text(0.5, -0.12, f"{kept} hydrogen bonds drawn; {dropped} further "
            f"identities below {MIN_OCC:.0f}% occupancy omitted",
            transform=ax.transAxes, fontsize=5.3, ha="center", va="top",
            style="italic", color="#555555")
    print(f"  {tag}: {kept} bonds drawn, {dropped} below threshold, "
          f"{added} contact-only spokes")

handles = [Line2D([], [], color=C["lig"], lw=1.0,
                  label="hydrogen bond, ligand donates"),
           Line2D([], [], color=C["prot"], lw=1.0,
                  label="hydrogen bond, protein donates"),
           Line2D([], [], color=C["contact"], lw=0.9, ls=(0, (2, 1.6)),
                  label="contact only — never satisfies the H-bond geometry")]
fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, 0.982), handlelength=2.2, columnspacing=1.8,
           fontsize=6.3)
# No in-figure criterion note: the thresholds, the occupancy definition and the
# neutral-diacid caveat are all carried by the manuscript caption of
# Supplementary Figure S6.
# (occupancy definition and diacid caveat removed; both are in the caption)
# (cross-reference to Figure 7 removed; the caption carries it)

fig.savefig(FIG / "Supplementary_Figure_S6_2d_interaction.png")
fig.savefig(FIG / "Supplementary_Figure_S6_2d_interaction.pdf")
print("  wrote Supplementary_Figure_S6_2d_interaction.png / .pdf")
