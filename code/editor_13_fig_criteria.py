#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_13_fig_criteria.py -- Figure 9: the same trajectory under two criteria.

The paper uses a Baker-Hubbard hydrogen bond; a related analysis of the same
system uses a purely geometric "polar contact" (any protein N/O within 3.5 A of
any ligand N/O).  Tables produced under the two definitions are not comparable
number for number, so this figure puts them side by side on identical frames:

  A  what each criterion tests, and how many pairs each retains
  B  contacts per frame over the production window, both enantiomers
  C  (2S) the residue table each criterion produces, side by side
  D  (2R) the same

Everything is read from audit/results/md50_two_criteria_*.{csv,npz,json}, which
md50_27_two_criteria.py writes from one pass over each trajectory, so the two
criteria cannot drift apart by re-analysis.

output  manuscript/figures/fig9_two_criteria.png / .pdf  (delivered 171.4 x 199.3 mm, 300 dpi; canvas 169.8 mm, tight bbox)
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
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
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
C = {"up": "#B71C1C", "down": "#0F4C81", "grey": "#9E9E9E", "dark": "#111111",
     "shade": "#EFEFEF", "orange": "#E07B39", "loose": "#9AA3AC",
     "strict": "#111111", "flag": "#B71C1C"}

SUM = json.loads((RES / "md50_two_criteria_summary.json").read_text(encoding="utf-8"))
TAGS = [("2S", "(2S) natural"), ("2R", "(2R) control")]


def load_pairs(tag):
    with open(RES / f"md50_two_criteria_{tag}.csv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_series(tag):
    z = np.load(RES / f"md50_two_criteria_{tag}.npz")
    return z["time_ns"], z["loose_per_frame"], z["strict_per_frame"]


FIG_W, FIG_H = 169.8 * MM, 208 * MM
fig = plt.figure(figsize=(FIG_W, FIG_H))

# ---------------------------------------------------------------- scaffold
gs = GridSpec(3, 2, figure=fig,
              height_ratios=[0.98, 1.12, 1.12],
              width_ratios=[1.02, 1.0],
              hspace=0.30, wspace=0.10,
              left=0.075, right=0.985, top=0.945, bottom=0.032)

# panel letter relative to a subplot's bounding box in figure coordinates
def letter(ax_or_pos, s):
    pos = ax_or_pos.get_position(fig) if hasattr(ax_or_pos, "get_position") \
        else ax_or_pos
    fig.text(pos.x0 - 0.062, pos.y1 + 0.006, s, fontsize=9.2,
             fontweight="bold", ha="left", va="bottom")


# ==========================================================================
# A -- the two criteria and what each retains
# ==========================================================================
axA = fig.add_subplot(gs[0, 0])
axA.set_axis_off()
axA.set_xlim(0, 1)
axA.set_ylim(0, 1)
letter(axA, "A")


def sketch(ax, x0, yc, loose):
    """one donor-acceptor pair, drawn to a common scale"""
    r = 0.030
    xd, xa = x0 + 0.045, x0 + 0.255
    col = C["loose"] if loose else C["dark"]
    ax.add_patch(Circle((xd, yc), r, facecolor=col, edgecolor="none"))
    ax.add_patch(Circle((xa, yc), r, facecolor=C["down"], edgecolor="none"))
    ax.text(xd, yc, "N/O" if loose else "D", color="white",
            fontsize=4.8, ha="center", va="center")
    ax.text(xa, yc, "N/O" if loose else "A", color="white",
            fontsize=4.8, ha="center", va="center")
    if not loose:                     # explicit hydrogen on the donor
        xh = xd + 0.052
        ax.plot([xd + r, xh], [yc, yc], color=C["dark"], lw=0.9)
        ax.add_patch(Circle((xh, yc), 0.017, facecolor="white",
                            edgecolor=C["dark"], linewidth=0.55, zorder=3))
        ax.text(xh, yc, "H", fontsize=4.4, ha="center", va="center", zorder=4)
    ax.annotate("", xy=(xa - r - 0.004, yc), xytext=(xd + r + 0.004, yc),
                arrowprops=dict(arrowstyle="<->", color=col, lw=0.6,
                                shrinkA=0, shrinkB=0, ls=(0, (2, 1.5))))


# --- the two drawings
axA.text(0.045, 0.975, "strict  \u2014  Baker\u2013Hubbard", fontsize=6.3,
         fontweight="bold", va="top")
axA.text(0.545, 0.975, "loose  \u2014  remote criterion", fontsize=6.3,
         fontweight="bold", va="top")
sketch(axA, 0.020, 0.815, loose=False)
sketch(axA, 0.520, 0.815, loose=True)

# --- what each rule requires
axA.text(0.045, 0.705, "D\u00b7\u00b7\u00b7A \u2264 3.5 \u00c5\n"
                       "H\u00b7\u00b7\u00b7A \u2264 2.5 \u00c5\n"
                       "\u2220D\u2013H\u00b7\u00b7\u00b7A \u2265 120\u00b0",
         fontsize=5.5, va="top", linespacing=1.45)
axA.text(0.545, 0.705, "N/O\u00b7\u00b7\u00b7N/O \u2264 3.5 \u00c5\n"
                       "no hydrogen\nno direction",
         fontsize=5.5, va="top", linespacing=1.45)
axA.text(0.545, 0.500, "direction is unrecoverable", fontsize=5.6,
         fontweight="bold", color=C["flag"], va="top")

# --- what each retains
axA.plot([0.02, 0.98], [0.455, 0.455], color=C["dark"], lw=0.6)
axA.text(0.02, 0.405, "distinct N/O pairs observed", fontsize=5.6, va="center",
         fontweight="bold")
axA.text(0.755, 0.405, "(2S)", fontsize=5.7, va="center", ha="center",
         fontweight="bold")
axA.text(0.915, 0.405, "(2R)", fontsize=5.7, va="center", ha="center",
         fontweight="bold")

count_rows = [
    ("contacts \u2264 3.5 \u00c5", "loose",
     SUM["2S"]["pairs"]["loose"], SUM["2R"]["pairs"]["loose"]),
    ("of which hydrogen bonds", "strict",
     SUM["2S"]["pairs"]["strict"], SUM["2R"]["pairs"]["strict"]),
    ("contacts that are not H-bonds", "loose",
     SUM["2S"]["pairs"]["loose_only"], SUM["2R"]["pairs"]["loose_only"]),
]
for k, (lab, style, v1, v2) in enumerate(count_rows):
    yy = 0.335 - k * 0.072
    axA.add_patch(Rectangle((0.020, yy - 0.011), 0.013, 0.022,
                            facecolor=C[style], edgecolor="none"))
    axA.text(0.042, yy, lab, fontsize=5.6, va="center")
    axA.text(0.755, yy, f"{v1}", fontsize=5.6, va="center", ha="center")
    axA.text(0.915, yy, f"{v2}", fontsize=5.6, va="center", ha="center")

share_s = 100 * SUM["2S"]["pairs"]["strict"] / SUM["2S"]["pairs"]["loose"]
share_r = 100 * SUM["2R"]["pairs"]["strict"] / SUM["2R"]["pairs"]["loose"]
# (the "N% of contacts are hydrogen bonds" summary is in the Figure 7 caption)

# ==========================================================================
# B -- per-frame counts, both enantiomers, shared scale
# ==========================================================================
posB = gs[0, 1].get_position(fig)
# top = posB.y1 (not posB.y1 - 0.035): the inset was pulled down by 7.3 mm, which
# left panel B lower than panel A and put its letter 7.3 mm below the letter A.
inner = GridSpec(2, 1, hspace=0.42,
                 left=posB.x0 + 0.032, right=posB.x1,
                 bottom=posB.y0, top=posB.y1)
series = {tag: load_series(tag) for tag, _ in TAGS}
ymax = max(s[1].max() for s in series.values()) + 1.2

axes_b = []
for k, (tag, nice) in enumerate(TAGS):
    a = fig.add_subplot(inner[k])
    axes_b.append(a)
    t, loose, strict = series[tag]
    a.fill_between(t, 0, loose, step="mid", color=C["loose"], alpha=0.55,
                   linewidth=0, zorder=1)
    a.step(t, strict, where="mid", color=C["strict"], lw=0.7, zorder=3)
    a.set_xlim(20, 50)
    a.set_ylim(0, ymax)
    a.set_ylabel("pairs per\nframe", fontsize=6.2)
    a.text(0.015, 0.94, nice, transform=a.transAxes, fontsize=6.4,
           fontweight="bold", va="top")
    d = SUM[tag]["per_frame"]
    a.text(0.985, 0.94,
           f"loose {d['loose_mean']:.2f} \u00b1 {d['loose_sd']:.2f}\n"
           f"strict {d['strict_mean']:.2f} \u00b1 {d['strict_sd']:.2f}",
           transform=a.transAxes, fontsize=5.5, ha="right", va="top",
           linespacing=1.4)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    if k == 1:
        a.set_xlabel("time (ns)", fontsize=6.6)
    else:
        a.set_xticklabels([])
letter(axes_b[0], "B")

handles = [Line2D([], [], color=C["loose"], lw=3.0, alpha=0.55,
                  label="contacts \u2264 3.5 \u00c5 (loose)"),
           Line2D([], [], color=C["strict"], lw=0.9,
                  label="hydrogen bonds (strict)")]
axes_b[0].legend(handles=handles, loc="lower left",
                 bbox_to_anchor=(0.0, 1.005), ncol=2, handlelength=1.7,
                 columnspacing=1.2, borderpad=0.1)

# ==========================================================================
# C, D -- the residue table each criterion produces
# ==========================================================================
TABLE_ROWS = 8
XCOL = (0.00, 0.215, 0.345, 0.485)
BAR_X, BAR_W = 0.660, 0.240


def draw_table(ax, rows, kind):
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    n = TABLE_ROWS
    top = n + 2.05
    ax.set_ylim(0, top + 0.15)

    if kind == "strict":
        title, tcol = "STRICT  \u2014  Baker\u2013Hubbard hydrogen bond", C["strict"]
        head = ("residue", "atom", "ligand", "who donates")
    else:
        title, tcol = ("LOOSE  \u2014  any N/O\u00b7\u00b7\u00b7N/O \u2264 3.5 \u00c5",
                       "#6B7280")
        head = ("residue", "atom", "ligand", "is a H-bond?")
    ax.text(0.0, top - 0.05, title, fontsize=6.2, fontweight="bold",
            va="top", color=tcol)
    yhead = n + 0.92
    for x, h in zip(XCOL, head):
        ax.text(x, yhead, h, fontsize=5.5, va="bottom")
    ax.text(1.0, yhead, "occupancy (%)", fontsize=5.5, va="bottom", ha="right")
    ax.plot([0, 1], [n + 0.78, n + 0.78], color=C["dark"], lw=0.6)

    for i, r in enumerate(rows):
        y = n - 0.55 - i
        occ = float(r["strict_pct"] if kind == "strict" else r["loose_pct"])
        ax.text(XCOL[0], y, r["protein_residue"].capitalize(), fontsize=5.7,
                va="center")
        ax.text(XCOL[1], y, r["protein_atom"], fontsize=5.7, va="center")
        ax.text(XCOL[2], y, r["ligand_atom"], fontsize=5.7, va="center")
        if kind == "strict":
            who = "ligand" if r["strict_role"] == "ligand donates" else "protein"
            if r.get("strict_role_mixed"):
                who = "both"      # the geometry is satisfied in both directions
            ax.text(XCOL[3], y, who, fontsize=5.7, va="center")
            barcol = C["strict"]
        else:
            is_hb = int(r["strict_frames"]) > 0
            ax.text(XCOL[3], y, "yes" if is_hb else "no", fontsize=5.7,
                    va="center", color=C["dark"] if is_hb else C["flag"],
                    fontweight="normal" if is_hb else "bold")
            barcol = C["loose"]
        ax.add_patch(Rectangle((BAR_X, y - 0.16), BAR_W, 0.32,
                               facecolor=C["shade"], edgecolor="none", zorder=0))
        ax.add_patch(Rectangle((BAR_X, y - 0.16), BAR_W * min(occ, 100) / 100.0,
                               0.32, facecolor=barcol, edgecolor="none",
                               zorder=1))
        ax.text(1.0, y, f"{occ:.1f}", fontsize=5.6, va="center", ha="right")
    # (the "% = fraction of the 3,001 production frames" definition is in the
    #  Figure 7 caption)
for row, (tag, nice) in enumerate(TAGS):
    pb = gs[1 + row, :].get_position(fig)
    pairs = load_pairs(tag)
    strict_rows = [r for r in pairs if int(r["strict_frames"]) > 0][:TABLE_ROWS]
    loose_rows = sorted(pairs, key=lambda r: -float(r["loose_pct"]))[:TABLE_ROWS]
    gap = 0.055
    mid = (pb.x0 + pb.x1) / 2
    wL = (mid - pb.x0) - gap
    axL = fig.add_axes([pb.x0, pb.y0, wL, pb.height])
    axR = fig.add_axes([mid + gap * 0.25, pb.y0, (pb.x1 - mid) - gap * 0.25,
                        pb.height])
    draw_table(axL, strict_rows, "strict")
    draw_table(axR, loose_rows, "loose")
    p = SUM[tag]["pairs"]
    # (the "N contacts, M of them hydrogen bonds" summary line above panels C/D is
    #  carried by the Figure 7 caption)
    fig.text(pb.x0 - 0.062, pb.y1 + 0.006, "C" if tag == "2S" else "D",
             fontsize=9.2, fontweight="bold", ha="left", va="bottom")

keep_ticks_in_range(fig)
fig.savefig(FIG / "fig7_two_criteria.png")
fig.savefig(FIG / "fig7_two_criteria.pdf")
print("  wrote", FIG / "fig9_two_criteria.png")
print("  wrote", FIG / "fig9_two_criteria.pdf")

for tag, _nice in TAGS:
    d = SUM[tag]
    print(f"\n  {tag}: {d['n_frames']} frames, dt {d['dt_ps']:.0f} ps")
    print(f"    pairs   loose {d['pairs']['loose']}, strict "
          f"{d['pairs']['strict']}, loose-only {d['pairs']['loose_only']}")
    print(f"    residues loose {d['residues']['loose']}, strict "
          f"{d['residues']['strict']}, shared {d['residues']['both']}")
    print(f"    per frame loose {d['per_frame']['loose_mean']:.2f} \u00b1 "
          f"{d['per_frame']['loose_sd']:.2f}, strict "
          f"{d['per_frame']['strict_mean']:.2f} \u00b1 "
          f"{d['per_frame']['strict_sd']:.2f}")
    print(f"    frames with any loose {d['per_frame']['frames_with_loose_pct']}%, "
          f"strict {d['per_frame']['frames_with_strict_pct']}%")
