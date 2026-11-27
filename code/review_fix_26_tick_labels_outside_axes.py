#!/usr/bin/env python -X utf8
"""review_fix_26_tick_labels_outside_axes.py -- ticks whose VALUE lies outside the axis limits.

The first version of this check measured whether a tick label's box escaped the
axes frame and reported 1124 hits, all false: a tick label is *supposed* to sit
outside the frame (below the x axis, left of the y axis). Rotated labels made it
worse.

The real defect, found in Supplementary Figure S5, is that the locator produced
tick *values* outside the view interval (e.g. a y tick at 20 with ylim starting at
22.7). matplotlib still draws those labels, and because the value is off-scale it
places the label beyond the frame -- which is how the bottom label of one stacked
panel ended up on top of the top label of the panel below.

So the test is numeric: is each tick value within the axis limits?
"""
from __future__ import annotations

import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig

ROOT = Path(__file__).resolve().parents[2]
TOL = 1e-9

SPECS = [
    ("Fig 1", "editor_23_fig1_discovery.py"),
    ("Fig 2", "editor_08_fig3_composite.py"),
    ("Fig 3", "editor_24_fig3_singlecell.py"),
    ("Fig 4", "editor_19_fig5_docking.py"),
    ("Fig 5", "editor_18_fig7_energetics.py"),
    ("Fig 6", "editor_17_fig8_mmgbsa.py"),
    ("Fig 7", "editor_13_fig_criteria.py"),
    ("Fig 8", "editor_20_fig10_framework.py"),
    ("S3", "editor_09_supp_figures.py"),
    ("S4", "editor_07_fig_forest.py"),
    ("S5", "editor_25_fig_s5_retention.py"),
    ("S6", "editor_26_fig_s6_2dmap.py"),
    ("S7", "editor_27_fig_s7_dynamics.py"),
    ("S1/S2", "md50_05_figures.py"),
]


def render_all(script: Path) -> list[mfig.Figure]:
    src = script.read_text(encoding="utf-8-sig")
    figs: list[mfig.Figure] = []
    import matplotlib.pyplot as plt
    original_save = mfig.Figure.savefig
    mfig.Figure.savefig = lambda self, *a, **k: figs.append(self) if self not in figs else None
    original_close = plt.close
    plt.close = lambda *a, **k: None
    mod = types.ModuleType("figmod")
    mod.__file__ = str(script)
    try:
        exec(compile(src, str(script), "exec"), mod.__dict__)
    finally:
        mfig.Figure.savefig = original_save
        plt.close = original_close
    return figs


def main() -> None:
    total = 0
    for label, script in SPECS:
        try:
            figs = render_all(ROOT / "audit" / "scripts" / script)
        except SystemExit:
            continue
        bad = []
        for fig in figs:
            fig.canvas.draw()
            for ai, ax in enumerate(fig.axes):
                if not ax.axison:          # axis off: ticks are never drawn
                    continue
                for axis, a, b in (("x", *ax.get_xlim()), ("y", *ax.get_ylim())):
                    # limits may be inverted (imshow / invert_yaxis use that); the
                    # interval is what matters, not the order
                    lo, hi = (a, b) if a <= b else (b, a)
                    try:
                        vals = getattr(ax, f"get_{axis}ticks")()
                    except Exception:
                        continue
                    labels = getattr(ax, f"get_{axis}ticklabels")()
                    visible = {round(float(tk.get_position()[1 if axis == "y" else 0]), 6)
                               for tk in labels if tk.get_visible()}
                    out = [v for v in vals
                           if (v < lo - TOL or v > hi + TOL)
                           and round(float(v), 6) in visible]
                    if out:
                        bad.append((ai, axis, [round(float(v), 3) for v in out],
                                    (round(lo, 3), round(hi, 3))))
        total += len(bad)
        if bad:
            print(f"  {label}: {len(bad)} axis/axes with off-range ticks")
            for ai, axis, vals, lim in bad[:5]:
                print(f"     ax{ai} {axis}: ticks {vals} outside lim {lim}")
        else:
            print(f"  {label}: clean")
    print(f"\naxes with off-range ticks: {total}")
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
