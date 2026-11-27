#!/usr/bin/env python -X utf8
"""review_fix_22_fig2_legends_below.py -- move the panel A and D legends under their axes.

Both legends in Figure 2 currently sit above their axes (A at y = 1.055, D at
y = 1.01 in axes coordinates). The request is to move them below.

Doing that safely needs measurement rather than a guessed offset, because what
the legend must clear differs per panel: panel A has x tick labels rotated 42
degrees (a tall block), panel D has a centred x-axis label. The script therefore
places both legends under the axes and then, in-process with savefig
intercepted, measures the legend box against the axes box, every x tick label and
the x-axis label, pushing the anchor down until nothing intersects.

An overlap is counted only when the two boxes intersect by more than 1 pt in both
dimensions, which ignores the hairline contacts that matplotlib's own padding
already prevents.
"""
from __future__ import annotations

import re
import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "audit" / "scripts" / "editor_08_fig3_composite.py"

# regexes that set the two anchors (group 1 = everything before the y value)
ANCHOR_A = r'(loc="upper center",\s*bbox_to_anchor=\(0\.5,\s*)(-?[\d.]+)(\))'
ANCHOR_D = r'(loc="upper left",\s*bbox_to_anchor=\(0\.0,\s*)(-?[\d.]+)(\))'


def intersects(a, b, tol=1.0) -> bool:
    dx = min(a.x1, b.x1) - max(a.x0, b.x0)
    dy = min(a.y1, b.y1) - max(a.y0, b.y0)
    return dx > tol and dy > tol


def capture(y_a: float, y_d: float) -> mfig.Figure:
    src = SCRIPT.read_text(encoding="utf-8-sig")
    src, n1 = re.subn(ANCHOR_A, lambda m: f"{m.group(1)}{y_a:.3f}{m.group(3)}", src, count=1)
    src, n2 = re.subn(ANCHOR_D, lambda m: f"{m.group(1)}{y_d:.3f}{m.group(3)}", src, count=1)
    if n1 != 1 or n2 != 1:
        raise SystemExit(f"anchor patterns not found exactly once (A:{n1}, D:{n2})")
    holder: dict[str, mfig.Figure] = {}
    original = mfig.Figure.savefig
    mfig.Figure.savefig = lambda self, *a, **k: holder.setdefault("fig", self)
    mod = types.ModuleType("figmod")
    mod.__file__ = str(SCRIPT)
    try:
        exec(compile(src, str(SCRIPT), "exec"), mod.__dict__)
    finally:
        mfig.Figure.savefig = original
    return holder["fig"]


def check(fig: mfig.Figure) -> dict:
    """Does each legend clear the axes, the x tick labels and the x-axis label?"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    out = {}
    for name in ("A", "D"):
        ax = next(a for a in fig.axes if getattr(a, "_dsh_letter", None) == name)
        leg = ax.get_legend()
        if leg is None:
            out[name] = {"error": "no legend"}
            continue
        lb = leg.get_window_extent(renderer=r)
        ab = ax.get_window_extent(renderer=r)
        hits = []
        if intersects(lb, ab):
            hits.append("axes")
        for t in ax.get_xticklabels():
            if (t.get_text() or "").strip() and t.get_visible():
                if intersects(lb, t.get_window_extent(renderer=r)):
                    hits.append(f"xtick:{t.get_text()[:16]}")
        xl = ax.xaxis.label
        if (xl.get_text() or "").strip() and intersects(lb, xl.get_window_extent(renderer=r)):
            hits.append("xlabel")
        out[name] = {"hits": hits,
                     "leg_bottom_pt": round(lb.y0, 1),
                     "axes_bottom_pt": round(ab.y0, 1),
                     "below_axes": lb.y1 < ab.y0}
    return out


def main() -> None:
    # make the two axes identifiable in the captured figure
    src = SCRIPT.read_text(encoding="utf-8-sig")
    if "_dsh_letter" not in src:
        raise SystemExit("expected the letter() helper to tag axes; see main()")

    y_a, y_d = -0.12, -0.06
    for step in range(14):
        fig = capture(y_a, y_d)
        res = check(fig)
        ok = all(not v.get("hits") for v in res.values())
        print(f"step {step:2d}  A y={y_a:+.3f} hits={res['A'].get('hits')}   "
              f"D y={y_d:+.3f} hits={res['D'].get('hits')}")
        if ok:
            print(f"\nCLEAR: A anchor {y_a:.3f}, D anchor {y_d:.3f}")
            return
        if res["A"].get("hits"):
            y_a -= 0.02
        if res["D"].get("hits"):
            y_d -= 0.02
    raise SystemExit("did not converge")


if __name__ == "__main__":
    sys.exit(main())
