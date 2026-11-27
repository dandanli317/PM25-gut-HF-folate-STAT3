#!/usr/bin/env python -X utf8
"""review_fix_21_figure_overlap_check.py -- did narrowing the canvas crowd any labels?

The width fix was applied blind. A first version of this check compared the
axis-aligned bounding boxes of every pair of text artists and reported dozens of
"overlaps" in the *original* figures too: labels drawn at 45 degrees have large
axis-aligned boxes that intersect even when the glyphs do not, and with
``savefig.bbox = "tight"`` text legitimately extends past the canvas. Both
metrics were therefore measuring the wrong thing.

What narrowing the canvas actually endangers is the spacing between *adjacent
axis tick labels*: the axes shrink but the font sizes do not. So this version
measures, for every axes, the smallest gap along x between consecutive x tick
labels and along y between consecutive y tick labels, and compares that minimum
before (original canvas) and after (narrowed canvas). A gap that crosses zero is
a genuine collision; a gap that shrinks by more than 50% is flagged for review.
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
SCRIPTS = ROOT / "audit" / "scripts"

SPECS = [
    ("editor_23_fig1_discovery.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
    ("editor_08_fig3_composite.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)(,)", 7.09),
    ("editor_24_fig3_singlecell.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
    ("editor_19_fig5_docking.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
    ("editor_18_fig7_energetics.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
    ("editor_17_fig8_mmgbsa.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
    ("editor_13_fig_criteria.py", r"(FIG_W, FIG_H = )([\d.]+)( \* MM)", 180.0),
    ("editor_20_fig10_framework.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", 180.0),
]


def capture(script: Path, canvas_mm: float | None, pattern: str) -> mfig.Figure:
    src = script.read_text(encoding="utf-8-sig")      # strip a UTF-8 BOM if present
    if canvas_mm is not None:
        src, n = re.subn(pattern, lambda m: f"{m.group(1)}{canvas_mm:.1f}{m.group(3)}", src, count=1)
        if n != 1:
            raise SystemExit(f"pattern not found once in {script.name}")
    holder: dict[str, mfig.Figure] = {}
    original = mfig.Figure.savefig

    def fake(self, *a, **k):
        holder.setdefault("fig", self)

    mfig.Figure.savefig = fake
    mod = types.ModuleType("figmod")
    mod.__file__ = str(script)
    try:
        exec(compile(src, str(script), "exec"), mod.__dict__)
    finally:
        mfig.Figure.savefig = original
    if "fig" not in holder:
        raise SystemExit(f"{script.name} never called savefig")
    return holder["fig"]


def gap_along(labels, axis: str) -> float | None:
    """Smallest gap between consecutive label boxes along `axis` (pt)."""
    if len(labels) < 2:
        return None
    spans = []
    for bb in labels:
        spans.append((bb.x0, bb.x1) if axis == "x" else (bb.y0, bb.y1))
    spans.sort()
    gaps = [spans[i + 1][0] - spans[i][1] for i in range(len(spans) - 1)]
    return min(gaps) if gaps else None


def analyse(fig: mfig.Figure) -> dict:
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    out = {}
    for ai, ax in enumerate(fig.axes):
        for axis in ("x", "y"):
            labels = []
            for t in getattr(ax, f"get_{axis}ticklabels")():
                if not (t.get_text() or "").strip() or not t.get_visible():
                    continue
                try:
                    labels.append(t.get_window_extent(renderer=r))
                except Exception:
                    pass
            g = gap_along(labels, axis)
            if g is not None:
                out[f"ax{ai}.{axis}"] = round(g, 2)
    return out


def main() -> None:
    flagged = []
    for name, pattern, orig_mm in SPECS:
        script = SCRIPTS / name
        wide = analyse(capture(script, orig_mm, pattern))
        narrow = analyse(capture(script, None, pattern))
        print(f"--- {name}")
        worst = 0
        for key in sorted(set(wide) | set(narrow)):
            a, b = wide.get(key), narrow.get(key)
            if a is None or b is None:
                continue
            note = ""
            if b <= 0 < a:
                note = "  <-- NOW COLLIDING"
                worst = max(worst, 2)
            elif a > 0 and b < 0.5 * a:
                note = "  <-- gap halved"
                worst = max(worst, 1)
            if note or b <= 0:
                print(f"    {key:8s} gap {a:6.2f} -> {b:6.2f} pt{note}")
        if worst == 0:
            print("    no axis-label gap became tighter than half its previous value")
        else:
            flagged.append((name, worst))

    print(f"\nfigures with a crowding concern: {len(flagged)}")
    for name, w in flagged:
        print(f"  {name}: {'COLLISION' if w == 2 else 'gap halved'}")
    return 0 if not flagged else 1


if __name__ == "__main__":
    sys.exit(main())
