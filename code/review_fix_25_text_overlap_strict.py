#!/usr/bin/env python -X utf8
"""review_fix_25_text_overlap_strict.py -- strict in-figure text overlap check.

Three earlier versions of this check each missed or invented overlaps, so this one
encodes what was learned:

  * threshold is 0.5% of the smaller box, not 5% or 10% -- the Figure 8 defect was a
    0.5 mm intrusion of "Edge stress test" into the evidence column, which is 2.3%
    of that title box and was invisible at the earlier thresholds;
  * rotated labels are skipped, because their axis-aligned boxes intersect long
    before the glyphs do (Figure 3 reports 31 such pairs, none of them real);
  * legend texts are skipped, because they are positioned by the legend layout and
    their pre-draw extents are meaningless;
  * annotations are measured on their text only, because
    `Annotation.get_window_extent()` includes the arrow patch, which made Figure 4
    look as though three annotations collided when they are 15-52 px apart.

Exits 1 if anything overlaps.
"""
from __future__ import annotations

import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig
import matplotlib.text as mtext
from matplotlib.legend import Legend
from matplotlib.text import Annotation
from matplotlib.transforms import Bbox

ROOT = Path(__file__).resolve().parents[2]
FRAC = 0.005
MIN_PX = 0.3

SPECS = [
    ("Figure 1", "editor_23_fig1_discovery.py"),
    ("Figure 2", "editor_08_fig3_composite.py"),
    ("Figure 3", "editor_24_fig3_singlecell.py"),
    ("Figure 4", "editor_19_fig5_docking.py"),
    ("Figure 5", "editor_18_fig7_energetics.py"),
    ("Figure 6", "editor_17_fig8_mmgbsa.py"),
    ("Figure 7", "editor_13_fig_criteria.py"),
    ("Figure 8", "editor_20_fig10_framework.py"),
]


def render(script: Path):
    src = script.read_text(encoding="utf-8-sig")
    holder: dict[str, mfig.Figure] = {}
    original = mfig.Figure.savefig
    mfig.Figure.savefig = lambda self, *a, **k: holder.setdefault("fig", self)
    mod = types.ModuleType("figmod")
    mod.__file__ = str(script)
    try:
        exec(compile(src, str(script), "exec"), mod.__dict__)
    finally:
        mfig.Figure.savefig = original
    fig = holder["fig"]
    fig.canvas.draw()
    return fig, fig.canvas.get_renderer()


def text_box(t, fig, renderer):
    """Text-only bbox; for an Annotation this excludes its arrow patch."""
    if isinstance(t, Annotation):
        anchor = t.get_transform().transform(t.get_position())
        tmp = mtext.Text(0, 0, t.get_text(), fontsize=t.get_fontsize(),
                         fontweight=t.get_fontweight(),
                         fontfamily=t.get_fontfamily(),
                         ha=t.get_ha(), va=t.get_va())
        tmp.set_figure(fig)
        bb = tmp.get_window_extent(renderer=renderer)
        return Bbox.from_extents(bb.x0 + anchor[0], bb.y0 + anchor[1],
                                 bb.x1 + anchor[0], bb.y1 + anchor[1])
    return t.get_window_extent(renderer=renderer)


def main() -> None:
    total = 0
    for label, script in SPECS:
        fig, r = render(ROOT / "audit" / "scripts" / script)
        legend_ids = set()
        for lg in fig.findobj(Legend):
            for t in lg.get_texts():
                legend_ids.add(id(t))
        items = []
        for t in fig.findobj(mtext.Text):
            s = (t.get_text() or "").strip()
            if not s or not t.get_visible() or id(t) in legend_ids:
                continue
            if abs(t.get_rotation()) > 1:          # rotated: AABB is not the glyph box
                continue
            try:
                bb = text_box(t, fig, r)
            except Exception:
                continue
            if bb.width > 0 and bb.height > 0:
                items.append((s.replace("\n", " ")[:34], bb))
        hits = []
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                (si, a), (sj, b) = items[i], items[j]
                dx = min(a.x1, b.x1) - max(a.x0, b.x0)
                dy = min(a.y1, b.y1) - max(a.y0, b.y0)
                if dx <= MIN_PX or dy <= MIN_PX:
                    continue
                small = min(a.width * a.height, b.width * b.height)
                frac = dx * dy / small if small > 0 else 0
                if frac >= FRAC:
                    hits.append((frac, si, sj, dx, dy))
        total += len(hits)
        if hits:
            print(f"  {label}: {len(hits)} overlap(s)")
            for frac, si, sj, dx, dy in sorted(hits, reverse=True)[:6]:
                print(f"     {frac*100:5.2f}%  {si!r} x {sj!r}   dx {dx:.2f} dy {dy:.2f} px")
        else:
            print(f"  {label}: clean")
    print(f"\ntotal overlapping pairs: {total}")
    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
