#!/usr/bin/env python -X utf8
"""review_fix_24_text_outside_frame.py -- find every text artist cut by the saved frame.

A y-axis label rotated 90 degrees is centred on its axes, so a label longer than
the axes is tall spills past both ends. When that spill exceeds the 0.1 in pad that
`bbox_inches="tight"` adds, the top or bottom of the label is physically cut in the
delivered PNG. That is what Figure 3 panel A was doing: its y label ran 25.7 px
(2.2 mm) above the top of the image.

This script maps every visible text artist into the delivered PNG frame and
reports any whose box leaves it. Exit code 1 if anything is cut.
"""
from __future__ import annotations

import io
import sys
import types
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig
import matplotlib.text as mtext
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
DPI_SAVE = 300
PAD_IN = 0.1
TOL_PX = 1.0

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
    r = fig.canvas.get_renderer()
    tight = fig.get_tightbbox(r)
    buf = io.BytesIO()
    original(fig, buf, format="png", bbox_inches="tight", dpi=DPI_SAVE)
    buf.seek(0)
    arr = np.asarray(Image.open(buf).convert("L"))
    return fig, arr, tight, r


def main() -> None:
    bad_total = 0
    for label, script in SPECS:
        fig, arr, tight, r = render(ROOT / "audit" / "scripts" / script)
        H, W = arr.shape
        cuts = []
        for t in fig.findobj(mtext.Text):
            s = (t.get_text() or "").strip()
            if not s or not t.get_visible():
                continue
            try:
                bb = t.get_window_extent(renderer=r)
            except Exception:
                continue
            if bb.width <= 0 or bb.height <= 0:
                continue
            fx = fig.dpi
            x0 = (bb.x0 / fx - (tight.x0 - PAD_IN)) * DPI_SAVE
            x1 = (bb.x1 / fx - (tight.x0 - PAD_IN)) * DPI_SAVE
            y0 = (bb.y0 / fx - (tight.y0 - PAD_IN)) * DPI_SAVE
            y1 = (bb.y1 / fx - (tight.y0 - PAD_IN)) * DPI_SAVE
            over = {"top": y1 - H, "bottom": -y0, "left": -x0, "right": x1 - W}
            worst = max(over, key=lambda k: over[k])
            if over[worst] > TOL_PX:
                mm = over[worst] / DPI_SAVE * 25.4
                cuts.append((s[:44], worst, over[worst], mm))
        if cuts:
            bad_total += len(cuts)
            print(f"  {label}: {len(cuts)} text artist(s) cut")
            for s, edge, px, mm in cuts:
                print(f"     {edge:6s} by {px:6.1f} px ({mm:4.1f} mm)  {s!r}")
        else:
            print(f"  {label}: nothing cut")
    print(f"\ntotal cut text artists: {bad_total}")
    return 0 if bad_total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
