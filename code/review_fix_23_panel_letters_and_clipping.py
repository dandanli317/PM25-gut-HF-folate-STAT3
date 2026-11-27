#!/usr/bin/env python -X utf8
"""review_fix_23_panel_letters_and_clipping.py -- panel letters visible? text clipped?

Two reports could not be confirmed from the source (script letters vs caption
letters agree for every figure), so both are answered on the rendered output.

A. Panel-letter visibility. Every bare A-E text artist is located in the
   *delivered* PNG coordinate system and the ink inside its box is measured. The
   mapping has to go through the tight bounding box, because the canvas frame and
   the saved frame are not the same: `bbox_inches="tight"` grows the saved area by
   `pad_inches` on each side, so a letter drawn outside the canvas can still be in
   the delivered file, and a naive canvas-space test reports a false "empty".

B. Edge clipping. With a tight bbox, every artist is inside the saved area by
   construction; ink on the outermost pixels would therefore mean something is
   clipped by an axes clip box. Reported as ink fraction on the 2-pixel border.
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
PAD_IN = 0.1          # matplotlib's default pad_inches for bbox_inches="tight"

SPECS = [
    ("Figure 1", "editor_23_fig1_discovery.py", "fig1_discovery"),
    ("Figure 2", "editor_08_fig3_composite.py", "fig2_validation_meta"),
    ("Figure 3", "editor_24_fig3_singlecell.py", "fig3_singlecell"),
    ("Figure 4", "editor_19_fig5_docking.py", "fig4_docking"),
    ("Figure 5", "editor_18_fig7_energetics.py", "fig5_energetics"),
    ("Figure 6", "editor_17_fig8_mmgbsa.py", "fig6_mmgbsa"),
    ("Figure 7", "editor_13_fig_criteria.py", "fig7_two_criteria"),
    ("Figure 8", "editor_20_fig10_framework.py", "fig8_framework"),
]


def render(script: Path):
    """Return (figure, delivered PNG array, tight bbox in inches)."""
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
    tight = fig.get_tightbbox(r)          # inches
    buf = io.BytesIO()
    original(fig, buf, format="png", bbox_inches="tight", dpi=DPI_SAVE)
    buf.seek(0)
    arr = np.asarray(Image.open(buf).convert("L"))
    return fig, arr, tight, r


def to_png(bb, fig, tight):
    """Map a canvas-space Bbox (points at fig.dpi) to PNG pixel rows/cols."""
    fx = fig.dpi
    x0 = (bb.x0 / fx - (tight.x0 - PAD_IN)) * DPI_SAVE
    x1 = (bb.x1 / fx - (tight.x0 - PAD_IN)) * DPI_SAVE
    y0 = (bb.y0 / fx - (tight.y0 - PAD_IN)) * DPI_SAVE
    y1 = (bb.y1 / fx - (tight.y0 - PAD_IN)) * DPI_SAVE
    return x0, x1, y0, y1


def ink(arr, x0, x1, y0, y1):
    H, W = arr.shape
    c0, c1 = max(0, int(x0)), min(W, int(x1))
    r0, r1 = max(0, int(H - y1)), min(H, int(H - y0))
    if r1 <= r0 or c1 <= c0:
        return -1.0, False
    reg = arr[r0:r1, c0:c1]
    fully_inside = (x0 >= 0 and x1 <= W and y0 >= 0 and y1 <= H)
    return float((reg < 200).mean()), fully_inside


def main() -> None:
    print("A. panel letters: ink inside the letter box, in the delivered PNG frame\n")
    for label, script, stem in SPECS:
        fig, arr, tight, r = render(ROOT / "audit" / "scripts" / script)
        found = []
        for t in fig.findobj(mtext.Text):
            s = (t.get_text() or "").strip()
            if s in {"A", "B", "C", "D", "E"} and t.get_visible():
                try:
                    bb = t.get_window_extent(renderer=r)
                except Exception:
                    continue
                if bb.width > 0 and bb.height > 0:
                    found.append((s, bb))
        if not found:
            print(f"  {label:9s} no panel letters drawn (schematic by design)")
            continue
        parts = []
        for s, bb in sorted(found, key=lambda kv: kv[0]):
            x0, x1, y0, y1 = to_png(bb, fig, tight)
            f, inside = ink(arr, x0, x1, y0, y1)
            tag = "OK" if f > 0.02 else ("EMPTY" if inside else "OUT-OF-FRAME")
            parts.append(f"{s}:{f*100:4.1f}%{' ' if tag=='OK' else ' '+tag}")
        print(f"  {label:9s} " + "   ".join(parts))

    print("\nB. ink on the 2-pixel border of the delivered PNG (clipping test)\n")
    for label, script, stem in SPECS:
        p = ROOT / "manuscript" / "figures" / f"{stem}.png"
        img = np.asarray(Image.open(p).convert("L"))
        top = float((img[:2, :] < 200).mean()) * 100
        bot = float((img[-2:, :] < 200).mean()) * 100
        left = float((img[:, :2] < 200).mean()) * 100
        right = float((img[:, -2:] < 200).mean()) * 100
        worst = max(top, bot, left, right)
        print(f"  {label:9s} top {top:5.2f}  bottom {bot:5.2f}  left {left:5.2f}  "
              f"right {right:5.2f}   {'OK' if worst < 5 else '<- CHECK'}")


if __name__ == "__main__":
    main()
