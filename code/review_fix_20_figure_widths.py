#!/usr/bin/env python -X utf8
"""review_fix_20_figure_widths.py -- bring every main figure under 174 mm.

The journal's maximum double-column width is 174 mm. Seven of the eight main
figures currently exceed it (178.7-188.2 mm). Every figure script sets
``savefig.bbox = "tight"``, so the delivered width is fixed by the content
bounding box, not by ``figsize``: shrinking the canvas *almost* translates into a
narrower PNG, but the outward overflow (labels, legends outside the axes) is an
absolute length and does not shrink with it. So the width is driven down
empirically, one figure at a time, until the measured PNG is at or below the
target, rather than by assuming the canvas width is the output width.

Target 172 mm leaves 2 mm of slack under the 174 mm hard limit for the PDF
conversion the publisher applies.
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "audit" / "scripts"
FIGS = ROOT / "manuscript" / "figures"
DPI = 300
TARGET_MM = 172.0

# script, regex whose group 1 is the canvas width in mm, output stem
SPECS = [
    ("editor_23_fig1_discovery.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig1_discovery"),
    ("editor_24_fig3_singlecell.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig3_singlecell"),
    ("editor_19_fig5_docking.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig4_docking"),
    ("editor_18_fig7_energetics.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig5_energetics"),
    ("editor_17_fig8_mmgbsa.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig6_mmgbsa"),
    ("editor_13_fig_criteria.py", r"(FIG_W, FIG_H = )([\d.]+)( \* MM)", "fig7_two_criteria"),
    ("editor_20_fig10_framework.py", r"(fig = plt\.figure\(figsize=\()([\d.]+)( \* MM)", "fig8_framework"),
]


def measure(stem: str) -> float:
    p = FIGS / f"{stem}.png"
    return Image.open(p).size[0] / DPI * 25.4


def set_width(script: Path, pattern: str, value: float) -> None:
    txt = script.read_text(encoding="utf-8")
    new, n = re.subn(pattern, lambda m: f"{m.group(1)}{value:.1f}{m.group(3)}", txt, count=1)
    if n != 1:
        raise SystemExit(f"pattern not found once in {script.name}")
    script.write_text(new, encoding="utf-8")


def run(script: Path) -> None:
    r = subprocess.run([sys.executable, "-X", "utf8", str(script)],
                       capture_output=True, text=True, cwd=str(ROOT))
    if r.returncode != 0:
        raise SystemExit(f"{script.name} failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")


def main() -> None:
    print(f"target: <= {TARGET_MM:.0f} mm at {DPI} dpi\n")
    results = []
    for name, pattern, stem in SPECS:
        script = SCRIPTS / name
        before = measure(stem)
        width = float(re.search(pattern, script.read_text(encoding="utf-8")).group(2))
        print(f"--- {stem}: {before:.1f} mm (canvas {width:.0f} mm)")
        if before <= TARGET_MM:
            print("    already within target; left untouched")
            results.append((stem, before, before))
            continue
        for attempt in range(6):
            out = measure(stem)
            if out <= TARGET_MM:
                break
            # shrink the canvas by the overshoot plus a small safety margin
            width -= (out - TARGET_MM) + 0.8
            if width < 140:
                raise SystemExit(f"{stem}: canvas fell below 140 mm, refusing")
            set_width(script, pattern, width)
            run(script)
            out = measure(stem)
            print(f"    attempt {attempt+1}: canvas {width:.1f} mm -> output {out:.1f} mm")
            if out <= TARGET_MM:
                break
        final = measure(stem)
        results.append((stem, before, final))
        print(f"    FINAL {final:.1f} mm {'OK' if final <= TARGET_MM else 'STILL OVER'}")

    print("\n=== summary ===")
    bad = 0
    for stem, b, f in results:
        flag = "OK" if f <= 174 else "OVER"
        if f > 174:
            bad += 1
        print(f"  {stem:26s} {b:6.1f} -> {f:6.1f} mm  {flag}")
    print(f"\nfigures still over 174 mm: {bad}")


if __name__ == "__main__":
    main()
