#!/usr/bin/env python -X utf8
"""review_fix_27_axis_label_fit.py -- does every axis label fit its own axis?

A rotated y-axis label is centred on its axis, and an x-axis label on the axis
width, so a label longer than the axis spills past both ends. Four figures have
already had this bite: Figure 3 panel A, Supplementary S1 and S2, and Figure 6
panel D -- in each case the spill either got cropped by the tight bounding box or
ran into the panel letter above.

This scans every delivered figure and, for each axes, compares:

    y label height  vs  axes height
    x label width   vs  axes width

and reports the spill on each side. Verdicts:

    OK     label is no longer than the axis
    TIGHT  spill > 0 but <= 2.54 mm -- not cropped (the tight bbox pads by
           0.1 in) but crowding a neighbouring element is possible, and this is
           where Figure 6 panel D failed
    CUT    spill > 2.54 mm -- the end of the label is physically cropped

It also reports, when a panel letter sits above the axes and shares horizontal
range with the y label, the vertical clearance between the two, which is the
quantity that actually collided in Figure 6.
"""
from __future__ import annotations

import sys
import types
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig
import matplotlib.text as mtext

ROOT = Path(__file__).resolve().parents[2]
PAD_MM = 2.54          # matplotlib's default 0.1 in tight-bbox pad
MM = 25.4

SCRIPTS = [
    "editor_23_fig1_discovery.py",
    "editor_08_fig3_composite.py",
    "editor_24_fig3_singlecell.py",
    "editor_19_fig5_docking.py",
    "editor_18_fig7_energetics.py",
    "editor_17_fig8_mmgbsa.py",
    "editor_13_fig_criteria.py",
    "editor_20_fig10_framework.py",
    "editor_09_supp_figures.py",
    "editor_07_fig_forest.py",
    "editor_25_fig_s5_retention.py",
    "editor_26_fig_s6_2dmap.py",
    "editor_27_fig_s7_dynamics.py",
    "md50_05_figures.py",
]

DELIVERED = ("fig1_", "fig2_", "fig3_", "fig4_", "fig5_", "fig6_", "fig7_",
             "fig8_", "Supplementary_Figure_S")


def render(script: Path):
    """Return [(figure, output_basename), ...] for every figure the script saves."""
    src = script.read_text(encoding="utf-8-sig")
    recs: list[tuple[mfig.Figure, str]] = []
    names: dict[int, list[str]] = {}
    order: list[mfig.Figure] = []
    original_save = mfig.Figure.savefig

    def fake(self, fname, *a, **k):
        # one figure can be written under several names (an internal one and the
        # submission one), so collect all of them
        full = str(Path(str(fname)))
        if id(self) not in names:
            names[id(self)] = []
            order.append(self)
        names[id(self)].append(full)

    mfig.Figure.savefig = fake
    import matplotlib.pyplot as plt
    original_close = plt.close
    plt.close = lambda *a, **k: None
    mod = types.ModuleType("figmod")
    mod.__file__ = str(script)
    try:
        exec(compile(src, str(script), "exec"), mod.__dict__)
    finally:
        mfig.Figure.savefig = original_save
        plt.close = original_close
    for fig in order:
        delivered = [p_ for p_ in names[id(fig)]
                     if "manuscript" in Path(p_).parts and "figures" in Path(p_).parts]
        if delivered:
            recs.append((fig, Path(delivered[0]).name))
    return recs


def letters_of(fig):
    out = []
    for t in fig.findobj(mtext.Text):
        s = (t.get_text() or "").strip()
        if s in {"A", "B", "C", "D", "E", "F", "G", "H"} and t.get_visible() \
                and t.get_fontsize() >= 8.5 and t.get_fontweight() in ("bold", "demibold"):
            ax = [a for a in fig.axes if t in a.texts]
            if ax:
                out.append((t, ax[0]))
    return out


def main() -> None:
    rows = []
    checked: dict[str, int] = {}
    for script in SCRIPTS:
        p = ROOT / "audit" / "scripts" / script
        try:
            recs = render(p)
        except SystemExit:
            print(f"  {script}: skipped (SystemExit)")
            continue
        for fig, name in recs:
            # render() has already filtered to figures written into the package
            fig.canvas.draw()
            r = fig.canvas.get_renderer()
            mm = lambda px: px / fig.dpi * MM
            letts = letters_of(fig)
            for ai, ax in enumerate(fig.axes):
                ab = ax.get_window_extent(renderer=r)
                for axis in ("y", "x"):
                    lab = ax.yaxis.label if axis == "y" else ax.xaxis.label
                    txt = (lab.get_text() or "").strip()
                    if not txt:
                        continue
                    bb = lab.get_window_extent(renderer=r)
                    size = bb.height if axis == "y" else bb.width
                    span = ab.height if axis == "y" else ab.width
                    over1 = (bb.y1 - ab.y1) if axis == "y" else (bb.x1 - ab.x1)
                    over2 = (ab.y0 - bb.y0) if axis == "y" else (ab.x0 - bb.x0)
                    spill = mm(max(over1, over2))
                    verdict = "OK" if spill <= 0 else ("CUT" if spill > PAD_MM else "TIGHT")
                    # clearance to a panel letter above this axes
                    clear = None
                    for lt, lax in letts:
                        if lax is not ax:
                            continue
                        lb = lt.get_window_extent(renderer=r)
                        if lb.y0 < ab.y1 - 1:      # letter not above the axes
                            continue
                        if axis == "y" and not (lb.x0 < bb.x1 and lb.x1 > bb.x0):
                            continue
                        clear = mm(lb.y0 - bb.y1)
                    rows.append((name, ai, axis, txt.replace("\n", " ")[:34],
                                 mm(size), mm(span), spill, verdict, clear))
                    checked[name] = checked.get(name, 0) + 1

    print(f"  {'figure':40s} {'ax':>3s} {'axis':4s} {'label':36s} "
          f"{'label':>7s} {'axis':>7s} {'spill':>7s}  verdict  letter")
    bad = 0
    for name, ai, axis, txt, size, span, spill, verdict, clear in rows:
        flag = verdict != "OK" or (clear is not None and clear < 3.0)
        if flag:
            bad += 1
        if verdict == "OK" and not (clear is not None and clear < 3.0):
            continue
        cs = "—" if clear is None else f"{clear:+.1f} mm"
        print(f"  {name:40s} {ai:>3d} {axis:4s} {txt:36s} {size:6.1f} {span:6.1f} "
              f"{spill:+7.1f}  {verdict:7s} {cs}")

    print("\n  coverage (how many axis labels were actually examined per figure):")
    for nm in sorted(checked):
        print(f"    {nm:52s} {checked[nm]:2d}")

    tight = sum(1 for r in rows if r[7] == "TIGHT")
    cut = sum(1 for r in rows if r[7] == "CUT")
    print(f"\n  labels longer than their axis: {tight + cut} "
          f"(of which cropped: {cut})")
    print(f"  rows needing attention (spill or letter clearance < 3 mm): {bad}")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
