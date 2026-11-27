#!/usr/bin/env python -X utf8
"""figure_ticks.py -- keep every major tick inside its axis limits.

matplotlib draws the label of a major tick even when the tick value lies outside
the axis limits, and an off-scale value maps to a position beyond the axes frame,
so the label floats outside the plot. In a stacked figure that is how the bottom
label of one panel ended up on top of the top label of the panel below
(Supplementary Figure S5), and an audit of the whole figure set found the same
thing in ten scripts.

`keep_ticks_in_range(fig)` removes only offending ticks: it never moves or adds a
tick that was already inside the limits, so it is purely subtractive.
"""
from __future__ import annotations

TOL = 1e-9


def keep_ticks_in_range(fig) -> None:
    for ax in fig.axes:
        if not getattr(ax, "axison", True):
            continue
        for axis in ("x", "y"):
            a, b = getattr(ax, f"get_{axis}lim")()
            lo, hi = (a, b) if a <= b else (b, a)
            try:
                vals = list(getattr(ax, f"get_{axis}ticks")())
            except Exception:
                continue
            keep = [v for v in vals if lo - TOL <= v <= hi + TOL]
            if len(keep) != len(vals) and keep:
                getattr(ax, f"set_{axis}ticks")(keep)
