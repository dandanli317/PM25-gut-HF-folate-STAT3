#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""patch_fig_labels.py — keep panel letters from colliding with axis labels."""
from pathlib import Path

p = Path("audit/scripts/make_figures.py")
t = p.read_text(encoding="utf-8")

t = t.replace(
'''def panel_label(ax, letter, x=-0.14, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12,
            fontweight="bold", va="top", ha="left")''',
'''def panel_label(ax, letter, x=0.015, y=1.02):
    """Bold panel letter just inside the top-left corner of the axes."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5,
            fontweight="bold", va="bottom", ha="left", zorder=10)''')

# remove the per-call x offsets that pushed letters outside the axes
for old, new in [
    ('panel_label(ax, "A", x=-0.20)', 'panel_label(ax, "A")'),
    ('panel_label(ax, "B", x=-0.20)', 'panel_label(ax, "B")'),
    ('panel_label(ax, "C", x=-0.20)', 'panel_label(ax, "C")'),
    ('panel_label(ax, "A", x=-0.22)', 'panel_label(ax, "A")'),
    ('panel_label(ax, "B", x=-0.22)', 'panel_label(ax, "B")'),
    ('panel_label(ax, "C", x=-0.22)', 'panel_label(ax, "C")'),
    ('panel_label(ax, "C", x=-0.26)', 'panel_label(ax, "C")'),
]:
    t = t.replace(old, new)

# move the H-bond occupancy note clear of the data
t = t.replace(
'''ax.text(0.03, 0.95, f"{occ:.0f}% of frames\\nwith ≥1 H-bond",
        transform=ax.transAxes, va="top", fontsize=7.5)''',
'''ax.text(0.97, 0.05, f"{occ:.0f}% of frames with ≥1 H-bond",
        transform=ax.transAxes, va="bottom", ha="right", fontsize=7)''')

t = t.replace('fig, axs = plt.subplots(1, 3, figsize=(9.0, 3.0))',
              'fig, axs = plt.subplots(1, 3, figsize=(9.4, 3.1))')
t = t.replace('fig, axs = plt.subplots(1, 3, figsize=(9.2, 3.0))',
              'fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.1))')

p.write_text(t, encoding="utf-8")
print("patched: panel letters now sit inside the axes")
