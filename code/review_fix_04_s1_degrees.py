#!/usr/bin/env python -X utf8
"""review_fix_04_s1_degrees.py -- regenerate the STRING degree column of S1.

Supplementary Table S1 reports a "STRING degree" column whose values sum to
1415, an odd number that cannot be the degree sequence of an undirected graph.
The shipped edge list gives 712 edges, so the degrees must sum to 1424.

The manuscript text itself is correct (712 edges, 58 nodes, mean degree 24.6,
median 24.5, 12 hubs at degree >= 37); it is the supplementary column that is
wrong.  This script rebuilds the column from the edge list and re-derives Hub
status, leaving every other column untouched.
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NET = ROOT / "workspace_split" / "network_pharmacology_59gene" / "PPI_network.tsv"
S1 = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S1_59genes.csv"
BAK = S1.with_suffix(".csv.bak_pre_degree_fix")
HUB_MIN = 37


def degrees() -> dict[str, int]:
    deg: dict[str, int] = {}
    with open(NET, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for k in ("preferredName_A", "preferredName_B"):
                g = r[k].strip()
                deg[g] = deg.get(g, 0) + 1
    return deg


def main() -> None:
    deg = degrees()
    edges = sum(deg.values()) // 2
    rows = list(csv.DictReader(open(S1, encoding="utf-8-sig")))
    fields = list(rows[0].keys())
    before = sum(int(r["STRING degree"]) for r in rows)

    changed = []
    for r in rows:
        g = r["Gene"].strip().upper()
        new = deg.get(g, 0)
        if int(r["STRING degree"]) != new:
            changed.append((g, int(r["STRING degree"]), new))
        r["STRING degree"] = str(new)
        r["Hub"] = "yes" if new >= HUB_MIN else ""

    after = sum(int(r["STRING degree"]) for r in rows)
    if not BAK.exists():
        shutil.copy2(S1, BAK)
    with open(S1, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f"edge list: {edges} edges, {len(deg)} nodes, "
          f"sum(degree) = {sum(deg.values())}")
    print(f"S1 degree sum before / after: {before} / {after}")
    print(f"rows corrected: {len(changed)}")
    for g, a, b in changed:
        print(f"   {g:8s} {a:3d} -> {b:3d}")
    hubs = sorted(g for g, d in deg.items() if d >= HUB_MIN)
    print(f"hubs at degree >= {HUB_MIN} ({len(hubs)}): {', '.join(hubs)}")
    print(f"backup: {BAK.name}")


if __name__ == "__main__":
    main()
