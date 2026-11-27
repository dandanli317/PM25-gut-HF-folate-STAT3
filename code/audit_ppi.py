#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
audit_ppi.py — network-pharmacology checks.

Two issues
----------
1. Roster: `PPI_nodes.tsv` contains COL18A1, which is not in the 59-gene panel,
   while MGAT3 and VEGFA (which are in the panel) are absent.
2. Hub threshold: "12 hub genes" is asserted from a cut at 36.8 (= 1.5 x mean
   degree).  That cut is arbitrary, so the hub list needs a sensitivity check.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
P = WS / "network_pharmacology_59gene"
OUT = ROOT / "audit" / "results"

PANEL = set("""ACTC1 BAX BLVRB CASP3 CAT CCL2 CCND1 CDK4 CDK6 CDKN1A CXCL1 CXCL10 CXCL8
CYP1A1 DEFB1 DEFB4A EGFR ENO1 FOS FOXP3 G6PD GPX3 HDAC1 HDAC11 HDAC2 HDAC3 HDAC4
HDAC5 HDAC7 HDAC8 HDAC9 HMOX1 ICAM1 IL10 IL18 IL1B IL6 JUN LCN2 LDHA MGAT3 MYC
NFKB1 NLRP3 NOS3 NOX1 NQO1 PLIN2 PPARG PTGS2 RELA SLC40A1 SOD1 TGFB1 TLR2 TLR4
TNF TP53 VEGFA""".split())

with (P / "PPI_nodes.tsv").open(encoding="utf-8") as fh:
    nodes = [(r["Gene"], int(r["Degree"]), r["Hub_Status"])
             for r in csv.DictReader(fh, delimiter="\t")]
deg = {g: d for g, d, _ in nodes}
summary = json.loads((P / "analysis_summary.json").read_text(encoding="utf-8"))

print("=" * 92)
print("1. node roster")
print("=" * 92)
print(f"  nodes in file : {len(nodes)}")
print(f"  panel genes   : {len(PANEL)}")
extra = sorted(set(deg) - PANEL)
missing = sorted(PANEL - set(deg))
print(f"  not in panel  : {extra}")
print(f"  panel missing : {missing}")
print(f"  summary claims: nodes_detected={summary['ppi']['nodes_detected']}, "
      f"nodes_missing={summary['ppi']['nodes_missing']} "
      f"{summary['ppi']['missing_genes']}")
if extra:
    print(f"\n  COL18A1 is a STRING interaction partner of the panel, not a panel")
    print(f"  member.  Its degree ({deg.get('COL18A1')}) therefore comes from a")
    print(f"  different universe and it should either be excluded from the '59-gene")
    print(f"  network' or documented as an imported neighbour.")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("2. hub threshold sensitivity")
print("=" * 92)
d = np.array([x[1] for x in nodes])
print(f"  degree distribution: min {d.min()}, median {np.median(d):.0f}, "
      f"mean {d.mean():.1f}, max {d.max()}")
thr = summary["ppi"]["hub_threshold"]
print(f"  project threshold: {thr} (= {thr/d.mean():.2f} x mean degree)")
print(f"  declared hubs    : {summary['ppi']['hub_genes']}")

print(f"\n  {'threshold':>10}{'n hubs':>8}   hub set")
for t in (30, 35, 36.8, 37, 40, 45, 50):
    hs = sorted([g for g, dd, _ in nodes if dd >= t])
    print(f"  {t:10.1f}{len(hs):8d}   {', '.join(hs[:14])}"
          + (" ..." if len(hs) > 14 else ""))

# how stable is membership?
base = {g for g, dd, _ in nodes if dd >= thr}
print("\n  membership stability (project cut = 36.8):")
for t in (32, 34, 36, 38, 40):
    hs = {g for g, dd, _ in nodes if dd >= t}
    print(f"    cut {t:>4}: {len(hs):2d} hubs, "
          f"entering {sorted(hs - base) or '-'}, leaving {sorted(base - hs) or '-'}")

# rank-based alternative
print("\n  rank-based alternative (top-N by degree):")
order = sorted(nodes, key=lambda x: -x[1])
for N in (10, 12, 15, 20):
    print(f"    top {N:2d}: {', '.join(g for g, _, _ in order[:N])}")

# centrality-style: is the degree gap meaningful?
srt = np.sort(d)[::-1]
gaps = srt[:-1] - srt[1:]
big = np.argsort(-gaps)[:5]
print(f"\n  largest gaps in the sorted degree list: "
      f"{[(int(srt[i]), int(srt[i+1]), int(gaps[i])) for i in big]}")
print("  a natural cut would sit at a large gap; none of these is near 36.8.")

res = {
    "n_nodes": len(nodes),
    "not_in_panel": extra,
    "panel_missing": missing,
    "hub_threshold": thr,
    "declared_hubs": summary["ppi"]["hub_genes"],
    "hubs_at_project_cut": sorted(base),
    "hubs_by_cut": {str(t): sorted(g for g, dd, _ in nodes if dd >= t)
                    for t in (30, 35, 36.8, 37, 40, 45, 50)},
    "degree_stats": {"min": int(d.min()), "median": float(np.median(d)),
                     "mean": float(d.mean()), "max": int(d.max())},
    "top_gaps": [{"deg_hi": int(srt[i]), "deg_lo": int(srt[i + 1]),
                  "gap": int(gaps[i])} for i in big],
}
(OUT / "ppi_audit.json").write_text(json.dumps(res, ensure_ascii=False, indent=1),
                                    encoding="utf-8")
print(f"\nwrote {OUT / 'ppi_audit.json'}")
