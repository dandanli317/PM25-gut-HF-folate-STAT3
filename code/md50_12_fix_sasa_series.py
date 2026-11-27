#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_12_fix_sasa_series.py -- put every stored SASA array into nm^2.

md50_02_metrics.py multiplied the Shrake-Rupley result (already nm^2) by 100 and
labelled it nm^2, so every `sasa` array and `sasa_nm2` block it wrote is 100x
too large.  md50_06_native_contacts.py recomputes SASA independently and in the
right units, and the figures and tables read that one; this script repairs the
remaining copies so nothing downstream can pick up the wrong scale.

The source of the bug is fixed in md50_02 as well, so a future run is correct.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

for name in ("md50_series.npz", "md50_series_w10.npz", "md50_series_w20.npz"):
    p = RES / name
    if not p.exists():
        continue
    X = dict(np.load(p))
    if "sasa" not in X:
        print(f"  {name}: no sasa array")
        continue
    before = float(np.median(X["sasa"]))
    X["sasa"] = X["sasa"] / 100.0
    np.savez_compressed(p, **X)
    print(f"  {name}: median SASA {before:.1f} -> "
          f"{float(np.median(X['sasa'])):.2f} nm^2")

for name in ("md50_metrics.json", "md50_metrics_w10.json",
             "md50_metrics_w20.json"):
    p = RES / name
    if not p.exists():
        continue
    M = json.loads(p.read_text(encoding="utf-8"))
    changed = False
    for where in ("sasa_nm2",):
        if where in M:
            for k in ("mean", "sd", "min", "max"):
                if k in M[where]:
                    M[where][k] /= 100.0
            M[where]["units_note"] = ("nm^2; corrected from an erroneous "
                                      "x100 in md50_02")
            changed = True
        if where in M.get("window", {}):
            for k in ("mean", "sd", "min", "max"):
                if k in M["window"][where]:
                    M["window"][where][k] /= 100.0
            M["window"][where]["units_note"] = ("nm^2; corrected from an "
                                                "erroneous x100")
            changed = True
    if changed:
        p.write_text(json.dumps(M, ensure_ascii=False, indent=1),
                     encoding="utf-8")
        print(f"  {name}: sasa_nm2 divided by 100")
    else:
        print(f"  {name}: nothing to fix")

print("\ndone")
