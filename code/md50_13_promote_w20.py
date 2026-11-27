#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_13_promote_w20.py -- make the 20-50 ns window the reported one.

The first pass used 10-50 ns.  The ten-nanosecond block means show that the
structure was still relaxing during 10-20 ns (C-alpha RMSD 3.14 -> 3.30 A,
interfacial H-bonds 1.89 -> 1.88 -> 1.80), so the reported statistics are moved
to 20-50 ns and the 10-50 ns results are kept as md50_*_w10.* for comparison.

This script
  1. copies the _w20 results over the primary file names, so every figure and
     table script picks them up without further changes;
  2. recomputes the Q / intra-protein H-bond / SASA summary statistics for the
     20-50 ns window from the stored series (no trajectory read needed);
  3. writes a side-by-side comparison of the two windows.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
EQ = 20.0


import sys

# Guard: this script exists only to replace a 10-50 ns primary with a 20-50 ns
# one from the *_w20 files.  Running it after a fresh run has already written a
# 20-50 ns primary would silently overwrite that primary with the OLD run's
# numbers - which is exactly the mistake it was written to avoid.
_cur = RES / "md50_metrics.json"
if _cur.exists():
    try:
        _m = json.loads(_cur.read_text(encoding="utf-8"))
        if abs(_m.get("window", {}).get("from_ns", 0) - EQ) < 1e-9:
            print(f"REFUSING: {_cur.name} already has a {EQ:.0f} ns window "
                  f"({_m.get('provenance', {}).get('n_atoms_total')} atoms).")
            print("Nothing to promote; re-running this would clobber the "
                  "current primary with the *_w20 copy.")
            sys.exit(0)
    except Exception:
        pass
def block_sem(x, n_blocks=10):
    n = len(x)
    size = n // n_blocks
    blocks = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


print("=" * 78)
print("1. promote the 20-50 ns results")
print("=" * 78)
for src, dst in (("md50_metrics_w20.json", "md50_metrics.json"),
                 ("md50_series_w20.npz", "md50_series.npz")):
    s, d = RES / src, RES / dst
    if not s.exists():
        raise SystemExit(f"FATAL: missing {s}")
    shutil.copy2(s, d)
    print(f"  {src} -> {dst}")

print("\n" + "=" * 78)
print("2. Q / intra-protein H-bonds / SASA for the 20-50 ns window")
print("=" * 78)
X = np.load(RES / "md50_extra.npz")
t = X["time_ns"]
win = t >= EQ
sf = X["sasa_frames"]
ok = X["sasa_ok"]
sasa_win = (sf >= np.searchsorted(t, EQ)) & ok
extra = {
    "q": {"mean": float(X["q"][win].mean()),
          "sd": float(X["q"][win].std(ddof=1)),
          "sem": block_sem(X["q"][win]),
          "min": float(X["q"][win].min()), "final": float(X["q"][-1])},
    "hbonds": {"mean": float(X["hbonds_int"][win].mean()),
               "sd": float(X["hbonds_int"][win].std(ddof=1)),
               "sem": block_sem(X["hbonds_int"][win]),
               "min": int(X["hbonds_int"][win].min()),
               "max": int(X["hbonds_int"][win].max())},
    "sasa_nm2": {"mean": float(X["sasa_nm2"][sasa_win].mean()),
                 "sd": float(X["sasa_nm2"][sasa_win].std(ddof=1)),
                 "median": float(np.median(X["sasa_nm2"][sasa_win])),
                 "min": float(X["sasa_nm2"][sasa_win].min()),
                 "max": float(X["sasa_nm2"][sasa_win].max()),
                 "n_frames_total": int(len(X["sasa_nm2"])),
                 "n_rejected": int((~ok).sum())},
    "window_ns": [EQ, float(t[-1])],
    "n_native_pairs": json.loads(
        (RES / "md50_native_contacts.json").read_text(encoding="utf-8")
    ).get("n_native_pairs"),
    "pbc_qc": json.loads(
        (RES / "md50_native_contacts.json").read_text(encoding="utf-8")
    ).get("pbc_qc"),
}
NC = json.loads((RES / "md50_native_contacts.json").read_text(encoding="utf-8"))
NC.update(extra)
NC["sasa_units_note"] = "nm^2, Shrake-Rupley, every 5th frame, protein only"
(RES / "md50_native_contacts.json").write_text(
    json.dumps(NC, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"  Q                 {extra['q']['mean']:.3f} +/- "
      f"{extra['q']['sd']:.3f}")
print(f"  intra-protein H-b {extra['hbonds']['mean']:.1f} +/- "
      f"{extra['hbonds']['sd']:.1f}")
print(f"  SASA              {extra['sasa_nm2']['mean']:.1f} +/- "
      f"{extra['sasa_nm2']['sd']:.1f} nm^2")
print(f"  wrote {RES / 'md50_native_contacts.json'}")

print("\n" + "=" * 78)
print("3. comparison of the two windows")
print("=" * 78)
A = json.loads((RES / "md50_metrics_w10.json").read_text(encoding="utf-8"))
B = json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))
rows = []
keys = [("ca_rmsd_A", "C-alpha RMSD", "A"), ("rg_A", "Rg", "A"),
        ("ligand_rmsd_A", "ligand RMSD", "A"),
        ("ligand_com_drift_A", "ligand COM drift", "A"),
        ("min_distance_A", "min P-L distance", "A"),
        ("contacts_4p5A", "contacts < 4.5 A", "")]
print(f"  {'quantity':<22}{'10-50 ns':>18}{'20-50 ns':>18}{'change':>10}")
for key, label, unit in keys:
    a = A["window"].get(key) or A.get(key) or {}
    b = B["window"].get(key) or B.get(key) or {}
    if not a or not b:
        continue
    am, bm = a.get("mean", float("nan")), b.get("mean", float("nan"))
    print(f"  {label:<22}{am:>11.2f} +/- {a.get('sd', 0):<5.2f}"
          f"{bm:>11.2f} +/- {b.get('sd', 0):<5.2f}{bm-am:>10.2f} {unit}")
    rows.append({"quantity": label, "unit": unit,
                 "mean_10_50": round(am, 3), "sd_10_50": round(a.get("sd", 0), 3),
                 "mean_20_50": round(bm, 3), "sd_20_50": round(b.get("sd", 0), 3),
                 "change": round(bm - am, 3)})
for key, label in (("pl_hbonds", "P-L H-bonds"),
                   ("sasa_nm2", "SASA"), ("ca_rmsf", "C-alpha RMSF")):
    a = A["window"].get(key) or A.get(key) or {}
    b = B["window"].get(key) or B.get(key) or {}
    if not a or not b:
        continue
    am, bm = a.get("mean", float("nan")), b.get("mean", float("nan"))
    print(f"  {label:<22}{am:>11.2f} +/- {a.get('sd', 0):<5.2f}"
          f"{bm:>11.2f} +/- {b.get('sd', 0):<5.2f}{bm-am:>10.2f}")
    rows.append({"quantity": label, "unit": "",
                 "mean_10_50": round(am, 3), "sd_10_50": round(a.get("sd", 0), 3),
                 "mean_20_50": round(bm, 3), "sd_20_50": round(b.get("sd", 0), 3),
                 "change": round(bm - am, 3)})

(RES / "md50_window_comparison.json").write_text(
    json.dumps({"note": "10-50 ns (first pass) vs 20-50 ns (reported)",
                "rows": rows}, ensure_ascii=False, indent=1), encoding="utf-8")

md = ["# Window comparison: 10-50 ns vs 20-50 ns", "",
      "| Quantity | 10-50 ns | 20-50 ns | Change | Unit |",
      "|---|---|---|---|---|"]
for r in rows:
    md.append(f"| {r['quantity']} | {r['mean_10_50']:.2f} +/- "
              f"{r['sd_10_50']:.2f} | {r['mean_20_50']:.2f} +/- "
              f"{r['sd_20_50']:.2f} | {r['change']:+.2f} | {r['unit']} |")
md += ["", "The 20-50 ns window is the one reported, because the 10-ns block "
       "means show the system was still relaxing between 10 and 20 ns.", ""]
(RES / "md50_window_comparison.md").write_text("\n".join(md),
                                               encoding="utf-8")
print(f"\nwrote {RES / 'md50_window_comparison.md'}")
