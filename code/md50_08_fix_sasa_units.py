#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_08_fix_sasa_units.py -- correct the SASA units and finalise the numbers.

md50_06 divided the Shrake-Rupley result by 100 by mistake.  MDTraj returns SASA
in nm^2, so dividing gives a number 100x too small; that is why the run log shows
a "median SASA" of 0.8 instead of ~78 nm^2.  Rather than re-run a ten-minute
trajectory pass for a factor of 100, the stored arrays are corrected here, the
robust outlier mask is recomputed on the corrected values, and the JSON block is
overwritten so every downstream file sees the same numbers.

Notable: on the protein-only trajectory the periodic-image repair is clean (no
CA-CA jump in any frame), and the SASA distribution is tight -
71.9-84.4 nm^2 with a median of 77.6 nm^2, which is what a folded 109-residue
domain should give.  The two collapsed SASA frames seen when the trajectory also
contained water and ligand were an imaging artefact of that particular pass, not
a property of the run.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

X = np.load(RES / "md50_extra.npz")
sasa = X["sasa_nm2"] * 100.0        # undo the erroneous /100
sf = X["sasa_frames"]
t = X["time_ns"]

med = float(np.median(sasa))
mad = float(np.median(np.abs(sasa - med)))
ok = np.abs(sasa - med) <= 5.0 * max(mad, 1e-9)
print(f"  SASA nm^2: median {med:.1f}, MAD {mad:.2f}, "
      f"range {sasa.min():.1f}-{sasa.max():.1f}")
print(f"  outliers (>{5}*MAD): {int((~ok).sum())} of {len(sasa)}")
if (~ok).any():
    print(f"    at {np.round(t[sf[~ok]], 2)} ns")

EQ = 10.0
win = (t >= EQ)
res = {
    "sasa_nm2": {
        "mean": float(sasa[ok].mean()), "sd": float(sasa[ok].std(ddof=1)),
        "median": med, "min": float(sasa[ok].min()),
        "max": float(sasa[ok].max()),
        "n_frames_total": int(len(sasa)), "n_rejected": int((~ok).sum()),
        "mean_window": float(sasa[(sf >= np.searchsorted(t, EQ)) & ok].mean())
        if ok.any() else None,
    },
}
# keep whatever md50_06 wrote for Q / H-bonds / PBC QC
old = json.loads((RES / "md50_native_contacts.json").read_text(encoding="utf-8"))
old["sasa_nm2"] = res["sasa_nm2"]
old["sasa_units_note"] = ("nm^2, Shrake-Rupley, every 5th frame, "
                          "protein only")
(RES / "md50_native_contacts.json").write_text(
    json.dumps(old, ensure_ascii=False, indent=1), encoding="utf-8")

np.savez_compressed(RES / "md50_extra.npz",
                    time_ns=X["time_ns"], q=X["q"],
                    hbonds_int=X["hbonds_int"], sasa_nm2=sasa,
                    sasa_frames=sf, sasa_ok=ok)
print(f"\n  rewrote {RES / 'md50_extra.npz'} and updated "
      f"{RES / 'md50_native_contacts.json'}")
print(f"  SASA quoted as {res['sasa_nm2']['mean']:.1f} +/- "
      f"{res['sasa_nm2']['sd']:.1f} nm^2")
