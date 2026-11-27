#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
diag_prior.py — diagnose the Smyth (2004) prior fit on the GSE76701 array.

Prints the score function g(d0) across a wide range so we can see whether a
root exists, and compares the method-of-moments d0 against what the CT
manuscript reports (d0 = 3.69).
"""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
from scipy.special import digamma

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
M = WS / "geo_data/GSE76701_matrix.txt.gz"

probes, rows, in_tab = [], [], False
with gzip.open(M, "rt", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith("!series_matrix_table_begin"):
            in_tab = True
            continue
        if line.startswith("!series_matrix_table_end"):
            break
        if in_tab:
            p = line.split("\t")
            if p[0].strip('"') in ("ID_REF", ""):
                continue
            probes.append(p[0].strip('"'))
            rows.append([float(x) if x not in ("", "null", "NA") else np.nan for x in p[1:]])
mat = np.array(rows, float)
print(f"array: {mat.shape[0]:,} probes x {mat.shape[1]} samples")

A, B = mat[:, :4], mat[:, 4:]          # GSE76701: first 4 NF, last 4 HF
n1, n2 = 4, 4
df = n1 + n2 - 2
m1, m2 = np.nanmean(A, 1), np.nanmean(B, 1)
ss1 = np.nansum((A - m1[:, None]) ** 2, 1)
ss2 = np.nansum((B - m2[:, None]) ** 2, 1)
s2 = (ss1 + ss2) / df
v = s2[np.isfinite(s2) & (s2 > 0)]
print(f"usable probes: {v.size:,}   df={df}")
print(f"median s2 = {np.median(v):.6f}   mean log s2 = {np.mean(np.log(v)):.6f}")

s0_sq = float(np.median(v))
mean_log = float(np.mean(np.log(v)))
print(f"s0^2 (median) = {s0_sq:.6f}")


def g(d0, use_s0=None):
    s0 = s0_sq if use_s0 is None else use_s0
    return (digamma((df + d0) / 2) - np.log((df + d0) / 2)
            - (digamma(df / 2) - np.log(df / 2))
            + (mean_log - np.log(s0)))


print("\n g(d0) trace:")
for d0 in (0.001, 0.01, 0.1, 0.5, 1, 2, 3.69, 5, 10, 20, 50, 100, 1000, 1e4):
    print(f"   d0={d0:>9}: g={g(d0):+.6f}")

# Smyth's estimator uses the MEAN of log s2 and a variance-based s0^2, not the median.
# Solve for s0^2 that makes the equation hold at a given d0 is circular; instead
# limma uses: s0^2 from the fitted inverse-chi-square, and d0 from the variance of
# log s2.  Report the alternative estimator used by limma's fitFDist.
print("\n variance-of-log estimator (limma fitFDist):")
e = mean_log - digamma(df / 2) + np.log(df / 2)
var_log = float(np.var(np.log(v), ddof=1))
print(f"   E[log s2] residual e = {e:.6f}")
print(f"   Var(log s2)          = {var_log:.6f}")
print(f"   trigamma(df/2)       = {float(__import__('scipy.special', fromlist=['polygamma']).polygamma(1, df/2)):.6f}")
# limma solves trigamma(d0/2) = var_log - trigamma(df/2) when that is positive
from scipy.special import polygamma
trig_df = float(polygamma(1, df / 2))
target = var_log - trig_df
print(f"   target trigamma(d0/2) = Var - trigamma(df/2) = {target:.6f}")
if target > 0:
    from scipy.optimize import brentq

    f = lambda d0: float(polygamma(1, d0 / 2)) - target
    try:
        d0_var = brentq(f, 1e-6, 1e5)
        print(f"   -> d0 = {d0_var:.4f}")
    except Exception as ex:
        print(f"   -> no root ({ex})")
else:
    print("   -> target <= 0, i.e. the array variances are LESS variable than")
    print("      chi-square theory predicts; limma would set d0 = Inf (no moderation).")
