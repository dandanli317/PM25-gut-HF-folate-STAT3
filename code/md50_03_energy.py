#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_03_energy.py -- parse the thermodynamic series pulled out of md.edr.

md.log was not kept, so md.edr is the only record of the run's thermodynamics.
`gmx energy` was used to write audit/results/md50_energy.xvg with
Potential, Kinetic-En., Total-Energy, Temperature, Pressure, Constr.-rmsd,
Volume, Density, T-Protein and T-non-Protein; this script turns that into
JSON so the figures and the report can use it.

Also fits a linear drift to the potential energy and reports the block-averaged
standard error, because "the energy is stable" is a claim that needs a number.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
XVG = ROOT / "audit" / "results" / "md50_energy.xvg"
OUT = ROOT / "audit" / "results"
for i, a in enumerate(sys.argv):
    if a == "--xvg" and i + 1 < len(sys.argv):
        XVG = Path(sys.argv[i + 1])
    if a == "--out" and i + 1 < len(sys.argv):
        OUT = Path(sys.argv[i + 1])
ENERGY_WINDOW_NS = 20.0
if "--window-ns" in sys.argv:
    ENERGY_WINDOW_NS = float(sys.argv[sys.argv.index("--window-ns") + 1])


def read_xvg(path: Path):
    names, data = [], []
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.strip()
        if s.startswith("@ s") and "legend" in s:
            names.append(s.split('"')[1])
        elif s and not s.startswith(("#", "@")):
            data.append([float(x) for x in s.split()])
    return names, np.array(data)


def block_sem(x, n_blocks=10):
    n = len(x)
    size = n // n_blocks
    blocks = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


names, data = read_xvg(XVG)
t_ps = data[:, 0]
print(f"  {len(names)} series, {len(t_ps)} frames, "
      f"{t_ps[0]/1000:.2f} - {t_ps[-1]/1000:.2f} ns")
print(f"  columns: {names}")

series = {n: data[:, k + 1] for k, n in enumerate(names)}
win = t_ps >= ENERGY_WINDOW_NS * 1000

units = {"Potential": "kJ/mol", "Kinetic En.": "kJ/mol",
         "Total Energy": "kJ/mol", "Temperature": "K",
         "T-Protein": "K", "T-non-Protein": "K", "Pressure": "bar",
         "Constr. rmsd": "", "Volume": "nm^3", "Density": "kg/m^3"}

out = {"equilibration_discarded_ns": ENERGY_WINDOW_NS,
       "n_frames": int(len(t_ps)),
       "span_ns": [float(t_ps[0] / 1000), float(t_ps[-1] / 1000)]}

print("\n  " + "-" * 74)
print(f"  {'quantity':<16}{'mean':>12}{'sd':>10}{'sem':>10}{'drift/ns':>11}"
      f"  unit")
print("  " + "-" * 74)
for n in names:
    x = series[n]
    xw = x[win]
    tw = t_ps[win] / 1000.0
    slope = float(np.polyfit(tw, xw, 1)[0]) if n != "Constr. rmsd" else 0.0
    rec = {"mean": float(xw.mean()), "sd": float(xw.std(ddof=1)),
           "sem": block_sem(xw), "drift_per_ns": slope,
           "min": float(xw.min()), "max": float(xw.max()),
           "unit": units.get(n, "")}
    out[n] = rec
    print(f"  {n:<16}{rec['mean']:>12.4f}{rec['sd']:>10.4f}"
          f"{rec['sem']:>10.4f}{slope:>11.4g}  {rec['unit']}")

# density in g/cm3 as well, it is what people quote
if "Density" in series:
    d = series["Density"][win] / 1000.0
    out["Density_g_per_cm3"] = {"mean": float(d.mean()),
                                "sd": float(d.std(ddof=1)),
                                "sem": block_sem(d), "unit": "g/cm3"}
    print(f"\n  density  {d.mean():.4f} +/- {d.std(ddof=1):.4f} g/cm3 "
          f"(block SEM {block_sem(d):.4f})")

# how much of the potential energy signal is drift vs fluctuation
if "Potential" in series:
    x = series["Potential"]
    half = len(x) // 2
    out["Potential_half_means"] = [float(x[:half].mean()),
                                   float(x[half:].mean())]
    print(f"  potential first half {x[:half].mean():.0f} vs second half "
          f"{x[half:].mean():.0f} kJ/mol "
          f"(difference {x[half:].mean() - x[:half].mean():+.0f})")
    # equal blocks across the analysis window: "the energy is flat" needs a table
    tw = t_ps[win] / 1000.0
    xw = x[win]
    n_blocks = 5
    edges = np.linspace(ENERGY_WINDOW_NS, tw[-1] + 1e-9, n_blocks + 1)
    blocks = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (tw >= a) & (tw < b)
        blocks.append({"from_ns": float(a), "to_ns": float(b),
                       "mean": float(xw[m].mean())})
    out["Potential_block_means"] = blocks
    print("  potential block means: " + ", ".join(
        f"{b['from_ns']:.0f}-{b['to_ns']:.0f} ns {b['mean']:.0f}" for b in blocks))

if "Pressure" in series:
    p = series["Pressure"][win]
    out["Pressure_abs_mean"] = float(np.abs(p).mean())
    print(f"  mean |P| {np.abs(p).mean():.0f} bar (fluctuations, not the mean, "
          f"are what matter for pressure)")

(OUT / "md50_energy.json").write_text(
    json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
np.savez_compressed(OUT / "md50_energy.npz", time_ns=t_ps / 1000.0, **series)
print(f"\nwrote {OUT / 'md50_energy.json'}")
print(f"wrote {OUT / 'md50_energy.npz'}")
