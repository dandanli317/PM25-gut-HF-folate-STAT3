#!/usr/bin/env python -X utf8
"""review_fix_07_mmgbsa_uncertainty.py -- rebuild the Delta-G_bind uncertainty.

The shipped MM-GBSA output sets the standard error of Delta-G_bind equal to
block_sem(dG_GB) alone (md50_24_mmpbsa_gb.py, lines 420-422), so the reported
"+/- 2.9 / +/- 5.9 kJ/mol" behind the paper's "the enantiomers are
energetically indistinguishable" is the uncertainty of ONE component, not of
the sum, and Delta-G_bind carries no standard deviation at all.

Because the per-frame series exist (e_mm in md50_mm_interaction.npz, dG_GB and
dG_np in md50_mmpbsa_gb_*.csv, both on a 100 ps grid), the uncertainty of the
sum can be computed directly rather than propagated as if the components were
independent.  This captures the frame-to-frame anti-correlation between the
gas-phase interaction and the polar solvation penalty, which is large and
which an independence assumption ignores in the wrong direction.

Outputs audit/results/review_fix_mmgbsa.json and a per-configuration table.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "audit" / "results" / "review_fix_mmgbsa.json"
KCAL = 4.184
WIN = (20.0, 50.0)          # production window used for every statistic
N_BLOCKS = 10               # matches the block scheme stated in Methods 2.6


def block_sem(x: np.ndarray, n_blocks: int = N_BLOCKS) -> float:
    x = np.asarray(x, dtype=float)
    if len(x) < 2 * n_blocks:
        return float(x.std(ddof=1) / np.sqrt(len(x)))
    size = len(x) // n_blocks
    b = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(b.std(ddof=1) / np.sqrt(n_blocks))


def load(tag: str) -> dict:
    if tag == "2S":
        res, res2 = ROOT / "audit" / "results", ROOT / "audit" / "results"
        csv = res / "md50_mmpbsa_gb_2S.csv"
    else:
        res, res2 = ROOT / "audit" / "results_2R", ROOT / "audit" / "results_2R"
        csv = res / "md50_mmpbsa_gb_2R.csv"

    z = np.load(res2 / "md50_mm_interaction.npz", allow_pickle=True)
    t_mm, e_mm = np.asarray(z["time_ns"], float), np.asarray(z["e_mm"], float)

    lines = Path(csv).read_text(encoding="utf-8").strip().splitlines()[1:]
    t_gb, gb, npol = [], [], []
    for ln in lines:
        parts = ln.split(",")
        if len(parts) < 2 or parts[1] == "":
            continue
        t_gb.append(float(parts[0])); gb.append(float(parts[1]))
        npol.append(float(parts[2]) if len(parts) > 2 and parts[2] != "" else np.nan)
    t_gb, gb, npol = map(lambda v: np.asarray(v, float), (t_gb, gb, npol))

    # dG_np is evaluated on every fifth frame (gamma * dSASA); interpolate it onto
    # the full 100 ps grid.  It is smooth and its SD is ~1 kJ/mol, so linear
    # interpolation across 50 ps contributes nothing measurable to the SD of the sum.
    ok = ~np.isnan(npol)
    npol = np.interp(t_gb, t_gb[ok], npol[ok])

    # align on the 100 ps grid inside the production window.
    # time_ns is stored as float32, so nearest-neighbour matching is used rather
    # than searchsorted, which can land one frame late after rounding.
    m = (t_mm >= WIN[0] - 1e-4) & (t_mm <= WIN[1] + 1e-4)
    t_mm, e_mm = t_mm[m], e_mm[m]
    idx = np.abs(t_gb[None, :] - t_mm[:, None].astype(float)).argmin(axis=1)
    keep = np.abs(t_gb[idx] - t_mm.astype(float)) < 0.06
    t = t_mm[keep]
    e_mm, gb_a, np_a = e_mm[keep], gb[idx[keep]], npol[idx[keep]]

    bind = e_mm + gb_a + np_a
    return {"n_frames": int(len(t)),
            "window_ns": list(WIN),
            "dE_MM": {"mean": float(e_mm.mean()), "sd": float(e_mm.std(ddof=1)),
                      "sem_block": block_sem(e_mm)},
            "dG_GB": {"mean": float(gb_a.mean()), "sd": float(gb_a.std(ddof=1)),
                      "sem_block": block_sem(gb_a)},
            "dG_np": {"mean": float(np_a.mean()), "sd": float(np_a.std(ddof=1)),
                      "sem_block": block_sem(np_a)},
            "dG_bind": {"mean": float(bind.mean()), "sd": float(bind.std(ddof=1)),
                        "sem_block": block_sem(bind),
                        "kcal": float(bind.mean() / KCAL)},
            "covariance": {
                "cov_EMM_GB": float(np.cov(e_mm, gb_a, ddof=1)[0, 1]),
                "corr_EMM_GB": float(np.corrcoef(e_mm, gb_a)[0, 1]),
                "independence_sem_would_be": float(np.sqrt(
                    block_sem(e_mm) ** 2 + block_sem(gb_a) ** 2 + block_sem(np_a) ** 2)),
            }}


def main() -> None:
    r = {tag: load(tag) for tag in ("2S", "2R")}
    d = r["2S"]["dG_bind"]["mean"] - r["2R"]["dG_bind"]["mean"]
    # the two runs are independent simulations, so the difference propagates
    sem_dd = float(np.hypot(r["2S"]["dG_bind"]["sem_block"], r["2R"]["dG_bind"]["sem_block"]))
    res = {"per_configuration": r,
           "ddG_bind_kJ": float(d),
           "ddG_bind_kcal": float(d / KCAL),
           "ddG_sem_kJ": sem_dd,
           "ddG_kcal": float(d / KCAL),
           "verdict": ("difference smaller than its own SEM"
                       if abs(d) < sem_dd else "difference larger than its own SEM"),
           "note": ("Delta-G_bind uncertainty computed directly from the per-frame sum "
                    "e_mm + dG_GB + dG_np on the 100 ps grid, so it includes the "
                    "frame-to-frame anti-correlation between the gas-phase term and the "
                    "polar solvation penalty.")}
    OUT.write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")

    for tag in ("2S", "2R"):
        c = r[tag]
        print(f"\n({tag})  {c['n_frames']} frames, 20-50 ns")
        print(f"  {'term':8s} {'mean':>9s} {'SD':>8s} {'blockSEM':>9s}")
        for k in ("dE_MM", "dG_GB", "dG_np", "dG_bind"):
            v = c[k]
            print(f"  {k:8s} {v['mean']:9.1f} {v['sd']:8.1f} {v['sem_block']:9.2f}")
        print(f"  dG_bind = {c['dG_bind']['kcal']:.2f} kcal/mol   "
              f"corr(dE_MM, dG_GB) = {c['covariance']['corr_EMM_GB']:+.3f}   "
              f"independence-SEM would be {c['covariance']['independence_sem_would_be']:.2f}")
    print(f"\nddG_bind = {res['ddG_bind_kcal']:+.2f} kcal/mol "
          f"({res['ddG_bind_kJ']:+.1f} kJ/mol), SEM {res['ddG_sem_kJ']:.2f} kJ/mol")
    print("verdict:", res["verdict"])
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
