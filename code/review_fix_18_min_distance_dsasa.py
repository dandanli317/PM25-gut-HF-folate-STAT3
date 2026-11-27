#!/usr/bin/env python -X utf8
"""review_fix_18_min_distance_dsasa.py -- two gaps that needed the trajectories.

C8: Table 3 reports the all-atom minimum protein-ligand distance for (2S) as a
    bare number with no SD (the (2R) entry has one). Recompute both the heavy-atom
    and the all-atom minimum distance per frame over the 20-50 ns window for both
    runs and report mean +/- SD, which also checks the heavy-atom values already
    in the table.

C9: The MM-GBSA nonpolar term is reported (-28.1 / -26.3 kJ mol-1) but the
    buried-area change that produces it is never given, so a reader cannot check
    it. Compute dSASA = SASA(complex) - SASA(receptor) - SASA(ligand) directly
    with the same Shrake-Rupley settings the methods section declares
    (probe 0.14 nm), and compare with the value implied by the documented
    gmx_MMPBSA surface term.

Frames are subsampled (every 50th frame of the 20-50 ns window) because the
quantities are averaged per frame and the sampling error of the mean is already
small at n = 60.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TEMP = Path(os.environ.get("TEMP", "/tmp"))
OUT = ROOT / "audit" / "results" / "review_fix_c8_c9.json"

RUNS = {
    "2S": TEMP / "md50stage2S",
    "2R": TEMP / "md50stage2Rfix",
}
STRIDE = 50          # every 50th frame = 0.5 ns
WINDOW_START_NS = 20.0
PROBE_NM = 0.14
SURFTEN_KCAL_PER_A2 = 0.0072   # gmx_MMPBSA default when surften is not set
KJ_PER_KCAL = 4.184


def analyse(run_dir: Path) -> dict:
    import mdtraj as md

    gro, xtc = run_dir / "md.gro", run_dir / "md.xtc"
    if not gro.exists() or not xtc.exists():
        raise SystemExit(f"missing staged files in {run_dir}")

    top = md.load(str(gro)).topology
    lig_atoms = [a.index for a in top.atoms if a.residue.name == "FOL"]
    prot_atoms = [a.index for a in top.atoms if a.residue.name != "FOL" and a.residue.is_protein]
    keep = prot_atoms + lig_atoms

    traj = md.load(str(xtc), top=str(gro), atom_indices=keep)
    times_ns = traj.time / 1000.0
    sel = times_ns >= WINDOW_START_NS
    traj = traj[sel]
    times_ns = times_ns[sel]
    # distances are cheap per frame, so use every frame; SASA is much dearer
    # and is evaluated on a subsample.
    sasa_idx = np.arange(0, traj.n_frames, STRIDE)

    top = traj.topology
    lig_i = [a.index for a in top.atoms if a.residue.name == "FOL"]
    prot_i = [a.index for a in top.atoms if a.residue.name != "FOL"]
    lig_heavy = [a.index for a in top.atoms if a.residue.name == "FOL"
                 and a.element.symbol != "H"]
    prot_heavy = [a.index for a in top.atoms if a.residue.name != "FOL"
                  and a.element.symbol != "H"]

    dmin_heavy, dmin_all = [], []
    for f in range(traj.n_frames):
        xyz = traj.xyz[f]
        # mdtraj stores coordinates in nanometres; report angstroms
        d = np.linalg.norm(xyz[prot_heavy][:, None, :] - xyz[lig_heavy][None, :, :], axis=-1)
        dmin_heavy.append(float(d.min()) * 10.0)
        d2 = np.linalg.norm(xyz[prot_i][:, None, :] - xyz[lig_i][None, :, :], axis=-1)
        dmin_all.append(float(d2.min()) * 10.0)

    # SASA in nm^2, summed over atoms
    sub = traj[sasa_idx]
    sasa_complex = md.shrake_rupley(sub, probe_radius=PROBE_NM, mode="atom").sum(axis=1)
    prot_only = sub.atom_slice(prot_i)
    lig_only = sub.atom_slice(lig_i)
    sasa_prot = md.shrake_rupley(prot_only, probe_radius=PROBE_NM, mode="atom").sum(axis=1)
    sasa_lig = md.shrake_rupley(lig_only, probe_radius=PROBE_NM, mode="atom").sum(axis=1)
    dsasa_nm2 = sasa_complex - sasa_prot - sasa_lig

    return {
        "n_frames_distance": int(traj.n_frames),
        "n_frames_sasa": int(len(sasa_idx)),
        "window_ns": [float(times_ns.min()), float(times_ns.max())],
        "min_distance_heavy_A": {"mean": round(float(np.mean(dmin_heavy)), 3),
                                 "sd": round(float(np.std(dmin_heavy, ddof=1)), 3),
                                 "min": round(float(np.min(dmin_heavy)), 3)},
        "min_distance_allatom_A": {"mean": round(float(np.mean(dmin_all)), 3),
                                   "sd": round(float(np.std(dmin_all, ddof=1)), 3),
                                   "min": round(float(np.min(dmin_all)), 3)},
        "sasa_complex_nm2": round(float(np.mean(sasa_complex)), 3),
        "sasa_receptor_nm2": round(float(np.mean(sasa_prot)), 3),
        "sasa_ligand_nm2": round(float(np.mean(sasa_lig)), 3),
        "dSASA_A2": {"mean": round(float(np.mean(dsasa_nm2)) * 100, 1),
                     "sd": round(float(np.std(dsasa_nm2, ddof=1)) * 100, 1)},
    }


def main() -> None:
    res = {}
    for name, d in RUNS.items():
        print(f"--- {name} ({d}) ---")
        r = analyse(d)
        implied = {
            "2S": -28.06,
            "2R": -26.33,
        }[name]
        implied_dsasa = implied / KJ_PER_KCAL / SURFTEN_KCAL_PER_A2
        r["dG_np_kJ_from_table"] = implied
        r["dSASA_implied_by_surften_A2"] = round(implied_dsasa, 1)
        res[name] = r
        print(json.dumps(r, indent=1, ensure_ascii=False))

    OUT.write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print("\nwrote", OUT)


if __name__ == "__main__":
    main()
