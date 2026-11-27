#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
analyze_trajectory.py  (PLAN A)
===============================
Recompute every MD quantity the manuscript reports, correctly, from the original
trajectory -- with periodic images unwrapped.

This is the plan-A analysis.  Drop the trajectory into audit/md_run/ (any of
.dcd / .xtc / .trr / .nc / .pdb) and run:

    python audit/scripts/analyze_trajectory.py
    python audit/scripts/analyze_trajectory.py --traj path\\to\\traj.dcd --top path\\to\\top.pdb

What it produces
----------------
  1. ligand centroid displacement vs time          (published: 144.86 nm)
  2. ligand RMSD after Kabsch alignment            (published: 487.48 nm)
  3. max per-atom displacement                     (published: 2636.53 nm)
  4. protein-ligand hydrogen bonds per frame       (published: 0/50 frames)
  5. ligand-protein minimum distance vs time
  6. protein CA-RMSD, per-residue RMSF
  7. a plot per metric

Why the published numbers are wrong (established earlier)
---------------------------------------------------------
  * `ligand_displacement.csv` headers say nm but the values are Angstrom, so the
    reported metrics are exactly 10x too large;
  * the deposited final frame contains folate covalent bonds of 2730 A and
    2237 A -- 4 ligand atoms were written in distant periodic images;
  * the analysis therefore computed distances on wrapped coordinates.

This script fixes that with MDTraj's image_molecules(), which rebuilds whole
molecules by undoing periodic wrapping.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "audit" / "md_run"
OUT = ROOT / "audit" / "results"
REPORTS = ROOT / "audit" / "reports"
RUN.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

LIG_RESNAMES = {"FOL", "FOLATE", "FOLIC", "LIG"}
PUBLISHED = {"centroid_nm": 144.8625, "rmsd_nm": 487.4789,
             "maxdisp_nm": 2636.5341, "pl_hbonds_per_frame": 0.0}

TRAJ_EXTS = (".dcd", ".xtc", ".trr", ".nc", ".ncdf", ".pdb", ".gro", ".h5")
TOP_EXTS = (".pdb", ".gro", ".prmtop", ".parm7", ".psf", ".mol2", ".h5")


def locate() -> tuple[Path | None, Path | None]:
    trajs = sorted(p for p in RUN.iterdir()
                   if p.suffix.lower() in TRAJ_EXTS and p.name not in
                   ("protein.pdb", "ligand.pdb", "folate_placed.pdb", "final.pdb"))
    tops = [p for p in RUN.iterdir()
            if p.suffix.lower() in TOP_EXTS and p.name in
            ("protein.pdb", "topology.pdb", "system.pdb", "final.pdb")]
    return (trajs[0] if trajs else None), (tops[0] if tops else None)


def kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--traj", type=str, default=None)
    ap.add_argument("--top", type=str, default=None)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()

    try:
        import mdtraj as md
    except ImportError:
        print("MDTraj is required: pip install mdtraj")
        return 1

    if args.traj:
        traj_path = Path(args.traj)
    else:
        traj_path, _ = locate()
    if traj_path is None or not traj_path.exists():
        print("=" * 84)
        print("NO TRAJECTORY FOUND")
        print("=" * 84)
        print(f"""
  Plan A needs the original trajectory.  Place it in:
      {RUN}

  Accepted extensions: {', '.join(TRAJ_EXTS)}
  Then run:  python audit/scripts/analyze_trajectory.py

  Or point directly at a file outside the workspace:
      python audit/scripts/analyze_trajectory.py --traj "D:\\path\\to\\traj.dcd"

  A topology is also useful if the trajectory is .dcd/.xtc/.trr:
      --top "D:\\path\\to\\topology.pdb"
""")
        return 2

    top_path = Path(args.top) if args.top else None
    print("=" * 84)
    print(f"loading trajectory: {traj_path}")
    print("=" * 84)
    if top_path:
        print(f"  topology: {top_path}")
        traj = md.load(str(traj_path), top=str(top_path), stride=args.stride)
    else:
        traj = md.load(str(traj_path), stride=args.stride)
    print(f"  {traj.n_frames} frames, {traj.n_atoms} atoms, "
          f"time span {traj.time[0]:.1f}-{traj.time[-1]:.1f} ps")
    print(f"  unitcell volumes present: {bool(traj.unitcell_volumes is not None)}")

    # ---- identify ligand and protein ------------------------------------
    top = traj.topology
    lig_atoms = [a.index for a in top.atoms
                 if (a.residue.name or "").upper() in LIG_RESNAMES]
    if not lig_atoms:
        names = sorted({(a.residue.name or "?") for a in top.atoms})
        print(f"  !! no ligand residue recognised. residues present: {names[:30]}")
        print("     set LIG_RESNAMES at the top of this script accordingly.")
        return 3
    prot_atoms = [a.index for a in top.atoms if a.index not in set(lig_atoms)]
    ca_atoms = [a.index for a in top.atoms if a.name == "CA" and a.index in set(prot_atoms)]
    lig_res = top.atom(lig_atoms[0]).residue
    print(f"  ligand: {lig_res.name} {lig_res.resSeq}, {len(lig_atoms)} atoms")
    print(f"  protein: {len(prot_atoms)} atoms, {len(ca_atoms)} CA")

    # ---- unwrap periodic images ----------------------------------------
    print("\n" + "=" * 84)
    print("unwrapping periodic images (the defect that broke the original)")
    print("=" * 84)
    raw_extent = float(np.linalg.norm(
        (traj.xyz[:, lig_atoms].max(1) - traj.xyz[:, lig_atoms].min(1)).max(0)))

    has_cell = (traj.unitcell_volumes is not None
                and np.all(np.isfinite(traj.unitcell_volumes))
                and float(np.nanmax(traj.unitcell_volumes)) > 0)
    if has_cell:
        try:
            anchor = [[a.index for a in top.atoms if a.residue == lig_res]]
            traj.image_molecules(inplace=True, anchor_molecules=anchor)
            print("  applied MDTraj image_molecules(anchor = ligand residue)")
        except Exception as e:
            print(f"  anchored unwrap failed ({type(e).__name__}); "
                  f"trying whole-molecule mode")
            traj.image_molecules(inplace=True)
            print("  applied MDTraj image_molecules()")
    else:
        print("  no periodic unit cell in this file -> cannot unwrap by imaging.")
        print("  If the ligand still looks spread out below, the file is either a")
        print("  single frame (fine) or was written pre-wrapped without a box.")

    fixed_extent = float(np.linalg.norm(
        (traj.xyz[:, lig_atoms].max(1) - traj.xyz[:, lig_atoms].min(1)).max(0)))
    print(f"  ligand extent before: {raw_extent*10:12.2f} A")
    print(f"  ligand extent after : {fixed_extent*10:12.2f} A")
    if fixed_extent * 10 > 30:
        print("  !! ligand still spread out: the coordinates are wrapped and the")
        print("     box is unavailable, so geometric metrics below are unreliable")

    L = traj.xyz[:, lig_atoms]                     # nm
    P = traj.xyz[:, prot_atoms]
    L0 = L[0]

    # ---- metrics --------------------------------------------------------
    print("\n" + "=" * 84)
    print("metrics (all values reported in nm, as the manuscript does)")
    print("=" * 84)
    centroid = np.linalg.norm(L.mean(1) - L0.mean(0), axis=1)
    per_atom = np.linalg.norm(L - L0[None, :, :], axis=2)
    maxdisp = per_atom.max(1)
    rmsd = np.array([kabsch_rmsd(L0, L[i]) for i in range(traj.n_frames)])
    dmat = np.linalg.norm(L[:, :, None, :] - P[:, None, :, :], axis=3)
    mindist = dmat.min(axis=(1, 2))

    rows = [
        ("ligand centroid displacement", centroid, PUBLISHED["centroid_nm"]),
        ("ligand RMSD (Kabsch)", rmsd, PUBLISHED["rmsd_nm"]),
        ("max per-atom displacement", maxdisp, PUBLISHED["maxdisp_nm"]),
    ]
    print(f"  {'metric':32}{'final':>12}{'max':>12}{'published':>12}{'ratio':>9}")
    for name, series, pub in rows:
        print(f"  {name:32}{series[-1]:12.3f}{series.max():12.3f}{pub:12.3f}"
              f"{pub/max(series.max(), 1e-9):9.1f}x")
    print(f"  {'ligand-protein min distance':32}{mindist[-1]:12.3f}{mindist.max():12.3f}"
          f"{'--':>12}")

    # ---- hydrogen bonds -------------------------------------------------
    print("\n" + "=" * 84)
    print("protein-ligand hydrogen bonds per frame")
    print("=" * 84)
    try:
        # wernet_nilsson returns, per frame, an (n, 3) array of
        # [donor_index, hydrogen_index, acceptor_index]
        hbonds = md.wernet_nilsson(traj, exclude_water=True)
        counts = []
        for frame_hb in hbonds:
            arr = np.asarray(frame_hb)
            if arr.size == 0:
                counts.append(0)
                continue
            arr = arr.reshape(-1, 3)
            n = 0
            for donor, _h, acceptor in arr:
                rd = top.atom(int(donor)).residue.name.upper()
                ra = top.atom(int(acceptor)).residue.name.upper()
                if (rd in LIG_RESNAMES) != (ra in LIG_RESNAMES):
                    n += 1
            counts.append(n)
        counts = np.array(counts)
        print(f"  frames with >=1 protein-ligand H-bond: "
              f"{int((counts > 0).sum())}/{len(counts)}")
        print(f"  mean per frame: {counts.mean():.2f}   max: {counts.max()}")
        print(f"  published: {PUBLISHED['pl_hbonds_per_frame']:.0f}/frame "
              f"({PUBLISHED['pl_hbonds_per_frame']:.0f} of 50 frames)")
    except Exception as e:
        counts = np.zeros(traj.n_frames)
        print(f"  H-bond analysis failed: {type(e).__name__}: {e}")

    # ---- protein stability ---------------------------------------------
    print("\n" + "=" * 84)
    print("protein stability")
    print("=" * 84)
    ca = traj.xyz[:, ca_atoms]
    ca_rmsd = np.array([kabsch_rmsd(ca[0], ca[i]) for i in range(traj.n_frames)])
    rmsf = np.sqrt(((ca - ca.mean(1)[:, None, :]) ** 2).sum(2).mean(0))
    print(f"  CA-RMSD: mean {ca_rmsd.mean():.3f} nm, final {ca_rmsd[-1]:.3f} nm "
          f"(published 1.4217 / 1.4028 nm)")
    print(f"  CA-RMSF: mean {rmsf.mean():.3f} nm, max {rmsf.max():.3f} nm "
          f"(published 0.2279 / 0.9847 nm)")

    # ---- verdict --------------------------------------------------------
    print("\n" + "=" * 84)
    print("verdict")
    print("=" * 84)
    stayed = mindist.min() < 0.45
    hb_any = bool((counts > 0).any())
    print(f"  ligand approached the protein to {mindist.min()*10:.1f} A at closest")
    print(f"  protein-ligand H-bonds present in any frame: {hb_any}")
    if hb_any:
        print("  -> The published '0/50 frames with protein-ligand H-bonds' is "
              "contradicted by the trajectory.")
    else:
        print("  -> No protein-ligand H-bonds throughout, consistent with the "
              "published count (but now computed on unwrapped coordinates).")
    if not stayed:
        print("  -> The ligand never came within 4.5 A of the protein: the complex "
              "was never formed, so 'dissociation' is not the right description.")

    payload = {
        "trajectory": str(traj_path),
        "n_frames": int(traj.n_frames),
        "ligand_residue": lig_res.name,
        "ligand_extent_A_before_unwrap": raw_extent * 10,
        "ligand_extent_A_after_unwrap": fixed_extent * 10,
        "metrics_nm": {
            "centroid_displacement": {"final": float(centroid[-1]),
                                      "max": float(centroid.max()),
                                      "published": PUBLISHED["centroid_nm"]},
            "ligand_rmsd_kabsch": {"final": float(rmsd[-1]), "max": float(rmsd.max()),
                                   "published": PUBLISHED["rmsd_nm"]},
            "max_atom_displacement": {"final": float(maxdisp[-1]),
                                      "max": float(maxdisp.max()),
                                      "published": PUBLISHED["maxdisp_nm"]},
            "ligand_protein_min_distance": {"final": float(mindist[-1]),
                                            "min": float(mindist.min()),
                                            "max": float(mindist.max())},
        },
        "pl_hbonds": {"mean": float(counts.mean()), "max": int(counts.max()),
                      "frames_with_any": int((counts > 0).sum()),
                      "published_per_frame": PUBLISHED["pl_hbonds_per_frame"]},
        "protein": {"ca_rmsd_mean": float(ca_rmsd.mean()),
                    "ca_rmsd_final": float(ca_rmsd[-1]),
                    "rmsf_mean": float(rmsf.mean()), "rmsf_max": float(rmsf.max())},
    }
    out_path = Path(args.out) if args.out else (OUT / "md_trajectory_analysis.json")
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nwrote {out_path.relative_to(ROOT)}")

    # ---- plots ----------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        t = traj.time / 1000.0
        fig, ax = plt.subplots(4, 1, figsize=(9, 11), sharex=True)
        ax[0].plot(t, centroid); ax[0].axhline(PUBLISHED["centroid_nm"], color="r",
                                               ls="--", label="published")
        ax[0].set_ylabel("centroid disp (nm)"); ax[0].legend()
        ax[1].plot(t, rmsd); ax[1].axhline(PUBLISHED["rmsd_nm"], color="r", ls="--")
        ax[1].set_ylabel("ligand RMSD (nm)")
        ax[2].plot(t, counts); ax[2].set_ylabel("P-L H-bonds/frame")
        ax[3].plot(t, mindist); ax[3].set_ylabel("min L-P dist (nm)")
        ax[3].set_xlabel("time (ns)")
        for a in ax:
            a.grid(alpha=0.3)
        fig.suptitle("STAT3 SH2 + folate — recomputed on unwrapped coordinates")
        fig.tight_layout()
        png = REPORTS / "md_trajectory_metrics.png"
        fig.savefig(png, dpi=150)
        print(f"wrote {png.relative_to(ROOT)}")
    except Exception as e:
        print(f"  plotting skipped: {type(e).__name__}: {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
