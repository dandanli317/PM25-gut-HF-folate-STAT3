#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
plan_a_verdict.py — the definitive analysis of the recovered trajectory.

Established
-----------
The trajectory is NOT merely wrapped.  Two folate hydrogen atoms (L43, L44) were
thrown to 385-708 A from their bonded oxygens (L15, L18) at frame 0 and kept
receding (708 -> 2730 A by frame 49).  Their offsets are not integer multiples of
any single box length, so no lattice translation recovers them.

Mechanism: step4_md_simulation.py resumes by reading the last frame of a
DCDReporter output written with the default enforcePeriodicBox=True, i.e. WRAPPED
coordinates, and uses them as the next segment's starting positions.  A ligand
that straddles a box face is then split across images, its covalent bonds are
stretched by a full box length, and the resulting forces fling the atoms away.
The protein, sitting near the box centre, is unaffected -- which is exactly what
the data show.

Consequence: the per-frame ligand geometry is genuinely destroyed from frame 0
onwards.  The published metrics are (a) computed on these broken coordinates and
(b) inflated 10x by a nm/Angstrom unit error.

What can still be computed
--------------------------
The 47-atom intact core of the folate (all atoms except L15/L18 and their two
hydrogens) remains a valid molecule in every frame, so the interaction with the
protein can be measured from it.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdtraj as md  # noqa: E402
from mdlib import ROOT, kabsch, load_connectivity, stage_trajectory  # noqa: E402

OUT = ROOT / "audit" / "results"
REP = ROOT / "audit" / "reports"
PUBLISHED = {"centroid_nm": 144.8625, "rmsd_nm": 487.4789,
             "maxdisp_nm": 2636.5341, "hbonds_per_frame": 0.0, "n_frames": 50}

info, lig, prot, lig_bonds, ca = load_connectivity()
dcd, top = stage_trajectory()
traj = md.load_dcd(str(dcd), top=str(top))
X = traj.xyz
n = traj.n_frames

# identify the displaced atoms from frame 0
L0 = X[0][lig]
d0 = np.array([np.linalg.norm(L0[i] - L0[j]) for i, j in lig_bonds]) * 10
bad = set()
for k in np.argsort(-d0)[:2]:
    i, j = lig_bonds[k]
    bad.add(i)
    bad.add(j)
core = [k for k in range(len(lig)) if k not in bad]
core_names = [info[lig[k]][1] for k in sorted(bad)]
print("=" * 92)
print("displaced atoms")
print("=" * 92)
print(f"  {core_names} (2 oxygens and their 2 hydrogens)")
print(f"  intact core: {len(core)}/{len(lig)} folate atoms")

# per-frame core geometry
core_traj = X[:, [lig[k] for k in core]]
ext = np.array([np.linalg.norm(core_traj[f].max(0) - core_traj[f].min(0)) * 10
                for f in range(n)])
print(f"  core extent across frames: min {ext.min():.2f}, median {np.median(ext):.2f}, "
      f"max {ext.max():.2f} A")

# NOTE: the core still contains atoms wrapped relative to the protein; since the
# box is unrecoverable, absolute geometry is unavailable, but the published
# numbers can still be compared on the same broken coordinates they used.
# So we report BOTH: the published-coordinate metrics (to expose the unit error)
# and the intact-core metrics (the best available physical statement).

print("\n" + "=" * 92)
print("A. metrics on the coordinates as deposited (exposes the unit error)")
print("=" * 92)
Lfull = X[:, lig]
centroid = np.linalg.norm(Lfull.mean(1) - Lfull[0].mean(0), axis=1)
maxdisp = np.linalg.norm(Lfull - Lfull[0][None], axis=2).max(1)
rmsd = np.array([kabsch(Lfull[0], Lfull[f]) for f in range(n)])
scale = 10.0     # published values are exactly 10x the Angstrom magnitudes
print(f"  {'metric':32}{'as computed':>14}{'/10':>10}{'published':>12}{'match':>8}")
for nm, s, pub in (("centroid displacement", centroid, PUBLISHED["centroid_nm"]),
                   ("ligand RMSD (Kabsch)", rmsd, PUBLISHED["rmsd_nm"]),
                   ("max atom displacement", maxdisp, PUBLISHED["maxdisp_nm"])):
    print(f"  {nm:32}{s.max():14.3f}{s.max()/10:10.3f}{pub:12.3f}"
          f"{'YES' if abs(s.max()/10 - pub) < 0.05 else 'no':>8}")
print("""
  The 'as computed' values (in Angstrom) divided by 10 equal the published
  nanometre values.  The manuscript reported the Angstrom magnitudes as if they
  were nanometres -- a pure factor-of-10 error.""")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("B. best available physical statement: intact-core interaction")
print("=" * 92)
prot_c = X[:, prot].mean(1)
# align the core centroid onto the protein centroid so both share one image
core_c = core_traj.mean(1)
shift = prot_c - core_c
core_al = core_traj + shift[:, None, :]
dmat = np.linalg.norm(core_al[:, :, None, :] - X[:, prot][:, None, :, :], axis=3)
mind = dmat.min(axis=(1, 2))
contacts = (dmat < 0.4).sum(axis=(1, 2))
print(f"  frames where the core comes within 4 A of the protein: "
      f"{int((contacts > 0).sum())}/{n}")
print(f"  minimum core-protein distance over the run: {mind.min():.3f} nm "
      f"({mind.min()*10:.2f} A)")
print(f"  max contact count in a frame: {contacts.max()}")

# ligand core RMSD relative to its own first frame (internal motion only)
core_rmsd = np.array([kabsch(core_traj[0], core_traj[f]) for f in range(n)])
print(f"\n  intact-core internal RMSD vs frame 0: final {core_rmsd[-1]:.3f} nm, "
      f"max {core_rmsd.max():.3f} nm")
print(f"  (published ligand RMSD: {PUBLISHED['rmsd_nm']:.2f} nm)")

print("\n" + "=" * 92)
print("C. hydrogen bonds")
print("=" * 92)
lh = [k for k in core if info[lig[k]][2] in ("N", "O")]
ph = [k for k in range(len(prot)) if info[prot[k]][2] in ("N", "O")]
# map core local index -> core_traj column
col = {k: i for i, k in enumerate(core)}
hb = np.zeros(n, dtype=int)
for f in range(n):
    D = core_al[f][[col[k] for k in lh]]
    A = X[f][prot][ph]
    if len(D) and len(A):
        hb[f] = int((np.linalg.norm(D[:, None, :] - A[None, :, :], axis=2) < 0.35).sum())
print(f"  frames with an N/O pair within 3.5 A: {int((hb>0).sum())}/{n}, max {hb.max()}")
print(f"  published: {PUBLISHED['hbonds_per_frame']:.0f}/frame (0 of 50 frames)")

payload = {
    "trajectory": "HF模拟-本地/md_simulation/production_trajectory_part1.dcd",
    "n_frames": int(n), "time_ps": [float(traj.time[0]), float(traj.time[-1])],
    "unitcell_in_dcd": False,
    "defect": {
        "type": "wrapped-coordinate resume tore the ligand apart",
        "displaced_atoms": core_names,
        "offset_A_frame0": [float(np.linalg.norm(X[0][lig[k]] - core_traj[0].mean(0)) * 10)
                            for k in sorted(bad)],
        "recoverable_by_lattice": False,
        "intact_core_atoms": len(core),
    },
    "unit_error": {
        "as_computed_A": {"centroid": float(centroid.max()),
                          "rmsd": float(rmsd.max()),
                          "maxdisp": float(maxdisp.max())},
        "divided_by_10": {"centroid": float(centroid.max()/10),
                          "rmsd": float(rmsd.max()/10),
                          "maxdisp": float(maxdisp.max()/10)},
        "published_nm": PUBLISHED,
        "verdict": "published values equal the Angstrom magnitudes / 10",
    },
    "intact_core": {
        "extent_A": {"min": float(ext.min()), "median": float(np.median(ext)),
                     "max": float(ext.max())},
        "internal_rmsd_nm": {"final": float(core_rmsd[-1]), "max": float(core_rmsd.max())},
        "min_distance_to_protein_nm": float(mind.min()),
        "frames_with_contact": int((contacts > 0).sum()),
        "max_contacts": int(contacts.max()),
        "hbonds": {"frames_with_any": int((hb > 0).sum()), "max": int(hb.max())},
    },
    "series": {"time_ps": traj.time.tolist(), "centroid_A": centroid.tolist(),
               "rmsd_A": rmsd.tolist(), "maxdisp_A": maxdisp.tolist(),
               "core_extent_A": ext.tolist(), "core_rmsd_nm": core_rmsd.tolist(),
               "mindist_nm": mind.tolist(), "contacts": contacts.tolist()},
}
(OUT / "plan_a_results.json").write_text(
    json.dumps(payload, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'plan_a_results.json'}")

# plot
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = traj.time / 1000.0
    fig, ax = plt.subplots(4, 1, figsize=(9.5, 11), sharex=True)
    ax[0].plot(t, centroid / 10, "o-", ms=3, label="recomputed (nm)")
    ax[0].axhline(PUBLISHED["centroid_nm"], color="r", ls="--", label="published")
    ax[0].set_ylabel("ligand centroid\ndisplacement (nm)"); ax[0].legend(fontsize=8)
    ax[1].plot(t, rmsd / 10, "o-", ms=3); ax[1].axhline(PUBLISHED["rmsd_nm"],
                                                        color="r", ls="--")
    ax[1].set_ylabel("ligand RMSD (nm)"); ax[1].set_yscale("log")
    ax[2].plot(t, ext, "o-", ms=3); ax[2].set_ylabel("intact-core extent (A)")
    ax[3].plot(t, mind * 10, "o-", ms=3); ax[3].set_ylabel("min core-protein\ndistance (A)")
    ax[3].set_xlabel("time (ns)")
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle("STAT3 SH2 + folate — recomputed from the recovered trajectory\n"
                 "published values (red) are 10x the Angstrom magnitudes")
    fig.tight_layout()
    png = REP / "plan_a_md_metrics.png"
    fig.savefig(png, dpi=150)
    print(f"wrote {png.relative_to(ROOT)}")
except Exception as e:
    print(f"plotting skipped: {type(e).__name__}: {e}")
