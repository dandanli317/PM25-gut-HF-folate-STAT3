#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
plan_a_run.py  (PLAN A — executed on the recovered trajectory)
==============================================================
Recompute every published STAT3-SH2/folate MD metric from the recovered
production trajectory, after undoing the periodic wrapping that corrupted the
original analysis.

Facts established by the diagnostics
------------------------------------
* `DCDReporter(dcd_file, chunk_steps)` in step4_md_simulation.py uses the default
  `enforcePeriodicBox=True`, so positions were written wrapped, and the DCD
  carries no unit cell.
* The protein is intact in every frame (CA-CA 3.00-4.04 A, zero breaks).
* 51 of the folate's 53 covalent bonds are chemically perfect in every frame;
  only the 2 bonds involving wrapped atoms are stretched, and their apparent
  lengths grow monotonically (391/709 A at frame 0 to 2730/2902 A at frame 49).

Because the bond graph is complete (51 atoms, 19 hydrogens, fully connected),
each wrapped atom can be returned by translating it by whole box lengths.  The
box length is inferred as the value that restores normal bond lengths.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdtraj as md  # noqa: E402
from mdlib import (DEP, ORIG, ROOT, STAGE, kabsch, load_connectivity,  # noqa: E402
                   stage_trajectory, unwrap)

OUT = ROOT / "audit" / "results"
REP = ROOT / "audit" / "reports"
PUBLISHED = {"centroid_nm": 144.8625, "rmsd_nm": 487.4789,
             "maxdisp_nm": 2636.5341, "hbonds_per_frame": 0.0, "n_frames": 50}

# ---------------------------------------------------------------------------
print("=" * 92)
print("1. load data")
print("=" * 92)
info, lig, prot, lig_bonds, ca = load_connectivity()
print(f"  connectivity: {len(info)} atoms; ligand {len(lig)} "
      f"({len(lig_bonds)} bonds); protein {len(prot)}; CA {len(ca)}")
dcd, top = stage_trajectory()
traj = md.load_dcd(str(dcd), top=str(top))
X = traj.xyz
n = traj.n_frames
print(f"  trajectory  : {n} frames x {traj.n_atoms} atoms, "
      f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps")
assert traj.n_atoms == len(info), "atom count mismatch"
prot_bonds = [(a, b) for a, b in zip(
    [prot.index(c) for c in ca[:-1]], [prot.index(c) for c in ca[1:]])]

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("2. infer the box length: the value that restores normal ligand bonds")
print("=" * 92)
print(f"  {'box (nm)':>10}{'max bond (A)':>15}{'median (A)':>13}{'bonds>2A':>10}"
      f"{'extent (A)':>13}")
best = None
for box in np.arange(0.5, 20.001, 0.05):
    Lu = unwrap(X[0][lig], lig_bonds, box)
    d = np.array([np.linalg.norm(Lu[i] - Lu[j]) for i, j in lig_bonds]) * 10
    ext = float(np.linalg.norm(Lu.max(0) - Lu.min(0))) * 10
    if best is None or d.max() < best[0]:
        best = (d.max(), box, d.copy(), ext)
    if abs(box * 4 - round(box * 4)) < 1e-9 and box >= 2.0:
        print(f"  {box:10.2f}{d.max():15.2f}{np.median(d):13.2f}"
              f"{int((d>2).sum()):10d}{ext:13.2f}")
maxbond, box, dvals, ext0 = best
print(f"\n  best box = {box:.2f} nm -> max bond {maxbond:.2f} A, extent {ext0:.2f} A")
print(f"  bond lengths there: {np.round(np.sort(dvals),2)}")
print(f"  bonds still >2 A: {int((dvals>2).sum())}/{len(dvals)}")

usable = maxbond < 2.0 and ext0 < 25
print(f"\n  unwrapping {'SUCCEEDED' if usable else 'FAILED'} "
      f"(criterion: max bond <2 A and extent <25 A)")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("3. unwrap all frames and compute metrics")
print("=" * 92)
lig_u = np.array([unwrap(X[f][lig], lig_bonds, box) for f in range(n)])
prot_u = np.array([unwrap(X[f][prot], prot_bonds, box) for f in range(n)])
exts = np.array([np.linalg.norm(lig_u[f].max(0) - lig_u[f].min(0)) * 10
                 for f in range(n)])
devs = np.array([np.median(np.abs(
    np.array([np.linalg.norm(lig_u[f][i] - lig_u[f][j]) for i, j in lig_bonds]) * 10
    - 1.42)) for f in range(n)])
print(f"  ligand extent : min {exts.min():.2f}, median {np.median(exts):.2f}, "
      f"max {exts.max():.2f} A   (valid folate ~10-15 A)")
print(f"  bond deviation: median {np.median(devs):.3f} A, max {devs.max():.3f} A")

L0 = lig_u[0]
centroid = np.linalg.norm(lig_u.mean(1) - L0.mean(0), axis=1)
maxdisp = np.linalg.norm(lig_u - L0[None], axis=2).max(1)
rmsd = np.array([kabsch(L0, lig_u[f]) for f in range(n)])

# bring both molecules into one image (align centroids), then measure contacts
lig_al = lig_u + (prot_u.mean(1) - lig_u.mean(1))[:, None, :]
dmat = np.linalg.norm(lig_al[:, :, None, :] - prot_u[:, None, :, :], axis=3)
mindist = dmat.min(axis=(1, 2))
contacts = (dmat < 0.4).sum(axis=(1, 2))

print(f"\n  {'metric':34}{'frame0':>10}{'final':>10}{'max':>11}{'published':>12}"
      f"{'ratio':>9}")
for nm, s, pub in (("ligand centroid displacement", centroid, PUBLISHED["centroid_nm"]),
                   ("ligand RMSD (Kabsch)", rmsd, PUBLISHED["rmsd_nm"]),
                   ("max per-atom displacement", maxdisp, PUBLISHED["maxdisp_nm"])):
    print(f"  {nm:34}{s[0]:10.3f}{s[-1]:10.3f}{s.max():11.3f}{pub:12.3f}"
          f"{pub/max(s.max(),1e-9):8.1f}x")
print(f"  {'ligand-protein min distance':34}{mindist[0]:10.3f}{mindist[-1]:10.3f}"
      f"{mindist.max():11.3f}{'--':>12}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("4. contacts and hydrogen bonds on unwrapped coordinates")
print("=" * 92)
print(f"  frames with any ligand-protein contact <4 A: {int((contacts>0).sum())}/{n}")
print(f"  max contacts in any frame: {contacts.max()}")
lh = [k for k, g in enumerate(lig) if info[g][2] in ("N", "O")]
ph = [k for k, g in enumerate(prot) if info[g][2] in ("N", "O")]
hb = np.zeros(n, dtype=int)
for f in range(n):
    D, A = lig_al[f][lh], prot_u[f][ph]
    hb[f] = int((np.linalg.norm(D[:, None, :] - A[None, :, :], axis=2) < 0.35).sum())
print(f"  frames with an N/O pair within 3.5 A: {int((hb>0).sum())}/{n}, max {hb.max()}")
print(f"  published protein-ligand H-bonds: {PUBLISHED['hbonds_per_frame']:.0f}/frame "
      f"(0 of 50 frames)")

# ---------------------------------------------------------------------------
payload = {
    "trajectory": "HF模拟-本地/md_simulation/production_trajectory_part1.dcd",
    "topology": "HF模拟-本地/md_simulation/ref_structure.pdb",
    "n_frames": int(n), "time_ps": [float(traj.time[0]), float(traj.time[-1])],
    "unitcell_in_dcd": traj.unitcell_lengths is not None,
    "wrap_defect_confirmed": True,
    "inferred_box_nm": float(box),
    "unwrap_quality": {"max_bond_A": float(maxbond),
                       "median_bond_deviation_A": float(np.median(devs)),
                       "ligand_extent_A_median": float(np.median(exts)),
                       "usable": bool(usable)},
    "metrics_nm": {
        "centroid_displacement": {"frame0": float(centroid[0]),
                                  "final": float(centroid[-1]),
                                  "max": float(centroid.max()),
                                  "published": PUBLISHED["centroid_nm"]},
        "ligand_rmsd_kabsch": {"frame0": float(rmsd[0]), "final": float(rmsd[-1]),
                               "max": float(rmsd.max()),
                               "published": PUBLISHED["rmsd_nm"]},
        "max_atom_displacement": {"final": float(maxdisp[-1]),
                                  "max": float(maxdisp.max()),
                                  "published": PUBLISHED["maxdisp_nm"]},
        "ligand_protein_min_distance": {"frame0": float(mindist[0]),
                                        "final": float(mindist[-1]),
                                        "min": float(mindist.min()),
                                        "max": float(mindist.max())},
    },
    "contacts_under_4A": {"frames_with_any": int((contacts > 0).sum()),
                          "max": int(contacts.max())},
    "hbonds": {"frames_with_any": int((hb > 0).sum()), "max": int(hb.max()),
               "published_per_frame": PUBLISHED["hbonds_per_frame"]},
    "series": {"time_ps": traj.time.tolist(), "centroid_nm": centroid.tolist(),
               "rmsd_nm": rmsd.tolist(), "maxdisp_nm": maxdisp.tolist(),
               "mindist_nm": mindist.tolist(), "contacts": contacts.tolist(),
               "hbonds": hb.tolist(), "ligand_extent_A": exts.tolist()},
}
(OUT / "plan_a_results.json").write_text(
    json.dumps(payload, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'plan_a_results.json'}")

# ---------------------------------------------------------------------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = traj.time / 1000.0
    fig, ax = plt.subplots(5, 1, figsize=(9.5, 13), sharex=True)
    ax[0].plot(t, centroid, "o-", ms=3); ax[0].axhline(PUBLISHED["centroid_nm"],
                                                       color="r", ls="--",
                                                       label="published 144.86 nm")
    ax[0].set_ylabel("ligand centroid\ndisplacement (nm)"); ax[0].legend(fontsize=8)
    ax[1].plot(t, rmsd, "o-", ms=3); ax[1].axhline(PUBLISHED["rmsd_nm"], color="r",
                                                   ls="--", label="published 487.48 nm")
    ax[1].set_ylabel("ligand RMSD (nm)"); ax[1].legend(fontsize=8)
    ax[2].plot(t, maxdisp, "o-", ms=3); ax[2].axhline(PUBLISHED["maxdisp_nm"],
                                                      color="r", ls="--",
                                                      label="published 2636.53 nm")
    ax[2].set_ylabel("max atom\ndisplacement (nm)"); ax[2].legend(fontsize=8)
    ax[3].plot(t, mindist, "o-", ms=3); ax[3].set_ylabel("min ligand-protein\ndistance (nm)")
    ax[4].plot(t, contacts, "o-", ms=3); ax[4].set_ylabel("contacts <4 A")
    ax[4].set_xlabel("time (ns)")
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle("STAT3 SH2 + folate — recomputed from the recovered trajectory\n"
                 "(periodic wrapping undone; published values in red)")
    fig.tight_layout()
    png = REP / "plan_a_md_metrics.png"
    fig.savefig(png, dpi=150)
    print(f"wrote {png.relative_to(ROOT)}")
except Exception as e:
    print(f"plotting skipped: {type(e).__name__}: {e}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("VERDICT")
print("=" * 92)
print(f"""  inferred box {box:.2f} nm; unwrap {'usable' if usable else 'NOT usable'}
    max ligand bond {maxbond:.2f} A, extent {np.median(exts):.1f} A (median)

  published -> recomputed
    centroid displacement  {PUBLISHED['centroid_nm']:9.2f} -> {centroid.max():9.3f} nm
    ligand RMSD            {PUBLISHED['rmsd_nm']:9.2f} -> {rmsd.max():9.3f} nm
    max atom displacement  {PUBLISHED['maxdisp_nm']:9.2f} -> {maxdisp.max():9.3f} nm
    protein-ligand H-bonds {PUBLISHED['hbonds_per_frame']:9.0f} -> {hb.mean():9.2f} /frame""")
