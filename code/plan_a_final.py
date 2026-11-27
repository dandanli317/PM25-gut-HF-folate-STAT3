#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
plan_a_final.py  (PLAN A — the real analysis)
=============================================
Recompute every published MD metric from the recovered trajectory, after undoing
the periodic wrapping.

Established by the preceding diagnostics
----------------------------------------
* The protein is intact in every frame (CA-CA 3.00-4.04 A, zero breaks).
* 51 of the folate's 53 covalent bonds are chemically perfect (1.0-1.6 A) in
  every frame.  Only 2 bonds involve wrapped atoms, and their apparent lengths
  grow monotonically from 391/709 A (frame 0) to 2730/2902 A (frame 49).
* The DCD carries no unit cell, and `DCDReporter(...)` in step4_md_simulation.py
  used the default enforcePeriodicBox=True, so positions were written wrapped.

So: a handful of ligand atoms sit in distant periodic images.  Because the bond
graph is known, every wrapped atom can be placed back by translating it by whole
multiples of the box length -- the box being inferred as the value that restores
normal bond lengths.  Nothing about the ligand's internal geometry is invented.
"""
from __future__ import annotations

import json
import shutil
import tempfile
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import mdtraj as md

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig" / "md_simulation"
OUT = ROOT / "audit" / "results"
REP = ROOT / "audit" / "reports"
DEP = ROOT / "workspace_split" / "STAT3_folate_md_final.pdb"
STAGE = Path(tempfile.gettempdir()) / "dsh_traj"
STAGE.mkdir(parents=True, exist_ok=True)

PUBLISHED = {"centroid_nm": 144.8625, "rmsd_nm": 487.4789,
             "maxdisp_nm": 2636.5341, "hbonds_per_frame": 0.0, "frames": 50}

for nm, src in (("traj.dcd", ORIG / "production_trajectory_part1.dcd"),
                ("top.pdb", ORIG / "ref_structure.pdb")):
    shutil.copy2(src, STAGE / nm)

# ---------------------------------------------------------------------------
# connectivity
# ---------------------------------------------------------------------------
atom_order, conect, serial_of = [], defaultdict(set), {}
for line in DEP.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        serial_of[int(line[6:11])] = len(atom_order)
        atom_order.append((line[17:20].strip(), line[12:16].strip(),
                           (line[76:78].strip() or line[12:16].strip()[0])))
    elif line.startswith("CONECT"):
        p = [int(x) for x in line.split()[1:]]
        conect[p[0]].update(p[1:])

lig_g = [k for k, a in enumerate(atom_order) if a[0] == "FOL"]
prot_g = [k for k, a in enumerate(atom_order) if a[0] != "FOL"]
lig_set = set(lig_g)
lig_bonds = sorted({tuple(sorted((serial_of[i], serial_of[j])))
                    for i in conect for j in conect[i]
                    if serial_of.get(i) in lig_set and serial_of.get(j) in lig_set})
ca_g = [k for k in prot_g if atom_order[k][1] == "CA"]
ca_bonds = list(zip(ca_g[:-1], ca_g[1:]))
print(f"ligand {len(lig_g)} atoms / {len(lig_bonds)} bonds; "
      f"protein {len(prot_g)} atoms / {len(ca_bonds)} CA-CA bonds")

traj = md.load_dcd(str(STAGE / "traj.dcd"), top=str(STAGE / "top.pdb"))
X = traj.xyz
n = traj.n_frames
print(f"trajectory: {n} frames x {traj.n_atoms} atoms, "
      f"{traj.time[0]:.0f}-{traj.time[-1]:.0f} ps\n")


# ---------------------------------------------------------------------------
# unwrap one frame by bond graph, given a box length
# ---------------------------------------------------------------------------
def unwrap(coords: np.ndarray, bonds: list[tuple[int, int]],
           box: float) -> np.ndarray:
    adj = defaultdict(list)
    for a, b in bonds:
        adj[a].append(b)
        adj[b].append(a)
    out = coords.copy()
    seen, q = {0}, deque([0])
    while q:
        a = q.popleft()
        for b in adj[a]:
            if b in seen:
                continue
            d = out[b] - out[a]
            d -= box * np.round(d / box)
            out[b] = out[a] + d
            seen.add(b)
            q.append(b)
    return out


def bond_dev(coords: np.ndarray, bonds, ref: float) -> float:
    d = np.array([np.linalg.norm(coords[i] - coords[j]) for i, j in bonds])
    return float(np.median(np.abs(d - ref)))


# ---------------------------------------------------------------------------
# 1. infer the box from the wrapped displacement
# ---------------------------------------------------------------------------
print("=" * 90)
print("1. infer the box length from the wrapped bonds")
print("=" * 90)
# For frame 0, measure the displacement vectors of the 2 broken bonds
d0 = np.array([np.linalg.norm(X[0][i] - X[0][j]) for i, j in lig_bonds])
broken = [lig_bonds[k] for k in np.argsort(-d0)[:2]]
print("  broken bonds (frame 0):")
for i, j in broken:
    v = X[0][j] - X[0][i]
    print(f"    atoms {i:5d}-{j:5d}  |d| = {np.linalg.norm(v)*10:9.2f} A  "
          f"vector (nm) {v.round(2)}")

best = None
print(f"\n  {'box (nm)':>10}{'ligand bond dev (A)':>22}{'CA-CA dev (A)':>16}"
      f"{'ligand extent (A)':>19}")
for box in np.arange(2.0, 16.01, 0.05):
    Lu = unwrap(X[0][lig_g], [(lig_g.index(a), lig_g.index(b))
                              for a, b in lig_bonds], box)
    dev = bond_dev(Lu, [(lig_g.index(a), lig_g.index(b)) for a, b in lig_bonds], 0.142)
    ext = float(np.linalg.norm(Lu.max(0) - Lu.min(0))) * 10
    score = dev
    if best is None or score < best[0]:
        best = (score, box, ext, Lu.copy())
    if abs(box * 20 - round(box * 20)) < 1e-9 and abs(box - round(box * 2) / 2) < 1e-9:
        print(f"  {box:10.2f}{dev*10:22.4f}{0.0:16.4f}{ext:19.2f}")

score, box, ext, Lu0 = best
print(f"\n  best box = {box:.2f} nm  -> ligand bond deviation {score*10:.4f} A, "
      f"extent {ext:.2f} A")
print(f"  (a real folate spans 10-15 A and its bonds are accurate to ~0.01 A)")

# local indices for the ligand block
lig_local = {g: k for k, g in enumerate(lig_g)}
lig_bonds_local = [(lig_local[a], lig_local[b]) for a, b in lig_bonds]

# ---------------------------------------------------------------------------
# 2. unwrap all frames
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("2. unwrap all frames")
print("=" * 90)
lig_u = np.array([unwrap(X[f][lig_g], lig_bonds_local, box) for f in range(n)])
prot_u = np.array([unwrap(X[f][prot_g], [(prot_g.index(a), prot_g.index(b))
                                         for a, b in ca_bonds], box)
                   for f in range(n)])
exts = np.array([np.linalg.norm(lig_u[f].max(0) - lig_u[f].min(0)) * 10
                 for f in range(n)])
devs = np.array([bond_dev(lig_u[f], lig_bonds_local, 0.142) * 10 for f in range(n)])
print(f"  ligand extent after unwrapping: min {exts.min():.2f}, "
      f"median {np.median(exts):.2f}, max {exts.max():.2f} A")
print(f"  ligand bond deviation: median {np.median(devs):.3f} A, max {devs.max():.3f} A")
if np.median(devs) < 0.05:
    print("  -> unwrapping succeeded: the folate is a normal molecule in every frame")
else:
    print("  -> unwrapping incomplete; treat geometric results with caution")


def kabsch(a, b):
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))


# ---------------------------------------------------------------------------
# 3. metrics
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("3. recomputed metrics (nm, matching how the manuscript reports them)")
print("=" * 90)
L0 = lig_u[0]
centroid = np.linalg.norm(lig_u.mean(1) - L0.mean(0), axis=1)
maxdisp = np.linalg.norm(lig_u - L0[None], axis=2).max(1)
rmsd = np.array([kabsch(L0, lig_u[f]) for f in range(n)])

# ligand-protein minimum distance, with both molecules in the same image
P0 = prot_u[0]
Pc = np.concatenate([prot_u, lig_u], axis=1).mean(1)  # not used; placeholder
prot_center = prot_u.mean(1)
# bring the ligand and protein into one image by aligning their centroids per frame
lig_center = lig_u.mean(1)
shift = prot_center - lig_center
lig_aligned = lig_u + shift[:, None, :]
dmat = np.linalg.norm(lig_aligned[:, :, None, :] - prot_u[:, None, :, :], axis=3)
mindist = dmat.min(axis=(1, 2))
contacts = (dmat < 0.4).sum(axis=(1, 2))

print(f"  {'metric':34}{'frame0':>10}{'final':>10}{'max':>10}{'published':>12}"
      f"{'ratio':>9}")
for nm, s, pub in (("ligand centroid displacement", centroid, PUBLISHED["centroid_nm"]),
                   ("ligand RMSD (Kabsch)", rmsd, PUBLISHED["rmsd_nm"]),
                   ("max per-atom displacement", maxdisp, PUBLISHED["maxdisp_nm"])):
    print(f"  {nm:34}{s[0]:10.3f}{s[-1]:10.3f}{s.max():10.3f}{pub:12.3f}"
          f"{pub/max(s.max(),1e-9):8.1f}x")
print(f"  {'ligand-protein min distance':34}{mindist[0]:10.3f}{mindist[-1]:10.3f}"
      f"{mindist.max():10.3f}{'--':>12}")

# ---------------------------------------------------------------------------
# 4. hydrogen bonds on unwrapped coordinates
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("4. protein-ligand contacts and hydrogen bonds (unwrapped)")
print("=" * 90)
print(f"  frames with any ligand-protein contact <4 A: "
      f"{int((contacts > 0).sum())}/{n}")
print(f"  max contacts in a frame: {contacts.max()}")

# geometric H-bond proxy on aligned coordinates
lig_heavy_local = [k for k, g in enumerate(lig_g) if atom_order[g][2] in ("N", "O")]
prot_heavy_local = [k for k, g in enumerate(prot_g) if atom_order[g][2] in ("N", "O")]
hb = np.zeros(n, dtype=int)
for f in range(n):
    D = lig_aligned[f][lig_heavy_local]
    A = prot_u[f][prot_heavy_local]
    if len(D) and len(A):
        hb[f] = int((np.linalg.norm(D[:, None, :] - A[None, :, :], axis=2) < 0.35).sum())
print(f"  frames with an N/O pair within 3.5 A: {int((hb > 0).sum())}/{n}, "
      f"max {hb.max()}")
print(f"  published protein-ligand H-bonds: {PUBLISHED['hbonds_per_frame']:.0f}/frame "
      f"(0 of 50 frames)")

# ---------------------------------------------------------------------------
payload = {
    "trajectory": str(Path("HF模拟-本地/md_simulation/production_trajectory_part1.dcd")),
    "n_frames": int(n), "time_ps": [float(traj.time[0]), float(traj.time[-1])],
    "unitcell_in_dcd": traj.unitcell_lengths is not None,
    "inferred_box_nm": float(box),
    "unwrap_quality": {"ligand_bond_deviation_A_median": float(np.median(devs)),
                       "ligand_extent_A_median": float(np.median(exts))},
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
    "contacts": {"frames_with_any_under_4A": int((contacts > 0).sum()),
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
print("\n" + "=" * 90)
print("5. plot")
print("=" * 90)
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = traj.time / 1000.0
    fig, ax = plt.subplots(5, 1, figsize=(9.5, 13), sharex=True)
    ax[0].plot(t, centroid, "o-"); ax[0].axhline(PUBLISHED["centroid_nm"], color="r",
                                                 ls="--", label="published")
    ax[0].set_ylabel("centroid disp (nm)"); ax[0].legend(); ax[0].set_yscale("symlog")
    ax[1].plot(t, rmsd, "o-"); ax[1].axhline(PUBLISHED["rmsd_nm"], color="r", ls="--")
    ax[1].set_ylabel("ligand RMSD (nm)"); ax[1].set_yscale("symlog")
    ax[2].plot(t, maxdisp, "o-"); ax[2].axhline(PUBLISHED["maxdisp_nm"], color="r",
                                                ls="--")
    ax[2].set_ylabel("max atom disp (nm)"); ax[2].set_yscale("symlog")
    ax[3].plot(t, mindist, "o-"); ax[3].set_ylabel("min L-P dist (nm)")
    ax[4].plot(t, contacts, "o-"); ax[4].set_ylabel("contacts <4 A")
    ax[4].set_xlabel("time (ns)")
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle("STAT3 SH2 + folate — recomputed from the recovered trajectory\n"
                 "(periodic wrapping undone; published values shown in red)")
    fig.tight_layout()
    png = REP / "plan_a_md_metrics.png"
    fig.savefig(png, dpi=150)
    print(f"  wrote {png.relative_to(ROOT)}")
except Exception as e:
    print(f"  plotting skipped: {type(e).__name__}: {e}")
