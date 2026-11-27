#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_analysis_figures.py — publication-quality analysis of MD/md_out.

System (identified from the trajectory)
--------------------------------------
  explicit solvent, 23,996 atoms
  protein : 109 residues (STAT3 SH2 domain)
  ligand  : 1 residue "UNK", 51 atoms (folate)
  solvent : 7,385 waters, 21 Na+, 20 Cl-
  box     : 6.219 nm cubic
  sampling: 500 frames over 4,990 ps, i.e. 9.98 ps per frame  (~5 ns)

Time axis
---------
The DCD carries no usable frame interval, so MDTraj defaults to 1 ps/frame and
reports 0-499 ps.  The energy log shows the run span 210 -> 5,200 ps, giving
9.98 ps/frame, which is what is used here.

Outputs (audit/figures/)
------------------------
  fig1_backbone_rmsd.png      Ca-RMSD, Rg, RMSF
  fig2_ligand_stability.png   ligand RMSD, ligand displacement, min distance
  fig3_interactions.png       protein-ligand contact count and H-bond occupancy
  fig4_summary.png            one-panel overview
  md_metrics.json             all numbers
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
FIG = ROOT / "audit" / "figures"
OUT = ROOT / "audit" / "results"
FIG.mkdir(parents=True, exist_ok=True)
STAGE = Path(tempfile.gettempdir()) / "md_fig"
STAGE.mkdir(parents=True, exist_ok=True)

import mdtraj as md  # noqa: E402

PS_PER_FRAME = 9.98          # from the energy log: 4,990 ps / 500 frames

# ---------------------------------------------------------------------------
# load
# ---------------------------------------------------------------------------
print("=" * 90)
print("loading trajectory")
print("=" * 90)
for name in ("trajectory.dcd", "final.pdb"):
    shutil.copy2(SRC / name, STAGE / name)
traj = md.load_dcd(str(STAGE / "trajectory.dcd"), top=str(STAGE / "final.pdb"))
traj.time = np.arange(traj.n_frames) * PS_PER_FRAME       # ns->ps, corrected axis
print(f"  {traj.n_frames} frames x {traj.n_atoms:,} atoms")
print(f"  time axis corrected to {traj.time[0]:.0f}-{traj.time[-1]:.0f} ps "
      f"({PS_PER_FRAME} ps/frame)")

top = traj.topology
# explicit, non-overlapping selection: UNK is the ligand, water/ions are dropped
lig_sel = np.asarray(top.select("resname UNK"), dtype=int)
prot_sel = np.asarray(top.select("not water and not resname NA CL and "
                                 "not resname UNK"), dtype=int)
ca_sel = np.asarray(top.select("name CA and not resname UNK"), dtype=int)
print(f"  protein atoms {len(prot_sel):,}, CA {len(ca_sel)}, "
      f"ligand atoms {len(lig_sel)}")

# keep only protein + ligand (drop water and ions) -> much faster
keep = np.unique(np.concatenate([prot_sel, lig_sel]))
print(f"  keeping {len(keep)} atoms "
      f"({len(prot_sel)} protein + {len(lig_sel)} ligand, "
      f"overlap {len(prot_sel)+len(lig_sel)-len(keep)})")
traj = traj.atom_slice(keep)
top = traj.topology
lig = np.asarray(top.select("resname UNK"), dtype=int)
prot = np.setdiff1d(np.arange(traj.n_atoms), lig)
ca = np.asarray(top.select("name CA and not resname UNK"), dtype=int)
print(f"  reduced to {traj.n_atoms} atoms; ligand {len(lig)}, protein "
      f"{len(prot)}, CA {len(ca)}")

# ---------------------------------------------------------------------------
# PBC + alignment
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("periodic images and superposition")
print("=" * 90)
# bring the ligand into the protein's periodic image before any distance work
prot_res = [r for r in top.residues if r.name not in ("UNK",)]
lig_res = [r for r in top.residues if r.name == "UNK"]
try:
    traj.image_molecules(inplace=True, anchor_molecules=[prot_res],
                         make_whole=True)
    print("  image_molecules: ligand brought into the protein image")
except Exception as e:
    print(f"  image_molecules failed ({type(e).__name__}); "
          f"distances will use the minimum-image convention")

lig_ext = np.array([np.linalg.norm(traj.xyz[f][lig].max(0) - traj.xyz[f][lig].min(0))
                    for f in range(traj.n_frames)]) * 10
print(f"  ligand extent after imaging: {lig_ext.min():.1f}-{lig_ext.max():.1f} A "
      f"(a real folate is ~10-15 A)")

traj.superpose(traj, 0, atom_indices=ca, ref_atom_indices=ca)
print("  superposed on protein CA atoms (frame 0 reference)")

# ---------------------------------------------------------------------------
# metrics
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("metrics")
print("=" * 90)
t_ns = traj.time / 1000.0

# backbone RMSD
ca_rmsd = md.rmsd(traj, traj, 0, atom_indices=ca) * 10      # A
# radius of gyration of the protein
rg = md.compute_rg(traj.atom_slice(prot)) * 10             # A
# per-residue RMSF
rmsf = md.rmsf(traj, traj, 0, atom_indices=ca) * 10        # A

# ligand RMSD (protein-aligned frame)
lig_rmsd = np.array([md.rmsd(traj[f], traj[0], atom_indices=lig)[0]
                     for f in range(traj.n_frames)]) * 10

# ligand centroid displacement
lig_com = traj.xyz[:, lig].mean(1)
lig_disp = np.linalg.norm(lig_com - lig_com[0], axis=1) * 10

# protein-ligand minimum distance, minimum-image aware via the box
box = traj.unitcell_lengths[0][0] if traj.unitcell_lengths is not None else None
mind = np.zeros(traj.n_frames)
ncont = np.zeros(traj.n_frames, dtype=int)
for f in range(traj.n_frames):
    d = traj.xyz[f][lig][:, None, :] - traj.xyz[f][prot][None, :, :]
    if box:
        d -= box * np.round(d / box)                 # minimum image
    d = np.linalg.norm(d, axis=2)
    mind[f] = d.min() * 10
    ncont[f] = int((d.min(0) < 0.45).sum())          # protein atoms within 4.5 A

print(f"  CA-RMSD      : mean {ca_rmsd.mean():.2f} A, final {ca_rmsd[-1]:.2f} A, "
      f"max {ca_rmsd.max():.2f} A")
print(f"  Rg           : mean {rg.mean():.2f} A, range {rg.min():.2f}-{rg.max():.2f} A")
print(f"  RMSF         : mean {rmsf.mean():.2f} A, max {rmsf.max():.2f} A")
print(f"  ligand RMSD  : mean {lig_rmsd.mean():.2f} A, final {lig_rmsd[-1]:.2f} A")
print(f"  ligand disp  : final {lig_disp[-1]:.2f} A, max {lig_disp.max():.2f} A")
print(f"  min L-P dist : mean {mind.mean():.2f} A, range {mind.min():.2f}-"
      f"{mind.max():.2f} A")
print(f"  contacts<4.5A: mean {ncont.mean():.0f}, min {ncont.min()}, max {ncont.max()}")

# ---------------------------------------------------------------------------
# hydrogen bonds (protein-ligand), every frame
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("protein-ligand hydrogen bonds")
print("=" * 90)
hb_series = np.zeros(traj.n_frames, dtype=int)
hb_res = Counter()
try:
    hbonds = md.wernet_nilsson(traj, exclude_water=True)
    for f, arr in enumerate(hbonds):
        arr = np.asarray(arr)
        if arr.size == 0:
            continue
        arr = arr.reshape(-1, 3)
        for donor, _h, acceptor in arr:
            rd = top.atom(int(donor)).residue.name
            ra = top.atom(int(acceptor)).residue.name
            if (rd == "UNK") != (ra == "UNK"):
                hb_series[f] += 1
                other = acceptor if rd == "UNK" else donor
                hb_res[f"{top.atom(int(other)).residue.name}"
                       f"{top.atom(int(other)).residue.resSeq}"] += 1
    print(f"  frames with >=1 protein-ligand H-bond: "
          f"{int((hb_series>0).sum())}/{traj.n_frames}")
    print(f"  mean {hb_series.mean():.2f} per frame, max {hb_series.max()}")
    print(f"  top contacting residues: {hb_res.most_common(10)}")
except Exception as e:
    print(f"  H-bond analysis failed: {type(e).__name__}: {e}")

# ---------------------------------------------------------------------------
metrics = {
    "system": {
        "n_atoms_full": 23996,
        "n_atoms_analysed": int(traj.n_atoms),
        "n_frames": int(traj.n_frames),
        "ps_per_frame": PS_PER_FRAME,
        "time_ps": [float(traj.time[0]), float(traj.time[-1])],
        "box_nm": float(box) if box else None,
        "protein_residues": int(len(prot_res)),
        "ligand_atoms": int(len(lig)),
        "waters": 7385, "na": 21, "cl": 20,
    },
    "ca_rmsd_A": {"mean": float(ca_rmsd.mean()), "final": float(ca_rmsd[-1]),
                  "max": float(ca_rmsd.max())},
    "rg_A": {"mean": float(rg.mean()), "min": float(rg.min()),
             "max": float(rg.max())},
    "rmsf_A": {"mean": float(rmsf.mean()), "max": float(rmsf.max())},
    "ligand_rmsd_A": {"mean": float(lig_rmsd.mean()),
                      "final": float(lig_rmsd[-1]),
                      "max": float(lig_rmsd.max())},
    "ligand_disp_A": {"final": float(lig_disp[-1]), "max": float(lig_disp.max())},
    "min_distance_A": {"mean": float(mind.mean()), "min": float(mind.min()),
                       "max": float(mind.max())},
    "contacts_4.5A": {"mean": float(ncont.mean()), "min": int(ncont.min()),
                      "max": int(ncont.max())},
    "pl_hbonds": {"frames_with_any": int((hb_series > 0).sum()),
                  "mean": float(hb_series.mean()),
                  "max": int(hb_series.max()),
                  "top_residues": hb_res.most_common(15)},
    "series": {
        "time_ns": t_ns.tolist(), "ca_rmsd_A": ca_rmsd.tolist(),
        "rg_A": rg.tolist(), "ligand_rmsd_A": lig_rmsd.tolist(),
        "ligand_disp_A": lig_disp.tolist(), "min_distance_A": mind.tolist(),
        "contacts": ncont.tolist(), "hbonds": hb_series.tolist(),
        "ligand_extent_A": lig_ext.tolist(),
        "rmsf_A": rmsf.tolist(),
        "rmsf_chain_index": list(range(len(rmsf))),
    },
}
(OUT / "md_metrics.json").write_text(json.dumps(metrics, ensure_ascii=False, indent=1),
                                    encoding="utf-8")
print(f"\nwrote {OUT / 'md_metrics.json'}")

# save the reduced, aligned trajectory for the plotting step
np.savez_compressed(STAGE / "series.npz", **{
    k: np.asarray(v) for k, v in metrics["series"].items()
})
print(f"saved series to {STAGE / 'series.npz'}")
