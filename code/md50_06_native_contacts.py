#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_06_native_contacts.py -- the two fold-stability metrics that do not need
an external DSSP binary, plus a periodic-image quality check.

1. Native contact fraction Q(t).  The frame-0 heavy-atom contact map is taken as
   the native state (pairs closer than 4.5 A with |i-j| >= 4 in sequence);
   Q(t) is the fraction of those contacts still present.  For a folded domain Q
   should stay near 1; a collapse of Q is what unfolding looks like.

2. Intra-protein hydrogen bonds per frame (same Baker-Hubbard criterion used for
   the protein-ligand bonds) - a second, independent fold-stability monitor.

3. Periodic-image quality control.  A protein that is not made whole in a frame
   produces a spurious jump in consecutive CA-CA distances, collapsed SASA and
   bogus radii of gyration.  Such frames are counted and the SASA statistics are
   recomputed with them excluded, rather than silently averaging artefacts into
   a mean.
"""
from __future__ import annotations

import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
OUT = ROOT / "audit" / "results"
STAGE = Path(os.environ.get("TEMP", "/tmp")) / "md50stage"

import argparse  # noqa: E402
_ap = argparse.ArgumentParser()
_ap.add_argument("--run", default=str(RUN))
_ap.add_argument("--stage", default=str(STAGE))
_ap.add_argument("--equil-ns", type=float, default=20.0)
_a = _ap.parse_args()
RUN, STAGE = Path(_a.run), Path(_a.stage)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}

import mdtraj as md  # noqa: E402


def block_sem(x, n_blocks=10):
    x = np.asarray(x, dtype=float)
    n = len(x)
    size = n // n_blocks
    blocks = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"
ref = md.load(str(gro))
top0 = ref.topology
prot_all = [r for r in top0.residues if r.name in AA3]
keep = np.array([a.index for r in prot_all for a in r.atoms])
print(f"protein atoms {len(keep)} of {top0.n_atoms}")

chunks = [c for c in md.iterload(str(xtc), top=str(gro), chunk=500,
                                atom_indices=keep)]
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
top = traj.topology
prot = np.arange(traj.n_atoms)
heavy = np.array([i for i in prot if top.atom(i).element.symbol != "H"])
ca = np.array([i for i in prot if top.atom(i).name == "CA"])
time_ns = np.asarray(traj.time) / 1000.0
print(f"{traj.n_frames} frames, {traj.n_atoms} atoms, heavy {len(heavy)}, "
      f"CA {len(ca)}")

traj.image_molecules(inplace=True, anchor_molecules=[prot_all], make_whole=True)
traj.superpose(traj, 0, atom_indices=ca, ref_atom_indices=ca)
box = traj.unitcell_lengths

# ---- quality: consecutive CA-CA distances flag frames that are not whole
ca_d = np.linalg.norm(np.diff(traj.xyz[:, ca], axis=1), axis=2) * 10
frame_max = ca_d.max(axis=1)
bad = frame_max > 4.6
print(f"\nCA-CA consecutive distance: typical max {np.median(frame_max):.2f} A")
print(f"frames with a jump > 4.6 A (protein not whole or unfolded): "
      f"{int(bad.sum())}")
if bad.any():
    print(f"  at {np.round(time_ns[bad], 2)} ns")

# ---- 1. native contacts
d0 = traj.xyz[0, heavy][:, None, :] - traj.xyz[0, heavy][None, :, :]
d0 = np.linalg.norm(d0, axis=2) * 10
seq_sep = np.abs(np.subtract.outer(
    [top.atom(i).residue.index for i in heavy],
    [top.atom(i).residue.index for i in heavy]))
native = (d0 < 4.5) & (seq_sep >= 4)
iu = np.triu_indices(len(heavy), k=1)
native_pairs = np.array([(i, j) for i, j in zip(*iu) if native[i, j]])
print(f"\nnative contacts in frame 0: {len(native_pairs)} pairs")

q = np.zeros(traj.n_frames)
for f in range(traj.n_frames):
    d = traj.xyz[f, heavy[native_pairs[:, 0]]] - \
        traj.xyz[f, heavy[native_pairs[:, 1]]]
    d -= box[f] * np.round(d / box[f])
    q[f] = (np.linalg.norm(d, axis=1) * 10 < 4.5).mean()
print(f"Q(t): mean {q.mean():.3f}, sd {q.std(ddof=1):.3f}, "
      f"min {q.min():.3f}, final {q[-1]:.3f}")

# ---- 2. intra-protein hydrogen bonds
el = {i: top.atom(i).element.symbol for i in prot}
nbr = defaultdict(set)
for b in top.bonds:
    i, j = b[0].index, b[1].index
    if i in el and j in el:
        nbr[i].add(j)
        nbr[j].add(i)
dh = []
for i in prot:
    if el[i] == "H":
        for j in nbr[i]:
            if el[j] in ("N", "O"):
                dh.append((j, i))
                break
acc = [i for i in prot if el[i] in ("N", "O")]
pairs = [(d, h, a) for d, h in dh for a in acc if a != d and a != h]
D = np.array([p[0] for p in pairs])
H = np.array([p[1] for p in pairs])
A = np.array([p[2] for p in pairs])
print(f"intra-protein candidate H-bond pairs: {len(pairs)}")
hb = np.zeros(traj.n_frames, dtype=int)
for f in range(traj.n_frames):
    dD, dH, dA = traj.xyz[f, D], traj.xyz[f, H], traj.xyz[f, A]
    vHA, vHD = dA - dH, dD - dH
    dDA = np.linalg.norm(dA - dD, axis=1) * 10
    dHA = np.linalg.norm(vHA, axis=1) * 10
    cos = (vHA * vHD).sum(1) / (np.linalg.norm(vHA, axis=1)
                                * np.linalg.norm(vHD, axis=1) + 1e-12)
    ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    hb[f] = int(((dDA <= 3.5) & (dHA <= 2.5) & (ang >= 120)).sum())
print(f"intra-protein H-bonds: mean {hb.mean():.1f}, "
      f"sd {hb.std(ddof=1):.1f}, min {hb.min()}, max {hb.max()}")

# ---- 3. SASA with artefact rejection (nm^2)
sasa_all = md.shrake_rupley(traj[::5], mode="atom").sum(axis=1)   # nm^2
sf = np.arange(0, traj.n_frames, 5)
med = np.median(sasa_all)
mad = np.median(np.abs(sasa_all - med))
ok = np.abs(sasa_all - med) < 5 * max(mad, 1e-6)
print(f"\nSASA: median {med:.1f} nm2, MAD {mad:.2f}; "
      f"{int((~ok).sum())} of {len(sasa_all)} frames rejected as outliers")
if (~ok).any():
    print(f"  rejected frames at {np.round(time_ns[sf[~ok]], 2)} ns")
print(f"  SASA (kept): mean {sasa_all[ok].mean():.1f} +/- "
      f"{sasa_all[ok].std(ddof=1):.1f} nm2")

EQ = _a.equil_ns
win = time_ns >= EQ
res = {
    "q": {"mean": float(q[win].mean()), "sd": float(q[win].std(ddof=1)),
          "sem": block_sem(q[win]), "min": float(q[win].min()),
          "final": float(q[-1])},
    "hbonds": {"mean": float(hb[win].mean()),
               "sd": float(hb[win].std(ddof=1)),
               "sem": block_sem(hb[win]), "min": int(hb[win].min()),
               "max": int(hb[win].max())},
    "sasa_nm2": {"mean": float(sasa_all[ok].mean()),
                 "sd": float(sasa_all[ok].std(ddof=1)),
                 "median": float(med),
                 "n_frames_total": int(len(sasa_all)),
                 "n_rejected": int((~ok).sum())},
    "pbc_qc": {"frames_with_ca_jump": int(bad.sum()),
               "times_ns": [float(x) for x in time_ns[bad]],
               "threshold_A": 4.6},
    "window_ns": [EQ, float(time_ns[-1])],
    "n_native_pairs": int(len(native_pairs)),
}
(OUT / "md50_native_contacts.json").write_text(
    json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
np.savez_compressed(OUT / "md50_extra.npz", time_ns=time_ns, q=q, hbonds_int=hb,
                    sasa_nm2=sasa_all, sasa_frames=sf, sasa_ok=ok)
print(f"\nwrote {OUT / 'md50_native_contacts.json'}")
print(f"wrote {OUT / 'md50_extra.npz'}")
