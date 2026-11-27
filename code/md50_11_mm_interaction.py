#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_11_mm_interaction.py -- intermolecular MM interaction energy and its
per-residue decomposition.

WHAT THIS IS
    Delta-E_MM = the van der Waals + Coulomb interaction energy between folic
    acid and the protein, averaged over the trajectory.  Because the ligand and
    the protein are separate molecules there are no bonded terms and no 1-4
    scaling between them, so this is an exact sum over intermolecular atom pairs
    using the same parameters the simulation used.

    This is the "MM" term of an MM-PBSA calculation - the part that can be
    computed from a trajectory and a topology alone.

WHAT THIS IS NOT
    It is NOT a binding free energy.  It omits
      * solvation (polar and non-polar desolvation, the largest opposing term),
      * the conformational entropy,
      * any ensemble reweighting.
    Gas-phase MM interaction energies for a charged ligand are typically
    dominated by the Coulomb term and come out far too negative; only the
    relative, per-residue picture is meaningful on its own.  For a real
    Delta-G_bind run gmx_MMPBSA (see ../gromacs_50ns/mmpbsa/) on a machine with
    AmberTools.

Conventions
    * coordinates are used as they are, without the minimum-image convention.
      That is the MM-PBSA convention: one complex, non-periodic, gas phase.
      The complex is made whole first so no atom sits in a neighbouring image.
    * combination rule 2 (AMBER): sigma_ij = (sigma_i + sigma_j)/2,
      epsilon_ij = sqrt(epsilon_i epsilon_j), and the pair energy is
      4 epsilon [(sigma/r)^12 - (sigma/r)^6].
    * no cut-off (all pairs); the contribution beyond 1.5 nm is reported so the
      truncation error is visible rather than assumed.
"""
from __future__ import annotations

import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
OUT = ROOT / "audit" / "results"
STAGE = Path(os.environ.get("TEMP", "/tmp")) / "md50stage"
STAGE_ARG = None
for i, a in enumerate(sys.argv):
    if a == "--stage" and i + 1 < len(sys.argv):
        STAGE_ARG = sys.argv[i + 1]
if STAGE_ARG:
    STAGE = Path(STAGE_ARG)
FFDIR = Path(sys.argv[sys.argv.index("--ffdir") + 1]) \
    if "--ffdir" in sys.argv else None

EQ = 20.0          # statistics window start (ns)
STRIDE = 10        # use every 10th frame = 100 ps

COULOMB = 138.9354576      # kJ mol^-1 nm e^-2  (GROMACS one4pi_eps0)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}

import mdtraj as md  # noqa: E402


# --------------------------------------------------------------------------
# topology parsing
# --------------------------------------------------------------------------
def parse_atomtypes(path: Path):
    """[atomtypes] -> {name: (sigma_nm, epsilon_kJ_mol)} for combination rule 2"""
    out = {}
    section = None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            section = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if section == "atomtypes" and len(f) >= 7:
            try:
                sigma = float(f[5]) if f[5] != "A" else None
                eps = float(f[6])
            except ValueError:
                continue
            if sigma is not None:
                out[f[0]] = (sigma, eps)
    return out


def parse_defaults(path: Path):
    """comb-rule and fudge factors from [defaults]"""
    txt = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\[\s*defaults\s*\]\s*\n\s*([^\n;]+)", txt)
    if not m:
        return None
    f = m.group(1).split()
    return {"nbfunc": f[0], "comb_rule": f[1],
            "fudgeLJ": float(f[3]) if len(f) > 3 else 1.0,
            "fudgeQQ": float(f[4]) if len(f) > 4 else 1.0}


def parse_atoms(path: Path, stop_after_first=False):
    """[atoms] -> list of dict(nr, type, resnr, resname, name, charge)"""
    atoms, section = [], None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            if stop_after_first and section == "atoms" and atoms:
                break
            section = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if section == "atoms" and len(f) >= 7:
            atoms.append({"nr": int(f[0]), "type": f[1], "resnr": int(f[2]),
                          "resname": f[3], "name": f[4],
                          "charge": float(f[6])})
    return atoms


print("=" * 80)
print("1. topology")
print("=" * 80)
if FFDIR is None:
    cand = sorted(Path(os.environ.get("TEMP", "/tmp")).glob(
        "*/gmx50/gromacs/share/gromacs/top"))
    FFDIR = cand[-1] if cand else None
if FFDIR is None or not Path(FFDIR).exists():
    sys.exit("FATAL: cannot find the GROMACS topology directory; pass --ffdir")
FF = Path(FFDIR) / "amber99sb-ildn.ff"
print(f"  force-field data: {FF}")

defaults = parse_defaults(FF / "forcefield.itp")
print(f"  [defaults] {defaults}")
if defaults and defaults["comb_rule"] not in ("2",):
    sys.exit(f"FATAL: this script assumes combination rule 2, got "
             f"{defaults['comb_rule']}")

protein = parse_atoms(RUN / "complex.top", stop_after_first=True)
ligand = parse_atoms(RUN / "folic.itp")
print(f"  protein atoms {len(protein)}, ligand atoms {len(ligand)}")
if len(protein) != 1749 or len(ligand) != 51:
    sys.exit("FATAL: expected 1749 protein and 51 ligand atoms")

ff_types = parse_atomtypes(FF / "ffnonbonded.itp")
lig_types = parse_atomtypes(RUN / "folic.itp")
print(f"  atom types: {len(ff_types)} from the force field, "
      f"{len(lig_types)} from folic.itp")

missing = sorted({a["type"] for a in protein if a["type"] not in ff_types})
if missing:
    sys.exit(f"FATAL: protein atom types without LJ parameters: {missing[:10]}")
missing = sorted({a["type"] for a in ligand if a["type"] not in lig_types})
if missing:
    sys.exit(f"FATAL: ligand atom types without LJ parameters: {missing[:10]}")

sig_p = np.array([ff_types[a["type"]][0] for a in protein])
eps_p = np.array([ff_types[a["type"]][1] for a in protein])
q_p = np.array([a["charge"] for a in protein])
sig_l = np.array([lig_types[a["type"]][0] for a in ligand])
eps_l = np.array([lig_types[a["type"]][1] for a in ligand])
q_l = np.array([a["charge"] for a in ligand])
print(f"  charge: protein {q_p.sum():+.4f} e, ligand {q_l.sum():+.4f} e")

res_names = [f"{a['resname']}{a['resnr']}" for a in protein]
res_of_atom = np.array([a["resnr"] for a in protein])
uniq_res = list(dict.fromkeys(res_names))
res_lookup = {r: k for k, r in enumerate(uniq_res)}
res_idx = np.array([res_lookup[r] for r in res_names])

# sigma_ij / epsilon_ij for every ligand-protein pair, precomputed once
sig_ij = 0.5 * (sig_l[:, None] + sig_p[None, :])
eps_ij = np.sqrt(np.outer(eps_l, eps_p))
qq = np.outer(q_l, q_p)
print(f"  pair matrices: {sig_ij.shape[0]} x {sig_ij.shape[1]} "
      f"= {sig_ij.size} pairs")

# --------------------------------------------------------------------------
# trajectory
# --------------------------------------------------------------------------
print("\n" + "=" * 80)
print("2. trajectory")
print("=" * 80)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"
for f in (gro, xtc):
    if not f.exists():
        sys.exit(f"FATAL: {f} missing (stage the trajectory; see --stage)")

ref = md.load(str(gro))
top0 = ref.topology
keep = np.array([a.index for r in top0.residues
                 if r.name in AA3 or r.name == "FOL" for a in r.atoms])
frames = md.iterload(str(xtc), top=str(gro), chunk=500, atom_indices=keep,
                     stride=STRIDE)
chunks = [c for c in frames]
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
top = traj.topology
prot_sel = np.array([a.index for r in top.residues if r.name in AA3
                     for a in r.atoms])
lig_sel = np.array([a.index for r in top.residues if r.name == "FOL"
                    for a in r.atoms])
ca = np.array([a.index for a in top.atoms if a.name == "CA"])
time_ns = np.asarray(traj.time) / 1000.0
print(f"  {traj.n_frames} frames (every {STRIDE*10} ps), "
      f"{time_ns[0]:.2f}-{time_ns[-1]:.2f} ns")
print(f"  protein {len(prot_sel)} atoms, ligand {len(lig_sel)} atoms")
if len(prot_sel) != len(protein) or len(lig_sel) != len(ligand):
    sys.exit("FATAL: topology and trajectory atom counts disagree")

traj.image_molecules(inplace=True,
                     anchor_molecules=[[r for r in top.residues
                                        if r.name in AA3]], make_whole=True)
traj.superpose(traj, 0, atom_indices=ca, ref_atom_indices=ca)
box = traj.unitcell_lengths

d_max = 0.0
e_vdw = np.zeros(traj.n_frames)
e_coul = np.zeros(traj.n_frames)
per_res_vdw = np.zeros((traj.n_frames, len(uniq_res)))
per_res_coul = np.zeros((traj.n_frames, len(uniq_res)))
far = np.zeros(traj.n_frames)

print("\n  frame  time(ns)   <E_vdw>   <E_coul>   pairs<1.5nm")
for f in range(traj.n_frames):
    L = traj.xyz[f, lig_sel][:, None, :]
    P = traj.xyz[f, prot_sel][None, :, :]
    d = np.linalg.norm(L - P, axis=2)          # nm, no minimum image
    d = np.maximum(d, 0.05)                    # guard against a degenerate pair
    inv = sig_ij / d
    inv6 = inv ** 6
    pair_vdw = 4.0 * eps_ij * (inv6 * inv6 - inv6)
    pair_coul = COULOMB * qq / d
    e_vdw[f] = pair_vdw.sum()
    e_coul[f] = pair_coul.sum()
    near = d < 1.5
    far[f] = pair_vdw[~near].sum() + pair_coul[~near].sum()
    per_res_vdw[f] = np.bincount(res_idx, weights=pair_vdw.sum(axis=0),
                                 minlength=len(uniq_res))
    per_res_coul[f] = np.bincount(res_idx, weights=pair_coul.sum(axis=0),
                                  minlength=len(uniq_res))
    if f % 50 == 0:
        print(f"  {f:5d} {time_ns[f]:9.2f} {e_vdw[f]:9.1f} {e_coul[f]:10.1f} "
              f"{int(near.sum()):10d}")

e_tot = e_vdw + e_coul
win = time_ns >= EQ
print(f"\n  statistics window: {EQ:.0f}-{time_ns[-1]:.0f} ns "
      f"({int(win.sum())} frames)")


def block_sem(x, n_blocks=10):
    n = len(x)
    size = n // n_blocks
    blocks = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


print(f"  E_vdw  {e_vdw[win].mean():10.1f} +/- {e_vdw[win].std(ddof=1):7.1f} "
      f"kJ/mol (SEM {block_sem(e_vdw[win]):.1f})")
print(f"  E_coul {e_coul[win].mean():10.1f} +/- {e_coul[win].std(ddof=1):7.1f} "
      f"kJ/mol (SEM {block_sem(e_coul[win]):.1f})")
print(f"  E_MM   {e_tot[win].mean():10.1f} +/- {e_tot[win].std(ddof=1):7.1f} "
      f"kJ/mol (SEM {block_sem(e_tot[win]):.1f})")
print(f"  contribution from pairs beyond 1.5 nm: "
      f"{far[win].mean():+.2f} kJ/mol "
      f"({100*abs(far[win].mean()/e_tot[win].mean()):.2f}% of E_MM)")

mean_vdw = per_res_vdw[win].mean(axis=0)
mean_coul = per_res_coul[win].mean(axis=0)
mean_tot = mean_vdw + mean_coul
order = np.argsort(mean_tot)
contrib = [{"residue": uniq_res[k],
            "E_vdw_kJ": round(float(mean_vdw[k]), 2),
            "E_coul_kJ": round(float(mean_coul[k]), 2),
            "E_MM_kJ": round(float(mean_tot[k]), 2),
            "residue_1_based": re.sub(
                r"\d+", lambda m: str(int(m.group()) - 579), uniq_res[k])}
           for k in order]

print("\n  strongest favourable per-residue contributions:")
for c in contrib[:12]:
    print(f"    {c['residue']:<8} ({c['residue_1_based']:<7}) "
          f"E_vdw {c['E_vdw_kJ']:8.2f}  E_coul {c['E_coul_kJ']:9.2f}  "
          f"E_MM {c['E_MM_kJ']:9.2f} kJ/mol")

summary = {
    "note": ("Delta-E_MM only: van der Waals + Coulomb between folic acid and "
             "the protein. No solvation, no entropy. This is the MM term of "
             "MM-PBSA, not a binding free energy."),
    "window_ns": [EQ, float(time_ns[-1])],
    "n_frames": int(win.sum()),
    "stride_ps": STRIDE * 10,
    "combination_rule": defaults["comb_rule"] if defaults else None,
    "e_vdw_kJ": {"mean": float(e_vdw[win].mean()),
                 "sd": float(e_vdw[win].std(ddof=1)),
                 "sem": block_sem(e_vdw[win])},
    "e_coul_kJ": {"mean": float(e_coul[win].mean()),
                  "sd": float(e_coul[win].std(ddof=1)),
                  "sem": block_sem(e_coul[win])},
    "e_mm_kJ": {"mean": float(e_tot[win].mean()),
                "sd": float(e_tot[win].std(ddof=1)),
                "sem": block_sem(e_tot[win])},
    "beyond_1p5nm_kJ": {"mean": float(far[win].mean()),
                        "sd": float(far[win].std(ddof=1))},
    "per_residue": contrib,
}
(OUT / "md50_mm_interaction.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
np.savez_compressed(OUT / "md50_mm_interaction.npz", time_ns=time_ns,
                    e_vdw=e_vdw, e_coul=e_coul, e_mm=e_tot,
                    per_res_vdw=per_res_vdw, per_res_coul=per_res_coul,
                    residues=np.array(uniq_res), far=far)
print(f"\nwrote {OUT / 'md50_mm_interaction.json'}")
print(f"wrote {OUT / 'md50_mm_interaction.npz'}")
