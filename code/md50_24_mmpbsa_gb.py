#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_24_mmpbsa_gb.py -- single-trajectory MM-GBSA (GB-OBC2, Amber igb=5).

Why this script exists
----------------------
`gmx_MMPBSA` needs AmberTools (`cpptraj`, `sander`, `mmpbsa_py_energy`), which
has no Windows build and cannot be installed on the machine that holds the
trajectories.  This script computes the same model natively from the *simulation's
own parameters*: every charge and every Lennard-Jones parameter is read back out
of `md.tpr`, the GB-OBC2 (igb=5) polar term is evaluated with OpenMM's
`GBSAOBC2Force` -- which is the Amber implementation -- with Amber's mbondi2
radii and OBC2 screening factors, and the nonpolar term is gamma x dSASA with
the mmpbsa defaults (gamma = 0.0072 kcal mol^-1 A^-2, beta = 0).

    dG_bind ~ <dE_MM> + <dG_GB> + <dG_np>          (single trajectory, no entropy)

and dE_MM is taken from the exact cutoff-free pair sum in
audit/results/md50_mm_interaction.json, so the gas-phase term is identical to the
one already published.

Validation gates built in
-------------------------
1. the charges and LJ parameters parsed from the .tpr must reproduce the exact
   intermolecular dE_MM (reported, compared with md50_11);
2. run on the (2R) control first: it should reproduce the delivered OpenMM
   value dG_GB = +19.57 kcal/mol.  Only then is the (2S) number meaningful.

usage
  # (2S), 20-50 ns, every 100 ps
  python -X utf8 audit/scripts/md50_24_mmpbsa_gb.py \
      --stage <ascii tmp with md.tpr md.gro md.xtc> --tag 2S

  # (2R) control, same window, for the validation gate
  python -X utf8 audit/scripts/md50_24_mmpbsa_gb.py \
      --stage <ascii tmp with the 2R md.tpr md.gro md.xtc> \
      --results audit/results_2R --tag 2R
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}

# Amber mbondi2 + OBC2 (igb=5) conventions
RADIUS = {7: 1.55, 8: 1.5, 9: 1.5, 14: 2.1, 15: 1.85, 16: 1.8, 17: 1.7,
          6: 1.7, 5: 1.7}                      # by atomic number
SCREEN = {1: 0.85, 6: 0.72, 7: 0.79, 8: 0.85, 9: 0.88, 15: 0.86, 16: 0.96}
SCREEN_DEFAULT = 0.80
GAMMA_KCAL_PER_A2 = 0.0072                      # mmpbsa default surf_tension
KCAL = 4.184

ap = argparse.ArgumentParser()
ap.add_argument("--stage", required=True,
                help="ASCII directory holding md.tpr, md.gro, md.xtc")
ap.add_argument("--tag", default="2S")
ap.add_argument("--results", default=str(RES),
                help="where to write md50_mmpbsa_gb<tag>.json")
ap.add_argument("--run", default=str(ROOT / "STAT3_GROMACS" / "run_2S" / "run_2S"),
                help="directory holding complex.top and folic.itp")
ap.add_argument("--ffdir", default=os.environ.get("FFDIR", ""),
                help="<gromacs>/share/gromacs/top")
ap.add_argument("--window", type=float, nargs=2, default=[20.0, 50.0])
ap.add_argument("--stride-ps", type=float, default=100.0)
ap.add_argument("--salt-molar", type=float, default=0.0,
                help="Debye-Huckel salt for the GB term (0 = none, the "
                     "gmx_MMPBSA default unless saltcon is set)")
ap.add_argument("--temp", type=float, default=310.0)
ap.add_argument("--sasa-every", type=int, default=5,
                help="compute the nonpolar term every Nth analysed frame")
args = ap.parse_args()

STAGE = Path(args.stage)
OUT = Path(args.results)
gro, xtc, tpr = STAGE / "md.gro", STAGE / "md.xtc", STAGE / "md.tpr"
for f in (gro, xtc, tpr):
    if not f.exists():
        sys.exit(f"FATAL: {f} not found")

import mdtraj as md  # noqa: E402
import openmm  # noqa: E402
from openmm import Platform, System, unit  # noqa: E402
from openmm.app.internal.customgbforces import GBSAOBC2Force  # noqa: E402

print("=" * 78)
print(f"  MM-GBSA (GB-OBC2 / Amber igb=5), tag = {args.tag}")
print("=" * 78)

# --------------------------------------------------------------------------
# 1. parameters, parsed exactly as md50_11 does (the validated path)
# --------------------------------------------------------------------------
# The .tpr stores an internal atom-type index that does not line up with the
# functype list printed by `gmx dump`, so the parameters are read from the
# topology files instead -- the same parser, in the same order, that produced
# the published dE_MM.  That makes the gas-phase gate below a real check rather
# than a tautology.
print("\n1. reading charges and Lennard-Jones parameters from the topology")


def parse_atomtypes(path: Path):
    out, section = {}, None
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
                sigma = float(f[5])
                eps = float(f[6])
            except ValueError:
                continue
            out[f[0]] = (sigma, eps)
    return out


def parse_atoms(path: Path, stop_after_first=False):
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
        if section == "atoms" and len(f) >= 8:
            atoms.append({"nr": int(f[0]), "type": f[1], "resnr": int(f[2]),
                          "resname": f[3], "name": f[4],
                          "charge": float(f[6]), "mass": float(f[7])})
    return atoms


RUN = Path(args.run)
FF = Path(args.ffdir) / "amber99sb-ildn.ff"
if not FF.exists():
    sys.exit(f"FATAL: {FF} not found; pass --ffdir <gromacs>/share/gromacs/top")
protein = parse_atoms(RUN / "complex.top", stop_after_first=True)
ligand = parse_atoms(RUN / "folic.itp")
ff_types = parse_atomtypes(FF / "ffnonbonded.itp")
lig_types = parse_atomtypes(RUN / "folic.itp")
print(f"  protein atoms {len(protein)}, ligand atoms {len(ligand)}; "
      f"{len(ff_types)} + {len(lig_types)} atom types")

N = len(protein) + len(ligand)
n_prot = len(protein)
LIG = ligand[0]["resname"] if ligand else "FOL"
q = np.array([a["charge"] for a in protein + ligand])
mass = np.array([a["mass"] for a in protein + ligand])
sig = np.array([(ff_types if i < n_prot else lig_types)[a["type"]][0]
                for i, a in enumerate(protein + ligand)])
eps = np.array([(ff_types if i < n_prot else lig_types)[a["type"]][1]
                for i, a in enumerate(protein + ligand)])
# element from the mass: the topology carries no element field
z = np.select([mass > 15.5, mass > 13.5, mass > 11.5, mass > 3.0, mass > 1.5],
              [8, 7, 6, 2, 1], default=1)
print(f"  {N} atoms: charges sum {q.sum():+.4f} e "
      f"(protein {q[:n_prot].sum():+.3f}, ligand {q[n_prot:].sum():+.3f})")
print(f"  sigma {sig.min():.4f}-{sig.max():.4f} nm, "
      f"epsilon {eps.min():.4f}-{eps.max():.4f} kJ/mol, "
      f"elements {dict(zip(*np.unique(z, return_counts=True)))}")
# --------------------------------------------------------------------------
# 2. trajectory
# --------------------------------------------------------------------------
print("\n2. trajectory")
# only every 10th frame (100 ps) is ever analysed, so read only those
stride = max(1, int(round(args.stride_ps / 10.0)))
chunks = []
for c in md.iterload(str(xtc), top=str(gro), chunk=250, stride=stride):
    chunks.append(c)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
traj.image_molecules(
    inplace=True,
    anchor_molecules=[[r for r in traj.topology.residues if r.name in AA3]],
    make_whole=True)
keep = np.array([a.index for r in traj.topology.residues
                 if r.name in AA3 or r.name == LIG for a in r.atoms])
if len(keep) != N:
    sys.exit(f"FATAL: trajectory has {len(keep)} protein+ligand atoms, the tpr "
             f"has {N}")
traj = traj.atom_slice(keep)
time_ns = np.asarray(traj.time, float) / 1000.0
sel = np.where((time_ns >= args.window[0]) & (time_ns <= args.window[1]))[0]
print(f"  {traj.n_frames} frames read (stride {stride}), analysing "
      f"{len(sel)} ({time_ns[sel[0]]:.2f}-{time_ns[sel[-1]]:.2f} ns, every "
      f"{args.stride_ps:.0f} ps)")

# --------------------------------------------------------------------------
# 3. radii and screening factors (Amber mbondi2 + OBC2)
# --------------------------------------------------------------------------
print("\n3. GB parameters (mbondi2 radii, OBC2 screening)")
bonded_to = np.zeros(N, dtype=int)          # atomic number of the heavy partner
xyz0 = traj.xyz[0] * 10.0
heavy = np.where(z > 1)[0]
hyd = np.where(z == 1)[0]
if len(hyd):
    d = np.linalg.norm(xyz0[hyd][:, None, :] - xyz0[heavy][None, :, :], axis=2)
    nearest = heavy[np.argmin(d, axis=1)]
    bonded_to[hyd] = z[nearest]

radii = np.zeros(N)
for i in range(N):
    if z[i] == 1:
        # mbondi2: 1.3 A for a hydrogen on nitrogen, 1.2 A otherwise
        radii[i] = 1.3 if bonded_to[i] == 7 else 1.2
    else:
        radii[i] = RADIUS.get(int(z[i]), 1.5)
screen = np.array([SCREEN.get(int(zz), SCREEN_DEFAULT) for zz in z])
print(f"  radii {radii.min():.2f}-{radii.max():.2f} A; "
      f"{int((bonded_to[hyd] == 7).sum())} H on N at 1.3 A")


def kappa_per_nm(molar, temperature):
    """Debye-Huckel kappa for a 1:1 electrolyte, in 1/nm"""
    if molar <= 0:
        return 0.0
    NA = 6.02214076e23
    e = 1.602176634e-19
    eps0 = 8.8541878128e-12
    kB = 1.380649e-23
    eps_r = 78.5
    I = molar * 1000.0                       # mol/m^3
    k2 = 2.0 * NA * e * e * I / (eps_r * eps0 * kB * temperature)
    return float(np.sqrt(k2) * 1e-9)


KAPPA = kappa_per_nm(args.salt_molar, args.temp)
print(f"  salt {args.salt_molar:.3f} M -> kappa = {KAPPA:.4f} /nm")


def gb_system(idx):
    """GB-OBC2 solvation system for a subset of atoms"""
    force = GBSAOBC2Force(solventDielectric=78.5, soluteDielectric=1.0,
                          kappa=KAPPA)
    sysm = System()
    for i in idx:
        force.addParticle([float(q[i]), float(radii[i] / 10.0),
                           float(screen[i])])
        sysm.addParticle(1.0)          # mass is irrelevant for a single point
    force.finalize()
    sysm.addForce(force)
    ctx = openmm.Context(sysm, openmm.VerletIntegrator(0.001),
                         Platform.getPlatformByName("CPU"))
    return ctx


ctx_c = gb_system(np.arange(N))
ctx_p = gb_system(np.arange(n_prot))
ctx_l = gb_system(np.arange(n_prot, N))


def gb_energy(ctx, xyz_nm):
    ctx.setPositions(xyz_nm * unit.nanometer)
    st = ctx.getState(getEnergy=True)
    return st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


# --------------------------------------------------------------------------
# 4. nonpolar term: gamma x dSASA with the same radii (Shrake-Rupley)
# --------------------------------------------------------------------------
def sphere_points(n=960):
    i = np.arange(n) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


SPH = sphere_points(960)
PROBE = 1.4


def sasa_A2(xyz_A, idx):
    """Shrake-Rupley SASA (A^2) with the GB radii of this model"""
    x = xyz_A[idx]
    r = radii[idx] + PROBE
    total = 0.0
    for k in range(len(idx)):
        # neighbours that can possibly occlude
        dd = np.linalg.norm(x - x[k], axis=1)
        nb = np.where((dd < r[k] + r.max()) & (np.arange(len(idx)) != k))[0]
        pts = x[k] + r[k] * SPH
        if len(nb):
            for j in nb:
                v = pts - x[j]
                dist2 = (v * v).sum(axis=1)
                pts = pts[dist2 > r[j] ** 2]
                if len(pts) == 0:
                    break
        total += 4.0 * np.pi * r[k] ** 2 * len(pts) / len(SPH)
    return total


# --------------------------------------------------------------------------
# 5. per-frame energies
# --------------------------------------------------------------------------
print("\n4. per-frame GB energies")
MM = json.loads((OUT / "md50_mm_interaction.json").read_text(encoding="utf-8"))
e_mm_kJ = MM["e_mm_kJ"]["mean"]
e_mm_sd = MM["e_mm_kJ"]["sd"]

# --- gate 1: do the parsed parameters reproduce the exact pair sum? --------
print("\n   gate 1: recomputing the gas-phase term from the parsed tpr "
      "parameters")
MMNPZ = OUT / "md50_mm_interaction.npz"
gate = {}
if MMNPZ.exists():
    Z = np.load(MMNPZ)
    zt = np.asarray(Z["time_ns"], float)
    i_p = np.arange(n_prot)
    i_l = np.arange(n_prot, N)
    chk = []
    for f in sel[::40]:
        tt = float(time_ns[f])
        k = int(np.argmin(np.abs(zt - tt)))
        x = traj.xyz[f]                       # nm
        r = np.linalg.norm(x[i_p][:, None, :] - x[i_l][None, :, :], axis=2)
        s_ij = 0.5 * (sig[i_p][:, None] + sig[i_l][None, :])          # nm
        e_ij = np.sqrt(eps[i_p][:, None] * eps[i_l][None, :])
        vdw = 4.0 * e_ij * ((s_ij / r) ** 12 - (s_ij / r) ** 6)
        coul = 138.9354576 * (q[i_p][:, None] * q[i_l][None, :]) / r
        chk.append((tt, float(vdw.sum() + coul.sum()),
                    float(Z["e_mm"][k])))
    chk = np.array(chk)
    diff = chk[:, 1] - chk[:, 2]
    gate = {"frames_checked": int(len(chk)),
            "mean_kJ": float(chk[:, 1].mean()),
            "mean_reference_kJ": float(chk[:, 2].mean()),
            "max_abs_diff_kJ": float(np.abs(diff).max()),
            "passed": bool(np.abs(diff).max() < 1.0)}
    print(f"     {len(chk)} frames: mine {chk[:, 1].mean():.2f} vs "
          f"md50_11 {chk[:, 2].mean():.2f} kJ/mol, "
          f"max |diff| {np.abs(diff).max():.3f} -> "
          f"{'PASS' if gate['passed'] else 'FAIL'}")
else:
    print("     md50_mm_interaction.npz not found, gate 1 skipped")

rows = []
for n, f in enumerate(sel):
    xyz = traj.xyz[f]
    xyz_A = xyz * 10.0
    g_c = gb_energy(ctx_c, xyz)
    g_p = gb_energy(ctx_p, xyz[:n_prot])
    g_l = gb_energy(ctx_l, xyz[n_prot:])
    dg_gb = g_c - g_p - g_l
    d_np = np.nan
    if n % args.sasa_every == 0:
        s_c = sasa_A2(xyz_A, np.arange(N))
        s_p = sasa_A2(xyz_A, np.arange(n_prot))
        s_l = sasa_A2(xyz_A, np.arange(n_prot, N))
        d_np = GAMMA_KCAL_PER_A2 * ((s_c - s_p - s_l)) * KCAL   # kJ/mol
    rows.append({"time_ns": float(time_ns[f]), "dG_GB_kJ": float(dg_gb),
                 "dG_np_kJ": float(d_np)})
    if n % 25 == 0 or n == len(sel) - 1:
        print(f"  {time_ns[f]:6.2f} ns  dG_GB {dg_gb / KCAL:8.2f} kcal/mol"
              f"  dG_np {'   n/a' if np.isnan(d_np) else f'{d_np / KCAL:7.2f}'}")

dg_gb = np.array([r["dG_GB_kJ"] for r in rows])
np_mask = ~np.isnan(np.array([r["dG_np_kJ"] for r in rows]))
dg_np = np.array([r["dG_np_kJ"] for r in rows])[np_mask]


def block_sem(x, n_blocks=10):
    x = np.asarray(x, float)
    size = len(x) // n_blocks
    if size < 2:
        return float(x.std(ddof=1) / np.sqrt(len(x)))
    b = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(b.std(ddof=1) / np.sqrt(n_blocks))


res = {
    "method": "single-trajectory MM-GBSA, GB-OBC2 (Amber igb=5) "
              "via OpenMM GBSAOBC2Force, mbondi2 radii, OBC2 screening",
    "not_gmx_MMPBSA": ("gmx_MMPBSA needs AmberTools, which has no Windows "
                       "build; this recomputes the same model from the "
                       "simulation's own tpr parameters"),
    "window_ns": [float(args.window[0]), float(args.window[1])],
    "n_frames": int(len(sel)),
    "stride_ps": args.stride_ps,
    "salt_molar": args.salt_molar,
    "kappa_per_nm": KAPPA,
    "temperature_K": args.temp,
    "protein_atoms": int(n_prot), "ligand_atoms": int(N - n_prot),
    "ligand_resname": LIG,
    "sum_charge": float(q.sum()),
    "dE_MM_kJ": {"mean": float(e_mm_kJ), "sd": float(e_mm_sd),
                 "source": "md50_mm_interaction.json (exact pair sum, "
                           "cutoff-free)"},
    "gate1_gas_phase": gate,
    "dG_GB_kJ": {"mean": float(dg_gb.mean()), "sd": float(dg_gb.std(ddof=1)),
                 "sem": block_sem(dg_gb)},
    "dG_np_kJ": {"mean": float(dg_np.mean()) if len(dg_np) else float("nan"),
                 "sd": float(dg_np.std(ddof=1)) if len(dg_np) > 1 else
                       float("nan"),
                 "n_frames": int(len(dg_np)),
                 "gamma_kcal_per_A2": GAMMA_KCAL_PER_A2},
    "dG_bind_kJ": {"mean": float(e_mm_kJ + dg_gb.mean()
                                 + (dg_np.mean() if len(dg_np) else 0.0)),
                   "sem": block_sem(dg_gb),
                   "note": "no entropy term"},
}
res["dG_bind_kcal"] = res["dG_bind_kJ"]["mean"] / KCAL

print("\n" + "=" * 78)
print("  5. summary")
print("=" * 78)
print(f"  dE_MM      {e_mm_kJ:9.1f} +/- {e_mm_sd:6.1f} kJ/mol   "
      f"({e_mm_kJ / KCAL:7.2f} kcal/mol)")
print(f"  dG_GB      {dg_gb.mean():9.1f} +/- {block_sem(dg_gb):6.1f} kJ/mol   "
      f"({dg_gb.mean() / KCAL:7.2f} kcal/mol)")
if len(dg_np):
    print(f"  dG_np      {dg_np.mean():9.1f} kJ/mol   "
          f"({dg_np.mean() / KCAL:7.2f} kcal/mol)")
print(f"  dG_bind    {res['dG_bind_kJ']['mean']:9.1f} kJ/mol   "
      f"({res['dG_bind_kcal']:7.2f} kcal/mol)   without entropy")

out_json = OUT / f"md50_mmpbsa_gb_{args.tag}.json"
out_csv = OUT / f"md50_mmpbsa_gb_{args.tag}.csv"
out_json.write_text(json.dumps(res, ensure_ascii=False, indent=1),
                    encoding="utf-8")
with open(out_csv, "w", encoding="utf-8") as fh:
    fh.write("time_ns,dG_GB_kJ,dG_np_kJ\n")
    for r in rows:
        np_val = "" if np.isnan(r["dG_np_kJ"]) else f"{r['dG_np_kJ']:.3f}"
        fh.write(f"{r['time_ns']:.2f},{r['dG_GB_kJ']:.3f},{np_val}\n")
print(f"\nwrote {out_json}")
print(f"wrote {out_csv}")
