#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_20_what_changes.py -- how much of the interaction actually sits on the
atoms that an enantiomeric inversion would move?

The question this answers: "the 2S re-run only flips one stereocentre - can it
really matter?"  The flip is implemented as a reflection of the CH2CH2COOH branch
plus H-alpha through the (C-alpha, N, carboxyl-C) plane, i.e. 11 of the ligand's
51 atoms move.  This script quantifies how much of the reported physics those 11
atoms carry:

  1. which ligand atoms are in the reflected set (from folic.itp connectivity);
  2. the per-ligand-atom contribution to delta-E_MM, aggregated into
     "moved" versus "unmoved";
  3. which ligand atoms accept the two dominant protein-to-ligand hydrogen bonds
     (backbone HN of ALA651 and TYR584), and whether those atoms are in the
     moved set.

If the moved atoms carry a small fraction of the energy and none of the
hydrogen bonds, the control is cosmetic.  If they carry a large fraction, the
control is decisive.
"""
from __future__ import annotations

import argparse
import json
import os
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
OUT = ROOT / "audit" / "results"
FFDIR = Path(os.environ.get("TEMP", "/tmp"))

ap = argparse.ArgumentParser()
ap.add_argument("--stage", default="")
ap.add_argument("--ffdir", default="")
ap.add_argument("--equil-ns", type=float, default=20.0)
ap.add_argument("--run", default="")
args = ap.parse_args()

if args.run:
    RUN = Path(args.run)
STAGE = Path(args.stage) if args.stage else FFDIR / "md50stage"
if not (STAGE / "md.xtc").exists():
    raise SystemExit(f"FATAL: {STAGE}/md.xtc not found; pass --stage")
FF = Path(args.ffdir) if args.ffdir else None
if FF is None:
    cand = sorted(Path(os.environ.get("TEMP", "/tmp")).glob(
        "*/gmx50/gromacs/share/gromacs/top"))
    FF = cand[-1] if cand else None
if FF is None or not (Path(FF) / "amber99sb-ildn.ff").exists():
    raise SystemExit("FATAL: force-field data not found; pass --ffdir")
FF = Path(FF)
COULOMB = 138.9354576
EL = {1: "H", 6: "C", 7: "N", 8: "O"}
AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID",
      "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
      "TRP", "TYR", "VAL"}

import mdtraj as md  # noqa: E402


def parse_atomtypes(path):
    out, sec = {}, None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sec = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if sec == "atomtypes" and len(f) >= 7:
            try:
                out[f[0]] = (float(f[5]), float(f[6]))
            except ValueError:
                pass
    return out


def parse_atoms(path):
    atoms, sec = [], None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sec = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if sec == "atoms" and len(f) >= 7:
            atoms.append({"type": f[1], "charge": float(f[6])})
    return atoms


def parse_itp(path):
    types, atoms, bonds = {}, [], []
    sec = None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sec = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if sec == "atomtypes" and len(f) >= 6:
            types[f[0]] = (int(float(f[1])), float(f[5]), float(f[6]))
        elif sec == "atoms" and len(f) >= 7:
            atoms.append({"type": f[1], "name": f[4], "charge": float(f[6])})
        elif sec == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


types_l, itp_atoms, itp_bonds = parse_itp(RUN / "folic.itp")
N = len(itp_atoms)
elems = [EL[types_l[a["type"]][0]] for a in itp_atoms]
sig_l = np.array([types_l[a["type"]][1] for a in itp_atoms])
eps_l = np.array([types_l[a["type"]][2] for a in itp_atoms])
q_l = np.array([a["charge"] for a in itp_atoms])

prot_atoms = parse_atoms(RUN / "complex.top")
ff = parse_atomtypes(FF / "amber99sb-ildn.ff" / "ffnonbonded.itp")
sig_p = np.array([ff[a["type"]][0] for a in prot_atoms])
eps_p = np.array([ff[a["type"]][1] for a in prot_atoms])
q_p = np.array([a["charge"] for a in prot_atoms])

# ---- which ligand atoms move under the enantiomeric inversion -------------
mol_adj = defaultdict(list)
for i, j in itp_bonds:
    mol_adj[i - 1].append(j - 1)
    mol_adj[j - 1].append(i - 1)


def alpha_carbon():
    """locate Ca from the bond graph and atom elements (no RDKit needed)"""
    for k in range(N):
        if elems[k] != "C" or len(mol_adj[k]) != 4:
            continue
        nb = mol_adj[k]
        el = sorted(elems[x] for x in nb)
        if el != ["C", "C", "H", "N"]:
            continue
        n_i = [x for x in nb if elems[x] == "N"][0]
        h_i = [x for x in nb if elems[x] == "H"][0]
        cs = [x for x in nb if elems[x] == "C"]
        # the carboxyl carbon is bonded to two oxygens
        def n_o(x):
            return sum(1 for y in mol_adj[x] if elems[y] == "O")
        carboxyl = [x for x in cs if n_o(x) == 2]
        if len(carboxyl) != 1:
            continue
        cbe = [x for x in cs if x != carboxyl[0]][0]
        return k, n_i, carboxyl[0], cbe, h_i
    return None


ca = alpha_carbon()
if ca is None:
    raise SystemExit("FATAL: cannot locate the glutamate alpha carbon")
ca_i, n_i, cco_i, cbe_i, ha_i = ca
seen, stack = {cbe_i}, [cbe_i]
while stack:
    k = stack.pop()
    for nb in mol_adj[k]:
        if nb == ca_i or nb in seen:
            continue
        seen.add(nb)
        stack.append(nb)
moved = sorted(seen | {ha_i})
fixed = [k for k in range(N) if k not in set(moved)]

print("=" * 78)
print("1. atoms that would move in the (2R) -> (2S) inversion")
print("=" * 78)
print(f"  alpha carbon: atom {ca_i+1} ({elems[ca_i]})")
print(f"  moved: {len(moved)} atoms -> {[f'{elems[k]}{k+1}' for k in moved]}")
print(f"  unmoved: {len(fixed)} atoms")
o_moved = [k for k in moved if elems[k] == "O"]
o_fixed = [k for k in fixed if elems[k] == "O"]
print(f"  oxygen atoms moved: {[k+1 for k in o_moved]}   "
      f"unmoved: {[k+1 for k in o_fixed]}")

# ---- trajectory ----------------------------------------------------------
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"
ref = md.load(str(gro))
keep = np.array([a.index for r in ref.topology.residues
                 if r.name in AA or r.name == "FOL" for a in r.atoms])
chunks = [c for c in md.iterload(str(xtc), top=str(gro), chunk=500,
                                atom_indices=keep, stride=5)]
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
top = traj.topology
prot = np.array([a.index for r in top.residues if r.name in AA for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == "FOL" for a in r.atoms])
ca_sel = np.array([a.index for a in top.atoms if a.name == "CA"])
time_ns = np.asarray(traj.time) / 1000.0
print(f"\n  {traj.n_frames} frames every 50 ps, {time_ns[0]:.2f}-"
      f"{time_ns[-1]:.2f} ns")
traj.image_molecules(inplace=True,
                     anchor_molecules=[[r for r in top.residues if r.name in AA]],
                     make_whole=True)
traj.superpose(traj, 0, atom_indices=ca_sel, ref_atom_indices=ca_sel)
box = traj.unitcell_lengths

sig_ij = 0.5 * (sig_l[:, None] + sig_p[None, :])
eps_ij = np.sqrt(np.outer(eps_l, eps_p))
qq = np.outer(q_l, q_p)

win = time_ns >= args.equil_ns
per_atom = np.zeros((int(win.sum()), N))
hb_lig_atom = Counter()
hb_res_atom = Counter()
acc_o = [k for k in range(N) if elems[k] in ("N", "O")]
# protein donor-H pairs
el_p = {i: top.atom(i).element.symbol for i in prot}
nbr = defaultdict(set)
for b in top.bonds:
    i, j = b[0].index, b[1].index
    if i in el_p and j in el_p:
        nbr[i].add(j)
        nbr[j].add(i)
prot_dh = []
for i in prot:
    if el_p[i] == "H":
        for j in nbr[i]:
            if el_p[j] in ("N", "O"):
                prot_dh.append((j, i))
                break
D = np.array([p[0] for p in prot_dh])
H = np.array([p[1] for p in prot_dh])
resname_of = {i: f"{top.atom(i).residue.name}{top.atom(i).residue.resSeq}"
              for i in prot}

idx = 0
for f in range(traj.n_frames):
    if not win[f]:
        continue
    L = traj.xyz[f, lig][:, None, :]
    P = traj.xyz[f, prot][None, :, :]
    d = np.linalg.norm(L - P, axis=2)
    d = np.maximum(d, 0.05)
    inv = sig_ij / d
    inv6 = inv ** 6
    pair = 4.0 * eps_ij * (inv6 * inv6 - inv6) + COULOMB * qq / d
    per_atom[idx] = pair.sum(axis=1)
    idx += 1
    # hydrogen bonds: protein donor -> ligand acceptor
    for a_i, a in enumerate(acc_o):
        dA = traj.xyz[f, lig[a]]
        dD = traj.xyz[f, D]
        dH = traj.xyz[f, H]
        vHA, vHD = dA - dH, dD - dH
        dDA = np.linalg.norm(dA - dD, axis=1) * 10
        dHA = np.linalg.norm(vHA, axis=1) * 10
        cos = (vHA * vHD).sum(1) / (np.linalg.norm(vHA, axis=1)
                                    * np.linalg.norm(vHD, axis=1) + 1e-12)
        ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
        ok = (dDA <= 3.5) & (dHA <= 2.5) & (ang >= 120)
        for k in np.nonzero(ok)[0]:
            hb_lig_atom[a] += 1
            hb_res_atom[(resname_of[D[k]], a)] += 1

mean_atom = per_atom.mean(axis=0)
tot = mean_atom.sum()
print("\n" + "=" * 78)
print(f"2. per-ligand-atom contribution to delta-E_MM ({args.equil_ns:.0f}-"
      f"{time_ns[-1]:.0f} ns)")
print("=" * 78)
print(f"  total delta-E_MM           {tot:9.1f} kJ/mol")
print(f"  carried by the {len(moved)} moved atoms  {mean_atom[moved].sum():9.1f} "
      f"kJ/mol  ({100*mean_atom[moved].sum()/tot:.1f}% of the total)")
print(f"  carried by the {len(fixed)} unmoved atoms {mean_atom[fixed].sum():9.1f} "
      f"kJ/mol  ({100*mean_atom[fixed].sum()/tot:.1f}%)")
print("\n  largest single-atom contributions:")
for k in np.argsort(mean_atom)[:8]:
    tag = "MOVED  " if k in set(moved) else ""
    print(f"    atom {k+1:>2} ({elems[k]}) {mean_atom[k]:8.2f} kJ/mol  {tag}")

print("\n" + "=" * 78)
print("3. which ligand atoms accept the dominant hydrogen bonds")
print("=" * 78)
nfr = int(win.sum())
for k, c in hb_lig_atom.most_common(8):
    tag = "MOVED" if k in set(moved) else "unmoved"
    print(f"    ligand atom {k+1:>2} ({elems[k]}): {c:5d}/{nfr} frames "
          f"({100*c/nfr:5.1f}%)   {tag}")
print("\n  per residue (protein -> ligand atom), top 10:")
for (rs, a), c in hb_res_atom.most_common(10):
    tag = "MOVED" if a in set(moved) else "unmoved"
    print(f"    {rs:<9} -> ligand atom {a+1:>2} ({elems[a]}): "
          f"{100*c/nfr:5.1f}%   {tag}")

moved_share = 100 * mean_atom[moved].sum() / tot
res = {
    "n_atoms_moved": len(moved),
    "moved_atom_indices_1based": [k + 1 for k in moved],
    "moved_atom_elements": [elems[k] for k in moved],
    "e_mm_total_kJ": float(tot),
    "e_mm_moved_kJ": float(mean_atom[moved].sum()),
    "e_mm_unmoved_kJ": float(mean_atom[fixed].sum()),
    "moved_share_pct": float(moved_share),
    "per_atom_kJ": {str(k + 1): float(mean_atom[k]) for k in range(N)},
    "hbond_ligand_atom_frames": {str(k + 1): int(v)
                                 for k, v in hb_lig_atom.items()},
    "hbond_by_residue_atom": {f"{rs}|{a+1}": int(v)
                              for (rs, a), v in hb_res_atom.items()},
    "n_frames": nfr,
    "window_ns": [args.equil_ns, float(time_ns[-1])],
}
(OUT / "md50_what_changes.json").write_text(
    json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md50_what_changes.json'}")
