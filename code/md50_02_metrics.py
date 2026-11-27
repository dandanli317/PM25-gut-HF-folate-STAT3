#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_02_metrics.py -- every structural quantity a publication needs, from the
50 ns GROMACS run in STAT3_GROMACS/run.

Design notes
------------
* MDTraj cannot open non-ASCII paths and this project lives under a Chinese
  directory name, so the trajectory is read from an ASCII staging copy.
* The trajectory is streamed in chunks and immediately reduced to protein +
  ligand (1,800 of 18,866 atoms); water and ions are not needed for any of the
  reported quantities and carrying them costs 1.1 GB of RAM.
* Protein-ligand hydrogen bonds are detected with the Baker-Hubbard criterion
  applied only to protein-ligand pairs.  That is exactly what `gmx hbond`
  does for a two-group selection, but restricted to cross pairs it is ~500x
  cheaper, so all 5,001 frames can be used instead of a subsample.
* Errors are reported two ways: the sample standard deviation (describes the
  spread of the observable) and a block-averaging standard error (describes how
  well the mean is determined).  Quoting only SD overstates, only SEM
  understates.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}

import mdtraj as md  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--stage", default=str(Path(os.environ.get("TEMP", "/tmp"))
                                      / "md50stage"))
ap.add_argument("--equil-ns", type=float, default=10.0,
                help="production window starts here")
ap.add_argument("--chunk", type=int, default=250)
ap.add_argument("--run", default=str(ROOT / "STAT3_GROMACS" / "run"),
                help="directory holding folic.itp and complex.top")
ap.add_argument("--tag", default="",
                help="suffix for the output files, e.g. _w20")
args = ap.parse_args()
STAGE = Path(args.stage)

for need in ("md.gro", "md.xtc"):
    if not (STAGE / need).exists():
        sys.exit(f"FATAL: {STAGE / need} missing - stage the trajectory first "
                 f"(see the ASCII-path note in the module docstring)")


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def block_sem(x: np.ndarray, n_blocks: int = 10) -> float:
    """standard error of the mean from block averages (accounts for
    correlation between frames far better than sd/sqrt(n))"""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 2 * n_blocks:
        return float("nan")
    size = n // n_blocks
    blocks = x[:size * n_blocks].reshape(n_blocks, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(n_blocks))


def stats(x: np.ndarray) -> dict:
    x = np.asarray(x, dtype=float)
    return {"mean": float(x.mean()), "sd": float(x.std(ddof=1)),
            "sem": block_sem(x), "min": float(x.min()), "max": float(x.max()),
            "final": float(x[-1])}


def parse_itp(path: Path):
    """GAFF2 ligand topology written by acpype: atomtypes, atoms, bonds"""
    types, atoms, bonds = {}, [], []
    section = None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            section = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if section == "atomtypes" and len(f) >= 6:
            # acpype writes: name  atomic_number  mass  charge  ptype  sigma eps
            types[f[0]] = {"z": int(float(f[1])), "mass": float(f[2]),
                           "sigma": float(f[5]), "epsilon": float(f[6])}
        elif section == "atoms" and len(f) >= 7:
            atoms.append({"nr": int(f[0]), "type": f[1], "name": f[4],
                          "charge": float(f[6])})
        elif section == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


# --------------------------------------------------------------------------
# 1. load, reduce, make whole
# --------------------------------------------------------------------------
print("=" * 84)
print("1. loading (streamed, reduced to protein + ligand)")
print("=" * 84)
gro = STAGE / "md.gro"
xtc = STAGE / "md.xtc"
ref = md.load(str(gro))                    # full system, one frame
top_full = ref.topology
prot_res = [r for r in top_full.residues if r.name in AA3]
lig_res = [r for r in top_full.residues
           if r.name not in AA3 and r.name not in WATER and
           r.name not in IONS]
if len(prot_res) != 109 or len(lig_res) != 1:
    sys.exit(f"FATAL: expected 109 protein residues and 1 ligand, got "
             f"{len(prot_res)} and {len(lig_res)}")
lig_res = lig_res[0]
LIG = lig_res.name
keep = np.array([a.index for r in prot_res for a in r.atoms] +
                [a.index for a in lig_res.atoms])
print(f"  protein residues {len(prot_res)}, ligand {LIG} "
      f"({lig_res.n_atoms} atoms), keeping {len(keep)} of {top_full.n_atoms} "
      f"atoms")
n_water = sum(1 for r in top_full.residues if r.name in WATER)
n_na = sum(1 for r in top_full.residues if r.name == "NA")
n_cl = sum(1 for r in top_full.residues if r.name == "CL")
print(f"  solvent: {n_water} waters, {n_na} Na+, {n_cl} Cl-, "
      f"{top_full.n_atoms} atoms in total")

chunks = []
for chunk in md.iterload(str(xtc), top=str(gro), chunk=args.chunk,
                         atom_indices=keep):
    chunks.append(chunk)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
print(f"  {traj.n_frames} frames x {traj.n_atoms} atoms")

top = traj.topology
prot = np.array([a.index for r in top.residues if r.name in AA3 for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == LIG for a in r.atoms])
ca = np.array([a.index for r in top.residues if r.name in AA3
               for a in r.atoms if a.name == "CA"])
prot_heavy = np.array([i for i in prot if top.atom(i).element.symbol != "H"])
lig_heavy = np.array([i for i in lig if top.atom(i).element.symbol != "H"])
print(f"  protein atoms {len(prot)} (heavy {len(prot_heavy)}), C-alpha "
      f"{len(ca)}, ligand atoms {len(lig)} (heavy {len(lig_heavy)})")

res_index = {}          # protein residue -> position in the RMSF/contact arrays
res_list = []
for r in top.residues:
    if r.name in AA3:
        res_index[r] = len(res_list)
        res_list.append(r)
res_labels = [f"{r.name}{r.resSeq}" for r in res_list]

time_ps = np.asarray(traj.time, dtype=float)
time_ns = time_ps / 1000.0
dt_ps = float(np.median(np.diff(time_ps)))
print(f"  time {time_ns[0]:.2f} - {time_ns[-1]:.2f} ns, {dt_ps} ps/frame")

print("\n  periodic images / superposition")
try:
    traj.image_molecules(inplace=True,
                         anchor_molecules=[[r for r in top.residues
                                            if r.name in AA3]],
                         make_whole=True)
    print("    image_molecules ok")
except Exception as exc:
    print(f"    image_molecules failed ({type(exc).__name__}); using the "
          f"minimum-image convention for distances")
box = traj.unitcell_lengths

traj.superpose(traj, 0, atom_indices=ca, ref_atom_indices=ca)
print("    superposed on C-alpha, frame 0 as reference")


# --------------------------------------------------------------------------
# 2. ligand inventory + identity
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print("2. ligand identity")
print("=" * 84)
RUN = Path(args.run)
types, itp_atoms, itp_bonds = parse_itp(RUN / "folic.itp")
print(f"  folic.itp: {len(itp_atoms)} atoms, {len(itp_bonds)} bonds, "
      f"{len(types)} atom types")
z_itp = [types[a["type"]]["z"] for a in itp_atoms]
z_traj = [top.atom(i).element.atomic_number for i in lig]
order_ok = (len(z_itp) == len(z_traj)) and all(
    a == b for a, b in zip(z_itp, z_traj))
print(f"  itp atom order matches the trajectory atom order: {order_ok}")
if not order_ok:
    print(f"    itp  Z: {z_itp[:12]}...   traj Z: {z_traj[:12]}...")

elem = Counter(top.atom(i).element.symbol for i in lig)
print(f"  elements: {dict(elem)}")
qsum = sum(a["charge"] for a in itp_atoms)
print(f"  net charge in the itp: {qsum:+.4f} e")

# chirality + identity from the connectivity in the itp
chirality = {}
try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDetermineBonds
    RDLogger.DisableLog("rdApp.*")
    elems = [top.atom(i).element.symbol for i in lig]
    m = Chem.RWMol()
    conf = Chem.Conformer(len(lig))
    for k, el in enumerate(elems):
        a = Chem.Atom(el)
        a.SetNoImplicit(True)
        m.AddAtom(a)
        x = traj.xyz[0, lig[k]] * 10.0
        conf.SetAtomPosition(k, (float(x[0]), float(x[1]), float(x[2])))
    for i, j in itp_bonds:
        m.AddBond(i - 1, j - 1, Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=int(round(qsum)),
                                        allowChargedFragments=False)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                        useLegacyImplementation=False)
    key = Chem.InchiToInchiKey(Chem.MolToInchi(mol))
    chirality = {"chiral_centres": centres, "inchikey": key,
                 "smiles": Chem.MolToSmiles(mol)}
    ref_s = ("OVBPIULPVIDEAO-LBPRGKRZSA-N", "natural (2S)-folate")
    ref_r = ("OVBPIULPVIDEAO-GFCCVEGCSA-N", "(2R)-folate - the WRONG enantiomer")
    verdict = ("identical to the reference folic acid InChIKey"
               if key == ref_s[0] else
               ("THE NON-NATURAL ENANTIOMER" if key == ref_r[0]
                else "does not match either folate InChIKey"))
    print(f"  chiral centres  : {centres}")
    print(f"  InChIKey        : {key}")
    print(f"  verdict         : {verdict}")
    chirality["verdict"] = verdict
except Exception as exc:
    print(f"  chirality check failed: {type(exc).__name__}: {exc}")

# Make the ligand whole.  MDTraj knows the protein's bonds from its residue
# templates but not an unknown residue's, so image_molecules() cannot repair a
# ligand that straddles a box face - and if it tries, it wraps atoms
# independently and the ligand's centre of mass becomes meaningless.  The bond
# list from folic.itp is used here to walk the ligand graph and pull every atom
# back next to the neighbour it is bonded to.
_lig_bonds_local = [(i - 1, j - 1) for i, j in itp_bonds]
_adj = defaultdict(list)
for i, j in _lig_bonds_local:
    _adj[i].append(j)
    _adj[j].append(i)
_order, _seen, _stack = [], {0}, [0]
while _stack:
    k = _stack.pop()
    _order.append(k)
    for nb in _adj[k]:
        if nb not in _seen:
            _seen.add(nb)
            _stack.append(nb)
_bond_parent = {}
for k in _order:
    for nb in _adj[k]:
        if nb not in _bond_parent and nb != 0:
            _bond_parent[nb] = k
unwrapped = 0
for f in range(traj.n_frames):
    pos = traj.xyz[f, lig]
    for k in _order:
        if k in _bond_parent:
            p = _bond_parent[k]
            shift = box[f] * np.round((pos[p] - pos[k]) / box[f])
            if shift.any():
                unwrapped += 1
            pos[k] += shift
    traj.xyz[f, lig] = pos
print(f"    ligand made whole ({unwrapped} atom-image corrections over "
      f"{traj.n_frames} frames; nothing to do means it never straddled a face)")

# ligand internal geometry from the itp bonds (catches a blown-up ligand).
# NOTE: lig[k] is the global atom index of the k-th ligand atom; itp bond
# numbering is 1-based within the ligand, so it has to go through lig[].
bl = np.array([np.linalg.norm(traj.xyz[:, lig[i - 1], :]
                              - traj.xyz[:, lig[j - 1], :], axis=1)
               for i, j in itp_bonds]) * 10
bl_per_frame = bl.max(axis=0)
print(f"  ligand bond lengths over the run: {bl.min():.3f} - {bl.max():.3f} A "
      f"(sane: 0.9-1.7)")
print(f"  worst bond length in any frame : {bl_per_frame.max():.3f} A")
lig_extent = (np.linalg.norm(traj.xyz[:, lig].max(axis=1)
                             - traj.xyz[:, lig].min(axis=1), axis=1)) * 10
print(f"  ligand extent (max span)      : {lig_extent.min():.1f} - "
      f"{lig_extent.max():.1f} A")
nmin = min(r.resSeq for r in res_list)
nmax = max(r.resSeq for r in res_list)
print(f"  protein residue numbering     : {nmin}-{nmax} "
      f"(offset {nmin - 1:+d} vs the 1-109 numbering)")

# --------------------------------------------------------------------------
# 3. global metrics
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print("3. global stability metrics")
print("=" * 84)
ca_rmsd = md.rmsd(traj, traj, 0, atom_indices=ca) * 10
rg = md.compute_rg(traj.atom_slice(prot)) * 10
rmsf = md.rmsf(traj, traj, 0, atom_indices=ca) * 10

# Ligand RMSD in the protein-aligned frame.  MDTraj's md.rmsd() always
# superposes the selected atoms, which would report the ligand's *internal*
# conformational change instead of its displacement relative to the protein.
# Since the trajectory is already protein-aligned, the no-fit RMSD is simply the
# root-mean-square displacement of the ligand atoms from their frame-0 position.
def unfitted_rmsd(sel):
    d = traj.xyz[:, sel] - traj.xyz[0, sel]
    return np.sqrt((d ** 2).sum(axis=2).mean(axis=1)) * 10


lig_rmsd_all = unfitted_rmsd(lig)
lig_rmsd_heavy = unfitted_rmsd(lig_heavy)
# and, separately, the internal (self-superposed) conformational RMSD
lig_internal = md.rmsd(traj, traj, 0, atom_indices=lig_heavy) * 10
lig_xyz = traj.xyz[:, lig]
lig_com = lig_xyz.mean(axis=1)
lig_disp = np.linalg.norm(lig_com - lig_com[0], axis=1) * 10
prot_com = traj.xyz[:, prot_heavy].mean(axis=1)
com_dist = np.linalg.norm(lig_com - prot_com, axis=1) * 10

# distances and contacts (minimum-image aware)
mind = np.zeros(traj.n_frames)
ncont = np.zeros(traj.n_frames, dtype=int)
res_contact = np.zeros((traj.n_frames, len(res_list)), dtype=np.int16)
lig_near = np.zeros((traj.n_frames, len(lig_heavy)), dtype=np.int16)
prot_res_of_atom = np.array([res_index[top.atom(i).residue] for i in prot_heavy])

for f in range(traj.n_frames):
    d = traj.xyz[f, lig_heavy][:, None, :] - traj.xyz[f, prot_heavy][None, :, :]
    d -= box[f] * np.round(d / box[f])
    d = np.linalg.norm(d, axis=2) * 10
    mind[f] = d.min()
    close = d < 4.5
    ncont[f] = int(close.any(axis=0).sum())
    lig_near[f] = close.any(axis=1).astype(np.int16)
    if close.any():
        res_contact[f] = np.bincount(prot_res_of_atom[close.any(axis=0)],
                                     minlength=len(res_list))[:len(res_list)]

for name, arr in (("CA-RMSD", ca_rmsd), ("Rg", rg), ("ligand RMSD",
                                                     lig_rmsd_all),
                  ("ligand COM", lig_disp), ("min distance", mind),
                  ("contacts", ncont)):
    print(f"  {name:<14}: mean {arr.mean():8.2f}  sd {arr.std(ddof=1):7.2f}  "
          f"min {arr.min():8.2f}  max {arr.max():8.2f}")

# --------------------------------------------------------------------------
# 4. protein-ligand hydrogen bonds (Baker-Hubbard, cross pairs only)
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print("4. protein-ligand hydrogen bonds (Baker-Hubbard)")
print("=" * 84)


def donor_h_pairs(atoms, bonds):
    """(D,H) index pairs where H is covalently bonded to N or O.
    `bonds` is a sequence of (i, j) atom-index pairs."""
    el = {i: top.atom(i).element.symbol for i in atoms}
    nbr = defaultdict(set)
    for i, j in bonds:
        if i in el and j in el:
            nbr[i].add(j)
            nbr[j].add(i)
    pairs = []
    for i in atoms:
        if el[i] == "H":
            for j in nbr[i]:
                if el[j] in ("N", "O"):
                    pairs.append((j, i))
                    break
    return pairs


prot_bond_idx = [(b[0].index, b[1].index) for b in top.bonds]
lig_bond_idx = [(lig[i - 1], lig[j - 1]) for i, j in itp_bonds]

prot_dh = donor_h_pairs(prot, prot_bond_idx)
lig_dh = donor_h_pairs(lig, lig_bond_idx)
print(f"  protein donor-H pairs {len(prot_dh)}, ligand donor-H pairs "
      f"{len(lig_dh)}")

prot_acc = [i for i in prot if top.atom(i).element.symbol in ("N", "O")]
lig_acc = [i for i in lig if top.atom(i).element.symbol in ("N", "O")]
lig_acc_of = {i: k for k, i in enumerate(lig_acc)}

# cross pairs, both directions
pairs = []
for d, h in lig_dh:
    for a in prot_acc:
        pairs.append((d, h, a, "lig_donor"))
for d, h in prot_dh:
    for a in lig_acc:
        pairs.append((d, h, a, "prot_donor"))
D = np.array([p[0] for p in pairs])
H = np.array([p[1] for p in pairs])
A = np.array([p[2] for p in pairs])
print(f"  candidate cross pairs {len(pairs)}")

hb_frames = np.zeros(traj.n_frames, dtype=int)
hb_residues = Counter()
hb_pairs_count = Counter()
# one boolean per (frame, protein residue): 'this residue has at least
# one hydrogen bond to the ligand in this frame'.  Counting bonds instead
# of frames let a residue with two simultaneous bonds exceed 100%.
hb_res_frame = np.zeros((traj.n_frames, len(res_list)), dtype=bool)
for f in range(traj.n_frames):
    dD = traj.xyz[f, D]
    dH = traj.xyz[f, H]
    dA = traj.xyz[f, A]
    vDA = dA - dD
    vHA = dA - dH
    vHD = dD - dH
    dDA = np.linalg.norm(vDA, axis=1) * 10
    dHA = np.linalg.norm(vHA, axis=1) * 10
    cosang = (vHA * vHD).sum(axis=1) / (
        np.linalg.norm(vHA, axis=1) * np.linalg.norm(vHD, axis=1) + 1e-12)
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    ok = (dDA <= 3.5) & (dHA <= 2.5) & (ang >= 120.0)
    hb_frames[f] = int(ok.sum())
    # hb_residues must count FRAMES in which the residue has at least one bond,
    # not bonds: a residue making two simultaneous hydrogen bonds would
    # otherwise be counted twice and its "occupancy" could exceed 100%.
    seen_res = set()
    for k in np.nonzero(ok)[0]:
        prot_atom = A[k] if pairs[k][3] == "lig_donor" else D[k]
        lbl = res_labels[res_index[top.atom(int(prot_atom)).residue]]
        if lbl not in seen_res:
            hb_residues[lbl] += 1
            hb_res_frame[f, res_index[top.atom(int(prot_atom)).residue]] = True
            seen_res.add(lbl)
        hb_pairs_count[(top.atom(int(prot_atom)).residue.name +
                        str(top.atom(int(prot_atom)).residue.resSeq),
                        top.atom(int(H[k])).name +
                        top.atom(int(D[k])).name)] += 1

print(f"  frames with >=1 P-L H-bond: {int((hb_frames > 0).sum())}/"
      f"{traj.n_frames} ({100*(hb_frames > 0).mean():.1f}%)")
print(f"  mean {hb_frames.mean():.2f}, max {hb_frames.max()}")
print(f"  top residues: {hb_residues.most_common(10)}")

# --------------------------------------------------------------------------
# 5. SASA (every 5th frame - Shrake-Rupley is expensive)
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print("5. solvent accessible surface area (every 5th frame)")
print("=" * 84)
stride = 5
sasa_frames = np.arange(0, traj.n_frames, stride)
# Shrake-Rupley assumes a contiguous molecule, so a frame whose periodic image
# repair failed reports a wildly wrong area.  Reject such frames with a
# median-absolute-deviation filter (same rule as md50_06) instead of averaging
# them in; the kept value is then independent of how the imaging happened to
# fall.  Units: MDTraj already returns nm^2.
sasa = md.shrake_rupley(traj.atom_slice(prot)[sasa_frames],
                        mode="atom").sum(axis=1)
med = float(np.median(sasa))
mad = float(np.median(np.abs(sasa - med)))
sasa_ok = np.abs(sasa - med) < 5.0 * max(mad, 1e-6)
print(f"  SASA: {len(sasa_frames)} frames, {int((~sasa_ok).sum())} rejected "
      f"as periodic-image outliers")
print(f"  SASA (kept): mean {sasa[sasa_ok].mean():.1f} nm2, sd "
      f"{sasa[sasa_ok].std(ddof=1):.1f}, range "
      f"{sasa[sasa_ok].min():.1f}-{sasa[sasa_ok].max():.1f} nm2")

# --------------------------------------------------------------------------
# 6. PCA on C-alpha
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print("6. principal component analysis (C-alpha)")
print("=" * 84)
X = traj.xyz[:, ca, :].reshape(traj.n_frames, -1).astype(np.float64)
X -= X.mean(axis=0)
cov = np.cov(X, rowvar=False)
evals, evecs = np.linalg.eigh(cov)
order = np.argsort(evals)[::-1]
evals = evals[order]
evecs = evecs[:, order]
proj = X @ evecs[:, :10]
var = evals / evals.sum() * 100
print(f"  variance explained: PC1 {var[0]:.1f}%, PC2 {var[1]:.1f}%, "
      f"PC3 {var[2]:.1f}%, first 10 {var[:10].sum():.1f}%")
kT = 0.0083145 * 310.0
H2, xe, ye = np.histogram2d(proj[:, 0], proj[:, 1], bins=80)
P = H2 / H2.sum()
with np.errstate(divide="ignore"):
    fel = -kT * np.log(P / P.max())
fel[~np.isfinite(fel)] = np.nan

# --------------------------------------------------------------------------
# 7. production window statistics
# --------------------------------------------------------------------------
print("\n" + "=" * 84)
print(f"7. production window ({args.equil_ns:.0f}-{time_ns[-1]:.0f} ns)")
print("=" * 84)
win = time_ns >= args.equil_ns
print(f"  {int(win.sum())} of {traj.n_frames} frames")
contact_freq = (res_contact[win] > 0).mean(axis=0) * 100
mean_contacts = res_contact[win].mean(axis=0)
top_res = np.argsort(contact_freq)[::-1][:20]

print("  most persistent contacts (protein residue: %frames in contact):")
for k in top_res[:12]:
    print(f"    {res_labels[k]:<8} {contact_freq[k]:5.1f}%   "
          f"mean {mean_contacts[k]:.1f} atoms   "
          f"H-bonds {int(hb_res_frame[win, k].sum())}/{int(win.sum())}")

metrics = {
    "provenance": {
        "source": f"{os.path.relpath(os.path.abspath(RUN), ROOT).replace(os.sep, '/')} "
                  f"(GROMACS 2026.3, Windows build; staged copy {STAGE.name})",
        "force_field": ("amber99sb-ildn + ligand ff per folic.itp (51 per-atom "
                        "types; user states OpenFF Sage 2.2.1, not verifiable "
                        "from the delivered files) + TIP3P; Gasteiger charges "
                        "(verified bit-identical to RDKit)"),
        "integrator": "md, dt 2 fs, h-bonds constrained (LINCS)",
        "thermostat": "V-rescale, Protein/Non-Protein, 310 K",
        "barostat": "C-rescale, isotropic, 1 bar",
        "electrostatics": "PME, rcoulomb = rvdw = 1.0 nm, DispCorr EnerPres",
        "n_frames": int(traj.n_frames), "ps_per_frame": dt_ps,
        "span_ns": [float(time_ns[0]), float(time_ns[-1])],
        "n_atoms_total": int(top_full.n_atoms),
        "n_atoms_analysed": int(traj.n_atoms),
        "n_protein_residues": len(res_list), "ligand_resname": LIG,
        "residue_numbering": [int(nmin), int(nmax)],
        "numbering_offset_vs_1_based": int(nmin - 1),
        "n_water": int(n_water), "n_na": int(n_na), "n_cl": int(n_cl),
        "box_nm_first": [float(x) for x in box[0]],
        "box_nm_last": [float(x) for x in box[-1]],
        "equilibration_discarded_ns": args.equil_ns,
    },
    "ligand": {
        "elements": dict(elem), "net_charge_itp": round(qsum, 5),
        "n_bonds": len(itp_bonds),
        "bond_length_A": {"min": float(bl.min()), "max": float(bl.max()),
                          "worst_frame_max": float(bl_per_frame.max())},
        "extent_A": [float(lig_extent.min()), float(lig_extent.max())],
        **chirality,
    },
    "ca_rmsd_A": stats(ca_rmsd),
    "rg_A": stats(rg),
    "rmsf_A": stats(rmsf),
    "ligand_rmsd_A": stats(lig_rmsd_all),
    "ligand_rmsd_heavy_A": stats(lig_rmsd_heavy),
    "ligand_internal_rmsd_A": stats(lig_internal),
    "ligand_com_drift_A": stats(lig_disp),
    "com_distance_A": stats(com_dist),
    "min_distance_A": stats(mind),
    "contacts_4p5A": stats(ncont),
    "pl_hbonds": {"mean": float(hb_frames.mean()),
                  "sd": float(hb_frames.std(ddof=1)),
                  "max": int(hb_frames.max()),
                  "frames_with_any": int((hb_frames > 0).sum()),
                  "fraction_with_any": float((hb_frames > 0).mean()),
                  "top_residues": hb_residues.most_common(20),
                  "top_pairs": [{"residue": k[0], "donor_h": k[1],
                                 "frames": v}
                                for k, v in hb_pairs_count.most_common(15)]},
    "sasa_nm2": {**stats(sasa[sasa_ok]),
                 "n_frames_total": int(len(sasa)),
                 "n_frames_rejected": int((~sasa_ok).sum()),
                 "units_note": "nm^2; MDTraj Shrake-Rupley, MAD-filtered"},
    "window": {
        "from_ns": args.equil_ns, "to_ns": float(time_ns[-1]),
        "n_frames": int(win.sum()),
        "ca_rmsd_A": stats(ca_rmsd[win]),
        "rg_A": stats(rg[win]),
        "ligand_rmsd_A": stats(lig_rmsd_all[win]),
        "ligand_com_drift_A": stats(lig_disp[win]),
        "min_distance_A": stats(mind[win]),
        "contacts_4p5A": stats(ncont[win]),
        "pl_hbonds": {"mean": float(hb_frames[win].mean()),
                      "sd": float(hb_frames[win].std(ddof=1)),
                      "sem": block_sem(hb_frames[win]),
                      "fraction_with_any": float((hb_frames[win] > 0).mean())},
        "sasa_nm2": {**stats(sasa[sasa_ok]),
                     "n_frames_total": int(len(sasa)),
                     "n_frames_rejected": int((~sasa_ok).sum()),
                     "units_note": "nm^2; MDTraj Shrake-Rupley, MAD-filtered"},
        "contact_frequency_pct": {res_labels[k]: float(contact_freq[k])
                                  for k in np.argsort(contact_freq)[::-1]},
        "residue_labels": res_labels,
        "residue_contact_freq_pct": contact_freq.tolist(),
        "residue_mean_contacts": mean_contacts.tolist(),
        "residue_hbond_frames": [int(x) for x in hb_res_frame[win].sum(axis=0)],
    },
    "pca": {"variance_pct": var[:10].tolist(),
            "eigenvalues": evals[:10].tolist()},
    "ten_ns_blocks": {
        "ca_rmsd_A": [float(ca_rmsd[i:i + 1000].mean())
                      for i in range(0, traj.n_frames - 999, 1000)],
        "rg_A": [float(rg[i:i + 1000].mean())
                 for i in range(0, traj.n_frames - 999, 1000)],
        "ligand_rmsd_A": [float(lig_rmsd_all[i:i + 1000].mean())
                          for i in range(0, traj.n_frames - 999, 1000)],
        "contacts": [float(ncont[i:i + 1000].mean())
                     for i in range(0, traj.n_frames - 999, 1000)],
        "hbonds": [float(hb_frames[i:i + 1000].mean())
                   for i in range(0, traj.n_frames - 999, 1000)],
    },
}
(OUT / f"md50_metrics{args.tag}.json").write_text(
    json.dumps(metrics, ensure_ascii=False, indent=1), encoding="utf-8")

np.savez_compressed(
    OUT / f"md50_series{args.tag}.npz",
    time_ns=time_ns, ca_rmsd=ca_rmsd, rg=rg, rmsf=rmsf,
    lig_rmsd=lig_rmsd_all, lig_rmsd_heavy=lig_rmsd_heavy,
    lig_internal=lig_internal, lig_disp=lig_disp, com_dist=com_dist,
    mind=mind, ncont=ncont, hbonds=hb_frames,
    sasa=sasa, sasa_frames=sasa_frames, sasa_ok=sasa_ok,
    pc1=proj[:, 0], pc2=proj[:, 1], pc3=proj[:, 2],
    variance=var[:10], eigenvalues=evals[:10],
    fel=fel, fel_xe=xe, fel_ye=ye,
    res_contact=res_contact, res_labels=np.array(res_labels),
    lig_near=lig_near, lig_extent=lig_extent, lig_bond_max=bl_per_frame,
    hb_res_frame=hb_res_frame,
    box_vol=np.asarray(traj.unitcell_volumes),
)
print(f"\nwrote {OUT / f'md50_metrics{args.tag}.json'}")
print(f"wrote {OUT / f'md50_series{args.tag}.npz'}")
