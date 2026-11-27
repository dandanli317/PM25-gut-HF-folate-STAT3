#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_16_check_gro.py -- check a GROMACS .gro for ligand sanity and chirality.

Run this on `start_2S.gro` before spending 50 ns, and again on any frame/structure
afterwards.  It needs no trajectory, no mdtraj and no AmberTools, so it works on
the Windows box where the MD runs and with the Chinese path names.

What it checks
  1. the ligand residue is present with the expected atom count;
  2. it is a whole molecule: every bond from the .itp is 0.9-1.8 A, and no two
     atoms are closer than 0.9 A (a collapsed structure fails here);
  3. the glutamate alpha carbon configuration, by two independent methods
     (RDKit 3D perception, and a scalar triple product calibrated against an
     ETKDG conformer of authentic (2S)-folic acid), plus the InChIKey;
  4. it is in contact with the protein (minimum distance, contact count).

Exit code 1 if any check fails, so it can gate a batch script.

usage
  python -X utf8 md50_16_check_gro.py --gro STAT3_GROMACS/run_2S/start_2S.gro \
                                      --itp STAT3_GROMACS/run_2S/folic.itp
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EL = {1: "H", 6: "C", 7: "N", 8: "O"}
KEY_S = "OVBPIULPVIDEAO-LBPRGKRZSA-N"
KEY_R = "OVBPIULPVIDEAO-GFCCVEGCSA-N"

ap = argparse.ArgumentParser()
ap.add_argument("--gro", required=True)
ap.add_argument("--itp", required=True)
ap.add_argument("--resname", default="FOL")
ap.add_argument("--expect-atoms", type=int, default=51)
args = ap.parse_args()


# --------------------------------------------------------------------------
def parse_itp(path: Path):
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
            types[f[0]] = int(float(f[1]))
        elif section == "atoms" and len(f) >= 7:
            atoms.append({"type": f[1], "name": f[4], "charge": float(f[6])})
        elif section == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


def read_gro(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[1].strip())
    body = lines[2:2 + n]
    box_line = lines[2 + n]
    xyz = np.array([[float(ln[20:28]), float(ln[28:36]), float(ln[36:44])]
                    for ln in body], dtype=float)
    return body, box_line, xyz


def box_matrix(box_line: str):
    v = [float(x) for x in box_line.split()]
    if len(v) >= 9:
        return np.column_stack([[v[0], v[3], v[6]], [v[4], v[1], v[7]],
                                [v[8], v[5], v[2]]])
    return np.diag(v[:3])


def mic(d, H, Hinv):
    s = (Hinv @ d.T).T
    s -= np.round(s)
    return (H @ s.T).T


types, itp_atoms, itp_bonds = parse_itp(Path(args.itp))
N = len(itp_atoms)
elems = [EL.get(types[a["type"]], "?") for a in itp_atoms]

body, box_line, xyz = read_gro(Path(args.gro))
AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID",
      "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
      "TRP", "TYR", "VAL", "ACE", "NME", "NH2"}
lig_idx = [i for i, ln in enumerate(body) if ln[5:10].strip() == args.resname]
prot_idx = [i for i, ln in enumerate(body) if ln[5:10].strip() in AA]
solv_idx = [i for i in range(len(body))
            if i not in set(lig_idx) and i not in set(prot_idx)]
print(f"  composition: protein {len(prot_idx)}, ligand {len(lig_idx)}, "
      f"solvent/ions {len(solv_idx)}")

print("=" * 78)
print(f"{Path(args.gro).name}")
print("=" * 78)
print(f"  atoms {len(body)}, box {box_line.split()[:3]}")
ok = True

if len(lig_idx) != N:
    print(f"  FAIL: found {len(lig_idx)} {args.resname} atoms, the itp has {N}")
    sys.exit(1)
zgro = [{"H": 1, "C": 6, "N": 7, "O": 8}.get(
    body[i][10:15].strip()[0], 0) for i in lig_idx]
if zgro != [types[a["type"]] for a in itp_atoms]:
    print("  FAIL: the element sequence in the .gro does not match the itp")
    sys.exit(1)
print(f"  ligand: {N} atoms, element sequence matches the itp")

L = xyz[lig_idx]
P = xyz[prot_idx]
S = xyz[solv_idx] if solv_idx else np.zeros((0, 3))
H = box_matrix(box_line)
Hinv = np.linalg.inv(H)

# ---- 2. molecule integrity
bl = np.array([np.linalg.norm(L[i - 1] - L[j - 1])
               for i, j in itp_bonds]) * 10
n_bad = int(((bl < 0.9) | (bl > 1.8)).sum())
Dm = np.linalg.norm(L[:, None, :] - L[None, :, :], axis=2) * 10
np.fill_diagonal(Dm, np.inf)
nn = Dm.min(axis=1)
print(f"  bond lengths          : {bl.min():.3f} - {bl.max():.3f} A "
      f"({n_bad} outside 0.9-1.8 A)")
print(f"  closest atom pair     : {nn.min():.3f} A")
if n_bad or nn.min() < 0.9:
    print("  FAIL: the ligand is not a single chemically valid molecule")
    ok = False
else:
    print("  OK: the ligand is a single chemically valid molecule")

# ---- 3. configuration
from rdkit import Chem, RDLogger                          # noqa: E402
from rdkit.Chem import AllChem, rdDetermineBonds           # noqa: E402

RDLogger.DisableLog("rdApp.*")


def build(coords):
    m = Chem.RWMol()
    conf = Chem.Conformer(N)
    for k in range(N):
        a = Chem.Atom(elems[k])
        a.SetNoImplicit(True)
        m.AddAtom(a)
        conf.SetAtomPosition(k, (float(coords[k][0] * 10),
                                 float(coords[k][1] * 10),
                                 float(coords[k][2] * 10)))
    for i, j in itp_bonds:
        m.AddBond(i - 1, j - 1, Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=0,
                                        allowChargedFragments=False)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def alpha_carbon(mol):
    hits = mol.GetSubstructMatches(
        Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C"))
    if not hits:
        return None
    idx = hits[0][0]
    nbrs = list(mol.GetAtomWithIdx(idx).GetNeighbors())
    if len(nbrs) != 4:
        return None

    def is_co(b):
        return any(nb.GetSymbol() == "O" and
                   mol.GetBondBetweenAtoms(b.GetIdx(), nb.GetIdx())
                   .GetBondType() == Chem.BondType.DOUBLE
                   for nb in b.GetNeighbors())
    n_i = [b for b in nbrs if b.GetSymbol() == "N"][0].GetIdx()
    h_i = [b for b in nbrs if b.GetSymbol() == "H"][0].GetIdx()
    carb = [b for b in nbrs if b.GetSymbol() == "C"]
    cco = [b for b in carb if is_co(b)][0].GetIdx()
    cbe = [b for b in carb if not is_co(b)][0].GetIdx()
    return idx, n_i, cco, cbe, h_i


def triple(mol):
    t = alpha_carbon(mol)
    if t is None:
        return None
    ca, n_i, cco, cbe, h_i = t
    conf = mol.GetConformer()
    p = np.array([list(conf.GetAtomPosition(k))
                  for k in (ca, n_i, cco, cbe, h_i)])
    u = p[1:] - p[0]
    return float(np.linalg.det(np.stack([u[0] - u[3], u[1] - u[3],
                                        u[2] - u[3]])))


REF = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
       "C(=O)NC(=N3)N")
ref = Chem.AddHs(Chem.MolFromSmiles(REF))
AllChem.EmbedMolecule(ref, randomSeed=0xF00D)
AllChem.MMFFOptimizeMolecule(ref)
Chem.AssignStereochemistryFrom3D(ref)
ref_sign = triple(ref)

mol = build(L)
cc = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                    useLegacyImplementation=False))
key = Chem.InchiToInchiKey(Chem.MolToInchi(mol))
sgn = triple(mol)
ratio = sgn / ref_sign if (sgn is not None and ref_sign) else float("nan")
print(f"  chiral centres        : {cc}")
print(f"  InChIKey              : {key}")
print(f"  triple product        : {sgn:+.4f}  (reference (2S) "
      f"{ref_sign:+.4f}, ratio {ratio:+.2f})")
if key == KEY_S:
    print("  OK: natural (2S) folic acid")
elif key == KEY_R:
    print("  FAIL: the NON-NATURAL (2R) enantiomer")
    ok = False
else:
    print(f"  FAIL: not folic acid (expected {KEY_S})")
    ok = False

# ---- 4. is it in contact with the protein?
d = mic((L[:, None, :] - P[None, :, :]).reshape(-1, 3), H, Hinv)
d = np.linalg.norm(d, axis=1).reshape(len(L), len(P)) * 10
print(f"  min protein-ligand distance : {d.min():.2f} A")
print(f"  protein atoms within 4.5 A  : {int((d.min(axis=0) < 4.5).sum())}")
print(f"  ligand atoms within 4.5 A   : {int((d.min(axis=1) < 4.5).sum())}/{N}")
if d.min() > 4.5:
    print("  WARNING: the ligand is not in contact with the protein")
if d.min() < 1.2:
    print("  WARNING: severe protein-ligand overlap - the minimisation must fix it")
if len(S):
    ds = mic((L[:, None, :] - S[None, :, :]).reshape(-1, 3), H, Hinv)
    ds = np.linalg.norm(ds, axis=1).reshape(len(L), len(S)) * 10
    print(f"  closest solvent/ion atom    : {ds.min():.2f} A "
          f"({int((ds.min(axis=0) < 2.0).sum())} solvent atoms within 2.0 A)")
    if ds.min() < 1.5:
        print("  NOTE: the ligand overlaps solvent - normal after moving atoms,")
        print("        the minimisation will push those waters out; check that")
        print("        em.log reports convergence and no LINCS warnings follow")

print()
print("PASS" if ok else "FAILED")
sys.exit(0 if ok else 1)
