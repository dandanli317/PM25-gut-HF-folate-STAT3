#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_18_identify_run.py -- identity card for a GROMACS run directory.

Answers, from the files alone, the questions that keep causing confusion:

  * which system is this?  (atom / water / ion counts)
  * which enantiomer of the ligand does it contain?  (S = natural folate)
  * how long is the trajectory really?  (frames and ns, read from the .xtc)
  * when was it produced, and is it byte-identical to some other file?

It prints a compact card and exits 1 if the ligand is not natural (2S) folate,
so it can gate a pipeline.

usage
  python -X utf8 md50_18_identify_run.py --run <run dir> [--itp folic.itp]
                                         [--compare <other md.xtc>]
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
EL = {1: "H", 6: "C", 7: "N", 8: "O"}
AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "HID",
      "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
      "TRP", "TYR", "VAL", "ACE", "NME", "NH2"}
KEY_S = "OVBPIULPVIDEAO-LBPRGKRZSA-N"
KEY_R = "OVBPIULPVIDEAO-GFCCVEGCSA-N"

ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True)
ap.add_argument("--itp", default="folic.itp")
ap.add_argument("--gro", default="md.gro")
ap.add_argument("--xtc", default="md.xtc")
ap.add_argument("--compare", default=None,
                help="another md.xtc to hash-compare against")
args = ap.parse_args()

RUN = Path(args.run)
for f in (args.gro, args.itp):
    if not (RUN / f).exists():
        sys.exit(f"FATAL: {RUN / f} not found")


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
            atoms.append({"type": f[1], "name": f[4]})
        elif section == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


def md5(path: Path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest().upper()


types, itp_atoms, itp_bonds = parse_itp(RUN / args.itp)
N = len(itp_atoms)
elems = [EL.get(types[a["type"]], "?") for a in itp_atoms]

lines = (RUN / args.gro).read_text(encoding="utf-8", errors="replace").splitlines()
natoms = int(lines[1].strip())
body = lines[2:2 + natoms]
box = lines[2 + natoms]
xyz = np.array([[float(ln[20:28]), float(ln[28:36]), float(ln[36:44])]
                for ln in body])

resnames = [ln[5:10].strip() for ln in body]
prot = [i for i, r in enumerate(resnames) if r in AA]
lig = [i for i, r in enumerate(resnames) if r == "FOL"]
sol = [i for i, r in enumerate(resnames) if r in ("SOL", "HOH")]
na = sum(1 for r in resnames if r == "NA")
cl = sum(1 for r in resnames if r == "CL")

print("=" * 78)
print(f"RUN IDENTITY: {RUN}")
print("=" * 78)
print(f"  {args.gro}: {natoms} atoms, box {box.split()[:3]}")
print(f"  composition: protein {len(prot)}, ligand {len(lig)}, "
      f"water {len(sol)//3} molecules, Na+ {na}, Cl- {cl}")

# system fingerprint against the two known builds
if natoms == 18866 and len(sol) // 3 == 5677:
    print("  -> matches the ORIGINAL build (solv_ions.gro: 18,866 atoms, "
          "5,677 waters)")
elif natoms == 18842 and len(sol) // 3 == 5669:
    print("  -> matches the (2S) REBUILD (start_2S.gro: 18,842 atoms, "
          "5,669 waters)")
else:
    print("  -> does not match either known build")

# ---------------------------------------------------------------- chirality
from rdkit import Chem, RDLogger                             # noqa: E402
from rdkit.Chem import AllChem, rdDetermineBonds              # noqa: E402

RDLogger.DisableLog("rdApp.*")
if len(lig) != N:
    sys.exit(f"FATAL: {len(lig)} FOL atoms but the itp has {N}")

L = xyz[lig]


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


def triple(mol):
    hits = mol.GetSubstructMatches(
        Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C"))
    if not hits:
        return None
    ca = hits[0][0]
    nbrs = list(mol.GetAtomWithIdx(ca).GetNeighbors())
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
bl = np.array([np.linalg.norm(L[i - 1] - L[j - 1])
               for i, j in itp_bonds]) * 10
Dm = np.linalg.norm(L[:, None, :] - L[None, :, :], axis=2) * 10
np.fill_diagonal(Dm, np.inf)
ok = True
print(f"  ligand: {N} atoms, bonds {bl.min():.3f}-{bl.max():.3f} A, "
      f"closest pair {Dm.min():.3f} A")
if bl.max() > 1.8 or Dm.min() < 0.9:
    print("  FAIL: the ligand is not a chemically valid molecule")
    ok = False
print(f"  chiral centres: {cc}")
print(f"  InChIKey: {key}")
print(f"  triple product {sgn:+.4f} vs reference (2S) {ref_sign:+.4f} "
      f"-> ratio {sgn/ref_sign:+.2f}")
if key == KEY_S:
    print("  ENANTIOMER: S = NATURAL (2S)-folic acid")
elif key == KEY_R:
    print("  ENANTIOMER: R = NON-NATURAL (2R)-folic acid  <-- not folate")
    ok = False
else:
    print("  ENANTIOMER: not folic acid at all")
    ok = False

# ---------------------------------------------------------------- trajectory
xtc = RUN / args.xtc
if xtc.exists():
    import datetime
    mt = datetime.datetime.fromtimestamp(xtc.stat().st_mtime)
    print(f"\n  {args.xtc}: {xtc.stat().st_size/1e6:.1f} MB, mtime {mt}")
    print(f"    MD5 {md5(xtc)}")
    mdps = RUN / "md.mdp"
    if mdps.exists():
        for ln in mdps.read_text(encoding="utf-8", errors="replace").splitlines():
            s = ln.split(";")[0].strip()
            if s.startswith(("nsteps", "dt", "nstxout-compressed")):
                print(f"    md.mdp: {s}")
    try:
        import mdtraj as md
        chunks = list(md.iterload(str(xtc), top=str(RUN / args.gro), chunk=2000))
        tr = md.join(chunks) if len(chunks) > 1 else chunks[0]
        print(f"    trajectory: {tr.n_frames} frames, "
              f"{tr.time[0]/1000:.2f}-{tr.time[-1]/1000:.2f} ns")
    except Exception as exc:
        print(f"    (frame count needs a full read: mdtraj said "
              f"{type(exc).__name__}; run md50_01_inspect.py on an ASCII path)")
if args.compare:
    c = Path(args.compare)
    if c.exists():
        a, b = md5(xtc), md5(c)
        print(f"\n  vs {c}:")
        print(f"    {a}")
        print(f"    {b}")
        print(f"    identical: {a == b}")

print()
print("PASS" if ok else "NOT USABLE AS FOLATE")
sys.exit(0 if ok else 1)
