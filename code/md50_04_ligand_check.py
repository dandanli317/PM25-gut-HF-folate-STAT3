#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_04_ligand_check.py -- is the ligand in this 50 ns run actually folate,
and is it the natural enantiomer?

Three independent questions, each answered from the files in STAT3_GROMACS/run:

1. Geometry.  Per-bond lengths for the ligand in the first and last frame, using
   the bond list of folic.itp.  A bond far outside 0.9-1.7 A means either a
   broken ligand or a periodic-image artefact, and either one invalidates any
   chirality claim derived from the coordinates.

2. Configuration.  Two independent determinations:
     (a) RDKit bond-order perception + AssignStereochemistryFrom3D;
     (b) a scalar triple product over the four CIP-prioritised substituents of
         the glutamate alpha carbon, calibrated against an ETKDG conformer of
         authentic (2S)-folic acid.  (b) does not use RDKit's stereo perception
         at all, so the two agreeing is meaningful.

3. Comparison with the structure this project should have used.  Superpose the
   run's protein on gromacs_50ns/structures/protein.pdb (same 109 residues),
   apply the transform to the ligand, and then compute the ligand RMSD to the
   reference pose twice: as-is, and after reflecting the ligand through its own
   centroid.  If the mirror image fits much better, the run simulated the
   enantiomer of the intended ligand in essentially the same binding pose.
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
PKG = ROOT / "gromacs_50ns" / "structures"
OUT = ROOT / "audit" / "results"
STAGE = Path(os.environ.get("TEMP", "/tmp")) / "md50stage"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}

import mdtraj as md  # noqa: E402
import argparse  # noqa: E402

_ap = argparse.ArgumentParser()
_ap.add_argument("--run", default=str(ROOT / "STAT3_GROMACS" / "run"))
_ap.add_argument("--stage", default=str(STAGE))
_ap.add_argument("--n-frames", type=int, default=0)
_args = _ap.parse_args()
RUN = Path(_args.run)
STAGE = Path(_args.stage)
if not (RUN / "folic.itp").exists():
    sys.exit(f"FATAL: {RUN}/folic.itp not found")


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
            types[f[0]] = {"z": int(float(f[1])), "mass": float(f[2])}
        elif section == "atoms" and len(f) >= 7:
            atoms.append({"type": f[1], "name": f[4], "charge": float(f[6])})
        elif section == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


types, itp_atoms, itp_bonds = parse_itp(RUN / "folic.itp")
print("=" * 80)
print("0. the ligand topology")
print("=" * 80)
print(f"  folic.itp: {len(itp_atoms)} atoms, {len(itp_bonds)} bonds")
print(f"  atom names in the itp: "
      f"{[a['name'] for a in itp_atoms][:10]} ...")
print(f"  net charge {sum(a['charge'] for a in itp_atoms):+.5f} e")

# ---------------------------------------------------------------- geometry
gro = STAGE / "md.gro"
xtc = STAGE / "md.xtc"
t0 = md.load(str(xtc), top=str(gro), frame=0)
top0 = t0.topology
keep = np.array([a.index for r in top0.residues if r.name in AA3
                 for a in r.atoms] +
                [a.index for r in top0.residues if r.name == "FOL"
                 for a in r.atoms])
prot0 = md.load(str(xtc), top=str(gro), frame=0, atom_indices=keep)
if _args.n_frames:
    nlast = _args.n_frames - 1
else:
    _inv = json.loads((OUT / 'md50_inventory.json').read_text(encoding='utf-8'))
    nlast = int(_inv['n_frames']) - 1
protL = md.load(str(xtc), top=str(gro), frame=nlast, atom_indices=keep)
top = prot0.topology
prot = np.array([a.index for r in top.residues if r.name in AA3
                 for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == "FOL"
                for a in r.atoms])
ca = np.array([a.index for a in top.atoms if a.name == "CA"])
print(f"  loaded frame 0 and frame {nlast}; protein {len(prot)}, "
      f"ligand {len(lig)}")

print("\n" + "=" * 80)
print("1. ligand geometry")
print("=" * 80)
for tag, tr in (("frame 0", prot0), ("last frame", protL)):
    d = np.array([np.linalg.norm(tr.xyz[0, lig[i - 1]] - tr.xyz[0, lig[j - 1]])
                  for i, j in itp_bonds]) * 10
    bad = [(itp_bonds[k], float(d[k])) for k in np.argsort(d)[::-1][:4]]
    print(f"  {tag:<11}: bond length {d.min():.3f} - {d.max():.3f} A")
    print(f"               longest: "
          + ", ".join(f"{a}-{b}: {v:.2f} A" for (a, b), v in bad))
    ext = np.linalg.norm(tr.xyz[0, lig].max(0) - tr.xyz[0, lig].min(0)) * 10
    print(f"               ligand extent {ext:.1f} A")

# ------------------------------------------------------------ configuration
print("\n" + "=" * 80)
print("2. configuration of the glutamate alpha carbon")
print("=" * 80)
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds  # noqa: E402

RDLogger.DisableLog("rdApp.*")
REF_S = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
         "C(=O)NC(=N3)N")


def build(tr):
    elems = [top.atom(i).element.symbol for i in lig]
    m = Chem.RWMol()
    conf = Chem.Conformer(len(lig))
    for k, el in enumerate(elems):
        a = Chem.Atom(el)
        a.SetNoImplicit(True)
        m.AddAtom(a)
        x = tr.xyz[0, lig[k]] * 10
        conf.SetAtomPosition(k, (float(x[0]), float(x[1]), float(x[2])))
    for i, j in itp_bonds:
        m.AddBond(i - 1, j - 1, Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=0,
                                        allowChargedFragments=False)
    Chem.SanitizeMol(mol)
    return mol


def triple_sign(mol):
    patt = Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C")
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        return None
    conf = mol.GetConformer()

    def is_carbonyl(b):
        return any(nb.GetSymbol() == "O" and
                   mol.GetBondBetweenAtoms(b.GetIdx(), nb.GetIdx())
                   .GetBondType() == Chem.BondType.DOUBLE
                   for nb in b.GetNeighbors())

    ca_a = mol.GetAtomWithIdx(hits[0][0])
    nbrs = list(ca_a.GetNeighbors())
    n_at = [b for b in nbrs if b.GetSymbol() == "N"][0]
    h_at = [b for b in nbrs if b.GetSymbol() == "H"][0]
    carb = [b for b in nbrs if b.GetSymbol() == "C"]
    cco = [b for b in carb if is_carbonyl(b)][0]
    cbe = [b for b in carb if not is_carbonyl(b)][0]
    p = np.array([list(conf.GetAtomPosition(x.GetIdx()))
                  for x in (ca_a, n_at, cco, cbe, h_at)])
    u = p[1:] - p[0]
    return float(np.linalg.det(np.stack([u[0] - u[3], u[1] - u[3],
                                         u[2] - u[3]])))


ref = Chem.AddHs(Chem.MolFromSmiles(REF_S))
AllChem.EmbedMolecule(ref, randomSeed=0xF00D)
AllChem.MMFFOptimizeMolecule(ref)
Chem.AssignStereochemistryFrom3D(ref)
ref_sign = triple_sign(ref)
print(f"  reference (2S)-folate built by ETKDG: triple product {ref_sign:+.4f}")

result = {}
for tag, tr in (("frame 0", prot0), ("last frame", protL)):
    mol = build(tr)
    Chem.AssignStereochemistryFrom3D(mol)
    cc = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                   useLegacyImplementation=False)
    key = Chem.InchiToInchiKey(Chem.MolToInchi(mol))
    sgn = triple_sign(mol)
    ratio = None if sgn is None else sgn / ref_sign
    verdict = ("S (natural)" if (ratio or 0) > 0 else "R (non-natural)")
    print(f"  {tag:<11}: CIP {cc}   InChIKey {key}")
    print(f"               triple product {sgn:+.4f}  ratio {ratio:+.2f}  "
          f"-> {verdict}")
    result[tag] = {"cip": cc, "inchikey": key,
                   "triple_product": sgn, "ratio": ratio,
                   "verdict": verdict}

# ------------------------------------------------- comparison with reference
print("\n" + "=" * 80)
print("3. comparison with gromacs_50ns/structures/complex.pdb")
print("=" * 80)
ref_pdb = md.load(str(PKG / "complex.pdb"))
rtop = ref_pdb.topology
r_prot = np.array([a.index for r in rtop.residues if r.name in AA3
                   for a in r.atoms])
r_lig = np.array([a.index for r in rtop.residues if r.name not in AA3
                  for a in r.atoms])
r_ca = np.array([a.index for a in rtop.atoms if a.name == "CA"])
print(f"  reference: protein {len(r_prot)} atoms, C-alpha {len(r_ca)}, "
      f"ligand {len(r_lig)} atoms, resname "
      f"{[r.name for r in rtop.residues if r.name not in AA3]}")

if len(r_ca) != len(ca):
    print("  cannot superpose: different C-alpha counts")
else:
    # Kabsch: run frame 0 CA -> reference CA
    A = prot0.xyz[0, ca].astype(np.float64)
    B = ref_pdb.xyz[0, r_ca].astype(np.float64)
    Ac, Bc = A - A.mean(0), B - B.mean(0)
    V, S, Wt = np.linalg.svd(Ac.T @ Bc)
    dsign = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1.0, 1.0, dsign])
    R = (V @ D @ Wt).T
    L = ref_pdb.xyz[0, r_lig].astype(np.float64)
    Lrun = prot0.xyz[0, lig].astype(np.float64)
    rms_ca = float(np.sqrt((((Ac @ R.T) - Bc) ** 2).sum(1).mean()) * 10)
    Lrun_t = (Lrun - A.mean(0)) @ R.T + B.mean(0)
    d_direct = np.linalg.norm(Lrun_t - L, axis=1) * 10
    centroid = Lrun_t.mean(0)
    Lmirror = 2 * centroid - Lrun_t
    d_mirror = np.linalg.norm(Lmirror - L, axis=1) * 10
    print(f"  C-alpha superposition RMSD: {rms_ca:.2f} A")
    print(f"  ligand RMSD to the reference pose, as-is : "
          f"{d_direct.mean():.2f} A (max {d_direct.max():.2f})")
    print(f"  ligand RMSD after reflecting the ligand  : "
          f"{d_mirror.mean():.2f} A (max {d_mirror.max():.2f})")
    better = "MIRROR IMAGE of the reference ligand" if \
        d_mirror.mean() < d_direct.mean() - 0.3 else \
        "same handedness as the reference ligand"
    print(f"  => the run's ligand is a {better}")
    result["pose_comparison"] = {
        "ca_rmsd_A": rms_ca,
        "ligand_rmsd_as_is_A": float(d_direct.mean()),
        "ligand_rmsd_mirrored_A": float(d_mirror.mean()),
        "conclusion": better,
    }

(OUT / "md50_ligand_check.json").write_text(
    json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md50_ligand_check.json'}")
