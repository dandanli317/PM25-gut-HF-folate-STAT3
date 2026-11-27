#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_06_chirality.py -- which folate enantiomer did each structure use?

Folate has exactly one stereocentre (the glutamate alpha carbon).  The natural
form is (2S) = pteroyl-L-glutamate.

For every folate copy found in the project this script rebuilds the molecular
graph from whatever connectivity information the file carries (mol2 bonds, PDB
CONECT, or the GAFF2 force-field XML), perceives bond orders with RDKit,
assigns the configuration from the 3D coordinates, and additionally computes a
hand-rolled scalar-triple-product signature that is calibrated against an
ETKDG conformer of authentic (2S)-folic acid.  Two independent determinations
agreeing is the point: a wrong enantiomer claim in an audit is expensive.
"""
from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
XML = ROOT / "audit" / "md_run_fixed" / "folate_gaff2_corrected.xml"
MOL2 = ROOT / "gromacs_50ns" / "structures" / "ligand_gaff2.mol2"

REF_S = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
         "C(=O)NC(=N3)N")


# ----------------------------------------------------------------- helpers --
def build_mol(names, elements, bonds, coords):
    m = Chem.RWMol()
    conf = Chem.Conformer(len(names))
    for i, el in enumerate(elements):
        a = Chem.Atom(el)
        a.SetNoImplicit(True)
        m.AddAtom(a)
        conf.SetAtomPosition(i, (float(coords[i][0]), float(coords[i][1]),
                                 float(coords[i][2])))
    for i, j in bonds:
        m.AddBond(i, j, Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=0,
                                         allowChargedFragments=False)
    Chem.SanitizeMol(mol)
    return mol


def analyse(mol, tag):
    """return dict with CIP label, triple-product sign, and judge the enantiomer"""
    patt = Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C")
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        return {"tag": tag, "error": "no glutamate alpha carbon"}
    conf = mol.GetConformer()
    centres = dict(Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False))

    def is_carbonyl(b):
        return any(nb.GetSymbol() == "O" and
                   mol.GetBondBetweenAtoms(b.GetIdx(), nb.GetIdx())
                   .GetBondType() == Chem.BondType.DOUBLE
                   for nb in b.GetNeighbors())

    for h in hits:
        ca = mol.GetAtomWithIdx(h[0])
        nbrs = list(ca.GetNeighbors())
        if len(nbrs) != 4:
            continue
        n_at = [b for b in nbrs if b.GetSymbol() == "N"]
        h_at = [b for b in nbrs if b.GetSymbol() == "H"]
        carb = [b for b in nbrs if b.GetSymbol() == "C"]
        cco = [b for b in carb if is_carbonyl(b)]
        cbe = [b for b in carb if not is_carbonyl(b)]
        if not (n_at and h_at and cco and cbe):
            continue
        p = np.array([list(conf.GetAtomPosition(x.GetIdx()))
                      for x in (ca, n_at[0], cco[0], cbe[0], h_at[0])])
        u = p[1:] - p[0]
        sign = float(np.linalg.det(np.stack([u[0] - u[3], u[1] - u[3],
                                             u[2] - u[3]])))
        return {"tag": tag, "cip": centres.get(h[0], "?"),
                "triple_product": sign,
                "smiles": Chem.MolToSmiles(mol),
                "inchikey": Chem.InchiToInchiKey(Chem.MolToInchi(mol))}
    return {"tag": tag, "error": "alpha carbon substituents not identified"}


def pdb_atoms(path: Path, resname: str):
    names, elems, coords, serials = [], [], [], {}
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM", "HETATM")) and ln[17:20].strip() == resname:
            nm = ln[12:16].strip()
            names.append(nm)
            elems.append(ln[76:78].strip() or nm[0])
            coords.append([float(ln[30:38]), float(ln[38:46]),
                           float(ln[46:54])])
            serials[int(ln[6:11])] = len(names) - 1
    bonds, seen = [], set()
    for ln in path.read_text(encoding="utf-8").splitlines():
        if not ln.startswith("CONECT"):
            continue
        a = serials.get(int(ln[6:11]))
        if a is None:
            continue
        for k in range(11, len(ln), 5):
            c = ln[k:k + 5].strip()
            if not c:
                continue
            b = serials.get(int(c))
            if b is None or (min(a, b), max(a, b)) in seen:
                continue
            seen.add((min(a, b), max(a, b)))
            bonds.append((a, b))
    return names, elems, coords, bonds


def elem_of_gaff(t: str) -> str:
    return {"c": "C", "n": "N", "o": "O", "h": "H", "s": "S", "f": "F"}.get(
        t[0].lower(), t[0].upper())


# ------------------------------------------------------------- calibration --
print("=" * 80)
print("calibration: ETKDG conformer of authentic (2S)-folic acid")
print("=" * 78)
ref = Chem.AddHs(Chem.MolFromSmiles(REF_S))
AllChem.EmbedMolecule(ref, randomSeed=0xF00D)
AllChem.MMFFOptimizeMolecule(ref)
Chem.AssignStereochemistryFrom3D(ref)
cal = analyse(ref, "reference (2S) folic acid")
print(f"  CIP {cal['cip']}   triple product {cal['triple_product']:+.4f}")
print(f"  InChIKey {cal['inchikey']}")
REF_SIGN = cal["triple_product"]

findings = []


def judge(rec, label):
    if "error" in rec:
        print(f"  {label}: {rec['error']}")
        findings.append({"structure": label, "error": rec["error"]})
        return
    ratio = rec["triple_product"] / REF_SIGN
    enant = "S (natural L-folate)" if ratio > 0 else "R (D-folate)"
    print(f"  {label}")
    print(f"     CIP {rec['cip']}  triple {rec['triple_product']:+.4f}  "
          f"ratio {ratio:+.2f}  -> {enant}")
    print(f"     InChIKey {rec['inchikey']}")
    findings.append({"structure": label, "cip": rec["cip"],
                     "triple_product": rec["triple_product"],
                     "ratio_vs_2S": ratio, "enantiomer": enant,
                     "inchikey": rec["inchikey"]})


# ------------------------------------------------------------------- mol2 --
print("\n" + "=" * 80)
print("gromacs_50ns/structures/ligand_gaff2.mol2  (from MD/md_out frame 0)")
print("=" * 78)
lines = MOL2.read_text(encoding="utf-8").splitlines()
i_a, i_b, i_s = (lines.index("@<TRIPOS>ATOM"), lines.index("@<TRIPOS>BOND"),
                 lines.index("@<TRIPOS>SUBSTRUCTURE"))
ln_a = [ln.split() for ln in lines[i_a + 1:i_b]]
ln_b = [ln.split() for ln in lines[i_b + 1:i_s]]
mol2_mol = build_mol([a[1] for a in ln_a], [a[5].split(".")[0] for a in ln_a],
                     [(int(b[1]) - 1, int(b[2]) - 1) for b in ln_b],
                     [[float(a[2]), float(a[3]), float(a[4])] for a in ln_a])
judge(analyse(mol2_mol, "mol2"), "ligand_gaff2.mol2 (MD/md_out frame 0)")

# ------------------------------------------- delivered docking/MD product --
print("\n" + "=" * 80)
print("workspace_split/STAT3_folate_md_final.pdb  (delivered dock->MD product)")
print("=" * 78)
p = ROOT / "workspace_split" / "STAT3_folate_md_final.pdb"
if p.exists():
    names, elems, coords, bonds = pdb_atoms(p, "FOL")
    if bonds:
        print(f"  {len(names)} atoms, {len(bonds)} bonds from CONECT")
        judge(analyse(build_mol(names, elems, bonds, coords), ""),
              "STAT3_folate_md_final.pdb (CONECT)")
    else:
        # no CONECT: reuse the GAFF2 XML connectivity, which is keyed by L<n>
        tree = ET.parse(XML)
        r = tree.getroot().find("Residues").find("Residue")
        xa = r.findall("Atom")
        xb = r.findall("Bond")
        idx = {}
        for a in xa:
            nm = a.get("name")
            if nm in names:
                idx[nm] = names.index(nm)
        print(f"  no CONECT; using the XML bond list ({len(xb)} bonds), "
              f"{len(idx)} atom names matched")
        if len(idx) == len(names):
            bl = [(idx[b.get("atomName1")], idx[b.get("atomName2")])
                  for b in xb]
            judge(analyse(build_mol(names, elems, bl, coords), ""),
                  "STAT3_folate_md_final.pdb (XML connectivity)")
else:
    print("  missing")

# ------------------------------------------------- MD/md_out/final.pdb -----
print("\n" + "=" * 80)
print("MD/md_out/final.pdb  (last frame of the delivered 5 ns run)")
print("=" * 78)
p = ROOT / "MD" / "md_out" / "final.pdb"
names, elems, coords, bonds = pdb_atoms(p, "UNK")
print(f"  {len(names)} atoms, {len(bonds)} bonds from CONECT")
judge(analyse(build_mol(names, elems, bonds, coords), ""),
      "MD/md_out/final.pdb (CONECT)")

# --------------------------------------------------------------- verdict ---
print("\n" + "=" * 80)
print("verdict")
print("=" * 78)
for f in findings:
    if "enantiomer" in f:
        print(f"  {f['structure']:52s} {f['enantiomer']}")
    else:
        print(f"  {f['structure']:52s} {f['error']}")
(RES / "gromacs_prep_chirality.json").write_text(
    json.dumps({"reference_2S_triple_product": REF_SIGN,
                "findings": findings}, ensure_ascii=False, indent=1),
    encoding="utf-8")
print(f"\nwrote {RES / 'gromacs_prep_chirality.json'}")
