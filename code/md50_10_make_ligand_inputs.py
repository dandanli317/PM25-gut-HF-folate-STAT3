#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_10_make_ligand_inputs.py -- prepare the two ligand inputs a (2S) re-run
needs, and verify both chemically.

Outputs (gromacs_50ns/structures/)
    ligand_gaff2.mol2                unchanged: (2S)-folate, neutral, 51 atoms
    ligand_gaff2_dianion.mol2        (2S)-folate dianion, 49 atoms, net -2
    ligand_gaff2_atomtypes_charges.csv      (neutral, as before)
    ligand_gaff2_dianion_charges.csv        (dianion)

Why two
    At pH 7.4 folate is a dianion - the two glutamate carboxylates are
    deprotonated - so the dianion is the physically correct species.  Every
    earlier run in this project (docking, the 5 ns OpenMM run, the 50 ns
    GROMACS run) used the neutral form, so switching also changes the
    electrostatics of the interface and breaks comparability.  Both files are
    supplied so the choice is deliberate rather than accidental.

What the charges are and are not
    AM1-BCC cannot be computed here: it needs AmberTools (antechamber + sqm),
    which is not installed on this machine.  The charges written to these
    mol2 files are RDKit Gasteiger, recomputed self-consistently for each
    protonation state, and they sum exactly to the formal charge.  They exist so
    the files are complete and usable immediately.  For a publication-grade run,
    regenerate them with AM1-BCC on the machine that has AmberTools:
        acpype -i ligand_gaff2_dianion.mol2 -b FOL -n -2 -a gaff2 -c bcc -o gmx
    (see gromacs_50ns/scripts/01b_ligand_param_ambcc.sh, which also verifies the
    result).
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
S = ROOT / "gromacs_50ns" / "structures"
OUT = ROOT / "audit" / "results"

NEUTRAL = S / "ligand_gaff2.mol2"
DIANION = S / "ligand_gaff2_dianion.mol2"

REF_NEUTRAL = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
               "C(=O)NC(=N3)N")
KEY_NEUTRAL = "OVBPIULPVIDEAO-LBPRGKRZSA-N"      # (2S)-folic acid
KEY_DIANION = "OVBPIULPVIDEAO-LBPRGKRZSA-M"      # placeholder, recomputed below


def read_mol2(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    ia = lines.index("@<TRIPOS>ATOM")
    ib = lines.index("@<TRIPOS>BOND")
    isub = lines.index("@<TRIPOS>SUBSTRUCTURE")
    atoms = [ln.split() for ln in lines[ia + 1:ib]]
    bonds = [ln.split() for ln in lines[ib + 1:isub]]
    return atoms, bonds


def build(atoms, bonds):
    """RDKit molecule with the mol2 connectivity and 3D coordinates"""
    m = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for k, a in enumerate(atoms):
        at = Chem.Atom(a[5].split(".")[0])
        at.SetNoImplicit(True)
        at.SetProp("_TriposAtomName", a[1])
        m.AddAtom(at)
        conf.SetAtomPosition(k, (float(a[2]), float(a[3]), float(a[4])))
    order = {"1": Chem.BondType.SINGLE, "2": Chem.BondType.DOUBLE,
             "3": Chem.BondType.TRIPLE, "ar": Chem.BondType.AROMATIC,
             "am": Chem.BondType.SINGLE}
    for b in bonds:
        m.AddBond(int(b[1]) - 1, int(b[2]) - 1,
                  order.get(b[3].lower(), Chem.BondType.SINGLE))
    mol = m.GetMol()
    mol.AddConformer(conf)
    return mol


print("=" * 80)
print("1. the neutral (2S) ligand handed over earlier")
print("=" * 80)
atoms_n, bonds_n = read_mol2(NEUTRAL)
mol_n = build(atoms_n, bonds_n)
Chem.SanitizeMol(mol_n)
key_n = Chem.InchiToInchiKey(Chem.MolToInchi(mol_n))
q_n = sum(float(a[8]) for a in atoms_n)
print(f"  {len(atoms_n)} atoms, {len(bonds_n)} bonds, charge {q_n:+.5f}")
print(f"  InChIKey {key_n}  -> {'natural (2S) folic acid' if key_n == KEY_NEUTRAL else 'UNEXPECTED'}")
print(f"  canonical SMILES {Chem.MolToSmiles(mol_n)}")

# ------------------------------------------------------------------ dianion
print("\n" + "=" * 80)
print("2. build the dianion by removing the two carboxyl O-H hydrogens")
print("=" * 80)
elem = [a[5].split(".")[0] for a in atoms_n]
nbr = {k: [] for k in range(len(atoms_n))}
for b in bonds_n:
    i, j = int(b[1]) - 1, int(b[2]) - 1
    nbr[i].append(j)
    nbr[j].append(i)

# the carboxyl -OH oxygens are the ones typed O.3 (hydroxyl) in the mol2
oh = [k for k, a in enumerate(atoms_n) if a[5] == "O.3"]
print(f"  hydroxyl oxygens found: {[atoms_n[k][1] for k in oh]}")
drop = []
for k in oh:
    hs = [j for j in nbr[k] if elem[j] == "H"]
    print(f"    {atoms_n[k][1]:<5} -> bonded H {[atoms_n[j][1] for j in hs]}")
    drop.extend(hs)
if len(oh) != 2 or len(drop) != 2:
    raise SystemExit(f"FATAL: expected 2 carboxyl OH groups, found {len(oh)} "
                     f"with {len(drop)} hydrogens")

keep = [k for k in range(len(atoms_n)) if k not in drop]
old2new = {old: new for new, old in enumerate(keep)}
atoms_d = [atoms_n[k] for k in keep]
bonds_d = [(old2new[int(b[1]) - 1], old2new[int(b[2]) - 1], b[3])
           for b in bonds_n
           if int(b[1]) - 1 in old2new and int(b[2]) - 1 in old2new]
print(f"  dianion: {len(atoms_d)} atoms, {len(bonds_d)} bonds")

# formal charge -1 on each of the two deprotonated oxygens
mol_d = build([a[:] for a in atoms_d],
              [["", str(i + 1), str(j + 1), o] for i, j, o in bonds_d])
for k in oh:
    idx = old2new[k]
    at = mol_d.GetAtomWithIdx(idx)
    at.SetFormalCharge(-1)
    at.SetNoImplicit(True)
Chem.SanitizeMol(mol_d)
AllChem.ComputeGasteigerCharges(mol_d)

q_d = np.array([float(mol_d.GetAtomWithIdx(k).GetDoubleProp("_GasteigerCharge"))
                for k in range(mol_d.GetNumAtoms())])
print(f"  Gasteiger charge sum: {q_d.sum():+.5f} (formal charge "
      f"{Chem.GetFormalCharge(mol_d)})")
key_d = Chem.InchiToInchiKey(Chem.MolToInchi(mol_d))
print(f"  InChIKey {key_d}")
print(f"  canonical SMILES {Chem.MolToSmiles(mol_d)}")
# cross-check against the reference dianion built from SMILES
ref = Chem.MolFromSmiles(REF_NEUTRAL)
r = Chem.RWMol(ref)
patt = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
m = r.GetSubstructMatches(patt)
for hit in m:
    o = r.GetAtomWithIdx(hit[2])
    o.SetFormalCharge(-1)
    o.SetNoImplicit(True)
    o.SetNumExplicitHs(0)
ref_d = r.GetMol()
Chem.SanitizeMol(ref_d)
key_ref_d = Chem.InchiToInchiKey(Chem.MolToInchi(ref_d))
print(f"  reference dianion InChIKey {key_ref_d}")
same = key_d == key_ref_d
print(f"  dianion matches the reference: {same}")

# --------------------------------------------------------------- write mol2
def write_mol2(path, atoms, bonds, charges, comment):
    lines = ["@<TRIPOS>MOLECULE", "FOL",
             f" {len(atoms)} {len(bonds)} 1 0 0", "SMALL", "USER_CHARGES",
             "", "@<TRIPOS>ATOM"]
    for k, a in enumerate(atoms):
        lines.append(f"{k+1:>7} {a[1]:<8} {float(a[2]):>10.4f} "
                     f"{float(a[3]):>10.4f} {float(a[4]):>10.4f} {a[5]:<6} 1 "
                     f"FOL  {charges[k]:>9.5f}")
    lines.append("@<TRIPOS>BOND")
    for k, (i, j, o) in enumerate(bonds, 1):
        lines.append(f"{k:>6} {i+1:>5} {j+1:>5} {o:>3}")
    lines += ["@<TRIPOS>SUBSTRUCTURE",
              "     1 FOL         1 TEMP     0 ****  ****    0 ROOT", ""]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    print(f"  wrote {path}")


write_mol2(DIANION, atoms_d, bonds_d, q_d,
           "folic acid dianion, (2S), Gasteiger charges")

# ------------------------------------------------------- charge/type tables
def write_csv(path, atoms, charges, label):
    rows = [f"atom_index,atom_name,syBYL_type,{label}"]
    for k, a in enumerate(atoms):
        rows.append(f"{k+1},{a[1]},{a[5]},{charges[k]:.6f}")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")
    print(f"  wrote {path}")


write_csv(S / "ligand_gaff2_dianion_charges.csv", atoms_d, q_d,
          "charge_gasteiger")

summary = {
    "neutral": {"file": str(NEUTRAL.relative_to(ROOT)),
                "n_atoms": len(atoms_n), "n_bonds": len(bonds_n),
                "charge": round(float(q_n), 5), "inchikey": key_n,
                "is_natural_2S": key_n == KEY_NEUTRAL},
    "dianion": {"file": str(DIANION.relative_to(ROOT)),
                "n_atoms": len(atoms_d), "n_bonds": len(bonds_d),
                "charge": round(float(q_d.sum()), 5),
                "formal_charge": Chem.GetFormalCharge(mol_d),
                "inchikey": key_d,
                "reference_dianion_inchikey": key_ref_d,
                "matches_reference": bool(same)},
    "charge_model": "RDKit Gasteiger, recomputed per protonation state; "
                    "AM1-BCC requires AmberTools and is not available here",
}
(OUT / "md50_ligand_inputs.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'md50_ligand_inputs.json'}")
if not same:
    raise SystemExit("FATAL: the built dianion does not match the reference")
if key_n != KEY_NEUTRAL:
    raise SystemExit("FATAL: the neutral file is not (2S)-folic acid")
print("\nboth ligand inputs verified")
