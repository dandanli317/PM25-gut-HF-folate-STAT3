#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_05_chemistry.py -- prove the exported ligand really is folate.

The bond orders in ligand_gaff2.mol2 were perceived from the 3D geometry plus
the CONECT connectivity of the delivered trajectory.  This script re-reads the
mol2, compares it with reference folic acid by InChI (which ignores tautomer
and resonance bookkeeping) and checks the formula / net charge.
"""
from __future__ import annotations

import json
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
MOL2 = ROOT / "gromacs_50ns" / "structures" / "ligand_gaff2.mol2"
RES = ROOT / "audit" / "results"

REF_SMILES = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
              "C(=O)NC(=N3)N")

mol = Chem.MolFromMol2Block(MOL2.read_text(encoding="utf-8"), removeHs=False,
                            sanitize=True)
if mol is None:
    raise SystemExit("FATAL: RDKit cannot parse ligand_gaff2.mol2")

ref = Chem.MolFromSmiles(REF_SMILES)

# InChI only keeps connectivity/charge/stereo, so a different but equivalent
# Kekule/tautomer assignment of the pterin ring does not fail the comparison
inchi_lig = Chem.MolToInchi(Chem.RemoveHs(mol))
inchi_ref = Chem.MolToInchi(ref)
key_lig = Chem.InchiToInchiKey(inchi_lig)
key_ref = Chem.InchiToInchiKey(inchi_ref)

print(f"mol2 formula      : {rdMolDescriptors.CalcMolFormula(mol)}")
print(f"reference formula : {rdMolDescriptors.CalcMolFormula(ref)}")
print(f"mol2 InChIKey     : {key_lig}")
print(f"reference InChIKey: {key_ref}")
print(f"InChIKey match    : {key_lig == key_ref}")
print(f"mol2 canonical SMILES : {Chem.MolToSmiles(Chem.RemoveHs(mol))}")
print(f"ref  canonical SMILES : {Chem.MolToSmiles(ref)}")
print(f"formal charge     : {Chem.GetFormalCharge(mol)}")

# every atom must carry at least one bond and a sane valence
problems = []
for a in mol.GetAtoms():
    if a.GetDegree() == 0:
        problems.append(f"unbonded atom {a.GetIdx()} ({a.GetSymbol()})")
    if a.GetTotalValence() == 0:
        problems.append(f"zero-valence atom {a.GetIdx()} ({a.GetSymbol()})")
print(f"valence problems  : {problems if problems else 'none'}")

summary = {
    "formula": rdMolDescriptors.CalcMolFormula(mol),
    "inchikey": key_lig,
    "inchikey_reference_folic_acid": key_ref,
    "match": bool(key_lig == key_ref),
    "formal_charge": Chem.GetFormalCharge(mol),
    "n_heavy_atoms": mol.GetNumHeavyAtoms(),
    "valence_problems": problems,
}
(RES / "gromacs_prep_chemistry.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")

if key_lig != key_ref:
    raise SystemExit("FATAL: the exported ligand is not folic acid")
if Chem.GetFormalCharge(mol) != 0:
    raise SystemExit("FATAL: ligand net charge is not 0")
print(f"\nOK: ligand is folic acid (neutral form) -> {RES / 'gromacs_prep_chemistry.json'}")
