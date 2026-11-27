#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_02_probe.py -- identify the exact protein/ligand so the
GROMACS package can be built with the right pdb2gmx options.

Answers:
  * one-letter sequence of the 109-residue protein
  * residue inventory (HIS / CYS / terminals / non-standard names)
  * ligand bond list + GAFF2 atom types + AM1-BCC charges from the XML
  * whether the XML carries bond orders (it does not - we rebuild them)
"""
from __future__ import annotations

import json
import re
import shutil
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
XML = ROOT / "audit" / "md_run_fixed" / "folate_gaff2_corrected.xml"
OUT = ROOT / "audit" / "results"
STAGE = Path(tempfile.gettempdir()) / "gm_prep2"
STAGE.mkdir(parents=True, exist_ok=True)

import mdtraj as md  # noqa: E402

for n in ("final.pdb", "trajectory.dcd"):
    if not (STAGE / n).exists():
        shutil.copy2(SRC / n, STAGE / n)

traj = md.load_dcd(str(STAGE / "trajectory.dcd"), top=str(STAGE / "final.pdb"),
                   frame=0)
top = traj.topology

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "HID": "H", "HIE": "H", "HIP": "H",
}

prot = [r for r in top.residues
        if r.name in AA3 or r.name in ("ACE", "NME", "NH2")]
prot_names = Counter(r.name for r in prot)
seq = "".join(AA3.get(r.name, "X") for r in prot if r.name in AA3)

print("=" * 88)
print("1. protein")
print("=" * 88)
print(f"  residues      : {len(prot)}")
print(f"  unique names  : {sorted(prot_names)}")
print(f"  HIS variants  : {[r.name for r in prot if r.name.startswith('HI')]}")
print(f"  CYS residues  : {[f'{r.name}{r.resSeq}' for r in prot if r.name == 'CYS']}")
print(f"  first / last  : {prot[0].name}{prot[0].resSeq} / "
      f"{prot[-1].name}{prot[-1].resSeq}")
print(f"  resSeq range  : {prot[0].resSeq}-{prot[-1].resSeq}")
print("  sequence      :")
for k in range(0, len(seq), 60):
    print(f"    {k+1:>4} {seq[k:k+60]}")

# net formal charge at pH 7.4, rough (termini + side chains)
def _net_charge(s: str) -> int:
    return (s.count("R") + s.count("K") - s.count("D") - s.count("E")
            + 1)  # +1 / -1 termini roughly cancel for a free N-term/C-term pair
print(f"  approx net charge (R+K-D-E, termini cancel): {_net_charge(seq):+d}")

# ---- ligand --------------------------------------------------------------
print("\n" + "=" * 88)
print("2. ligand xml")
print("=" * 88)
tree = ET.parse(XML)
res = tree.getroot().find("Residues").find("Residue")
atoms = res.find("Atoms").findall("Atom")
bonds = res.find("Bonds").findall("Bond")
print(f"  residue name in xml : {res.get('name')}")
print(f"  atoms               : {len(atoms)}")
print(f"  bonds               : {len(bonds)}")
elem = Counter()
types = Counter()
for a in atoms:
    elem[a.get("element")] += 1
    types[a.get("type")] += 1
print(f"  elements            : {dict(elem)}")
print(f"  gaff types          : {dict(sorted(types.items()))}")
print(f"  charge sum          : "
      f"{sum(float(a.get('charge')) for a in atoms):+.4f}")

# bond element order present?
b0 = bonds[0].attrib
print(f"  bond attributes     : {sorted(b0)}")

summary = {
    "n_residues": len(prot),
    "sequence": seq,
    "residue_names": dict(prot_names),
    "his": [r.name for r in prot if r.name.startswith("HI")],
    "cys": [f"{r.name}{r.resSeq}" for r in prot if r.name == "CYS"],
    "first": f"{prot[0].name}{prot[0].resSeq}",
    "last": f"{prot[-1].name}{prot[-1].resSeq}",
    "net_formal_charge_estimate": _net_charge(seq),
    "ligand_xml_resname": res.get("name"),
    "ligand_n_atoms": len(atoms),
    "ligand_n_bonds": len(bonds),
    "ligand_elements": dict(elem),
    "ligand_gaff_types": dict(sorted(types.items())),
    "ligand_charge_sum": round(sum(float(a.get("charge")) for a in atoms), 4),
    "bond_attributes": sorted(b0),
}
(OUT / "gromacs_prep_probe.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'gromacs_prep_probe.json'}")
