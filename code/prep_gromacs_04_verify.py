#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_04_verify.py -- independent re-read of the generated PDB files.

Deliberately does not reuse the builder's in-memory arrays: it parses the
written files back from disk so that a formatting mistake (column drift, bad
element, wrong serial) is caught before the files travel to another machine.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
S = ROOT / "gromacs_50ns" / "structures"
RES = ROOT / "audit" / "results"


def read_pdb(path: Path):
    prot, lig, names, resnames, chained = [], [], [], [], []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
            (prot if ln.startswith("ATOM") else lig).append(xyz)
            names.append(ln[12:16].strip())
            resnames.append(ln[17:20].strip())
            chained.append((ln[21], ln[22:26].strip()))
    return (np.array(prot), np.array(lig), names, resnames, chained)


print("=" * 78)
print("protein.pdb")
print("=" * 78)
P, L, names, rn, ch = read_pdb(S / "protein.pdb")
print(f"  protein atoms {len(P)}   HETATM {len(L)}   residues "
      f"{len(set(ch))}   chains {sorted(set(c[0] for c in ch))}")
print(f"  residue names {sorted(set(rn))}")
ca = np.array([P[i] for i, n in enumerate(names) if n == "CA"])
step = np.linalg.norm(np.diff(ca, axis=0), axis=1)
print(f"  CA count {len(ca)}   CA-CA max {step.max():.2f} A")
print(f"  z range {P[:,2].min():.2f} .. {P[:,2].max():.2f} A")

print("\n" + "=" * 78)
print("ligand.pdb / complex.pdb")
print("=" * 78)
LP, LL, lnames, lrn, lch = read_pdb(S / "ligand.pdb")
print(f"  ligand.pdb  HETATM {len(LL)}  resname {set(lrn)}  chain "
      f"{sorted(set(c[0] for c in lch))}")
CP, CL, cnames, crn, cch = read_pdb(S / "complex.pdb")
print(f"  complex.pdb protein {len(CP)}  ligand {len(CL)}")
if len(CP) != 1749 or len(CL) != 51:
    raise SystemExit("FATAL: complex.pdb atom counts are wrong")
d = np.linalg.norm(CL[:, None, :] - CP[None, :, :], axis=2)
print(f"  min protein-ligand distance {d.min():.2f} A")
print(f"  protein atoms < 2.5 A {int((d.min(0) < 2.5).sum())}"
      f"   < 3.0 A {int((d.min(0) < 3.0).sum())}"
      f"   < 4.5 A {int((d.min(0) < 4.5).sum())}")
if d.min() > 4.0:
    raise SystemExit("FATAL: ligand is not in the binding site")
if d.min() < 1.2:
    raise SystemExit("FATAL: ligand overlaps the protein")
print(f"  protein extent {np.round(CP.max(0)-CP.min(0), 1)} A")
print(f"  ligand  extent {np.round(CL.max(0)-CL.min(0), 1)} A")

# ligand internal bond check straight from ligand.pdb using CONECT
lines = (S / "ligand.pdb").read_text(encoding="utf-8").splitlines()
ser = {}
for ln in lines:
    if ln.startswith("HETATM"):
        ser[int(ln[6:11])] = len(ser)
coords = np.array([[float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
                   for ln in lines if ln.startswith("HETATM")])
bl = []
for ln in lines:
    if ln.startswith("CONECT"):
        a = int(ln[6:11])
        for k in range(11, len(ln), 5):
            c = ln[k:k + 5].strip()
            if not c:
                continue
            b = int(c)
            if a < b and a in ser and b in ser:
                bl.append(np.linalg.norm(coords[ser[a]] - coords[ser[b]]))
bl = np.array(bl)
print(f"  CONECT bonds {len(bl)}   length {bl.min():.3f} .. {bl.max():.3f} A")
if bl.max() > 1.8:
    raise SystemExit("FATAL: a ligand bond is stretched")

# mol2 round-trip
m = (S / "ligand_gaff2.mol2").read_text(encoding="utf-8").splitlines()
i_atom = m.index("@<TRIPOS>ATOM")
i_bond = m.index("@<TRIPOS>BOND")
i_sub = m.index("@<TRIPOS>SUBSTRUCTURE")
atoms = [ln.split() for ln in m[i_atom + 1:i_bond]]
bonds = [ln.split() for ln in m[i_bond + 1:i_sub]]
q = sum(float(a[8]) for a in atoms)
print(f"\n  mol2: {len(atoms)} atoms, {len(bonds)} bonds, net charge {q:+.5f}")
print(f"  mol2 atom types: {sorted(set(a[5] for a in atoms))}")
if len(atoms) != 51 or len(bonds) != 53 or abs(q) > 1e-3:
    raise SystemExit("FATAL: mol2 is malformed")
if "Du" in set(a[5] for a in atoms):
    raise SystemExit("FATAL: mol2 has unmapped (Du) atom types")

out = {
    "protein_atoms": int(len(CP)),
    "ligand_atoms": int(len(CL)),
    "complex_min_distance_A": round(float(d.min()), 3),
    "contacts_under_4p5A": int((d.min(0) < 4.5).sum()),
    "ligand_bonds": int(len(bl)),
    "ligand_bond_len_min_A": round(float(bl.min()), 3),
    "ligand_bond_len_max_A": round(float(bl.max()), 3),
    "mol2_net_charge": round(q, 6),
    "all_checks": "passed",
}

# these files travel to a Linux cluster: CRLF in the last mol2 charge column or
# in a PDB element column is a silent corruption
print("\n" + "=" * 78)
print("line endings (must be LF, this package is consumed on Linux)")
print("=" * 78)
for f in sorted(S.iterdir()):
    if f.suffix not in (".pdb", ".mol2", ".csv"):
        continue
    raw = f.read_bytes()
    n = raw.count(b"\r\n")
    print(f"  {f.name:<45} CRLF={n}")
    if n:
        raise SystemExit(f"FATAL: {f.name} has CRLF line endings")
out["line_endings"] = "LF"

(RES / "gromacs_prep_verify.json").write_text(
    json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nall structural checks passed -> {RES / 'gromacs_prep_verify.json'}")
