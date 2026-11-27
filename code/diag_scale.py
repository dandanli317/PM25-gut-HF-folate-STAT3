#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_scale.py — settle the geometry question with direct measurements.

The original script mixes two unit conventions:
  * protein positions come from PDBFixer via
        p = fixer.positions[...].value_in_unit(unit.nanometer)
        protein_pos.append(Vec3(p.x, p.y, p.z))        # nm
  * the ligand is built in Angstrom by RDKit and converted
        lig_pos = [Vec3(x/10, y/10, z/10) ...]         # A -> nm
  * the ligand is placed relative to the protein centroid assuming BOTH are in
    Angstrom:
        translation = prot_center - lig_center + [5.0, 0, 0]

This measures what actually ended up in the trajectory and in ref_structure.pdb.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdtraj as md  # noqa: E402
from mdlib import ORIG, ROOT, load_connectivity, stage_trajectory  # noqa: E402

info, lig, prot, lig_bonds, ca = load_connectivity()
dcd, top = stage_trajectory()
traj = md.load_dcd(str(dcd), top=str(top))
X = traj.xyz

print("=" * 90)
print("1. trajectory (units: nm)")
print("=" * 90)
P = X[0][prot]
L = X[0][lig]
print(f"  protein : {len(P)} atoms")
print(f"    extent        {np.linalg.norm(P.max(0)-P.min(0)):9.3f} nm")
print(f"    CA-CA median  {np.median(np.linalg.norm(np.diff(X[0][ca],axis=0),axis=1)):9.3f} nm")
print(f"    centroid      {P.mean(0).round(3)}")
print(f"  ligand  : {len(L)} atoms")
print(f"    extent        {np.linalg.norm(L.max(0)-L.min(0)):9.3f} nm")
print(f"    centroid      {L.mean(0).round(3)}")
print(f"  separation of centroids: {np.linalg.norm(P.mean(0)-L.mean(0)):.3f} nm")

# ligand bond lengths in the trajectory
d = np.array([np.linalg.norm(X[0][lig[i]] - X[0][lig[j]]) for i, j in lig_bonds])
print(f"  ligand bond lengths: min {d.min():.4f} nm, median {np.median(d):.4f} nm, "
      f"max {d.max():.4f} nm")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("2. ref_structure.pdb (units: Angstrom per the PDB spec)")
print("=" * 90)
ref = ORIG / "ref_structure.pdb"
R = {"prot": [], "lig": []}
names, serials = [], []
for line in ref.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        rn = line[17:20].strip()
        (R["lig"] if rn == "FOL" else R["prot"]).append(xyz)
        names.append(line[12:16].strip())
        serials.append(int(line[6:11]))
Rp = np.array(R["prot"])
Rl = np.array(R["lig"])
ca_names = [n for n in names if n == "CA"]
print(f"  protein : {len(Rp)} atoms")
print(f"    extent        {np.linalg.norm(Rp.max(0)-Rp.min(0)):9.3f} A")
print(f"    centroid      {Rp.mean(0).round(3)}")
print(f"  ligand  : {len(Rl)} atoms")
print(f"    extent        {np.linalg.norm(Rl.max(0)-Rl.min(0)):9.3f} A")
print(f"    centroid      {Rl.mean(0).round(3)}")
print(f"  separation of centroids: {np.linalg.norm(Rp.mean(0)-Rl.mean(0)):.3f} A")

# CA-CA from the reference, in file order
ca_idx = [i for i, n in enumerate(names) if n == "CA" and i < len(R["prot"])]
if len(ca_idx) > 1:
    dca = np.linalg.norm(np.diff(Rp[ca_idx], axis=0), axis=1)
    print(f"    CA-CA median  {np.median(dca):9.3f} A  (protein CA should be ~3.8 A)")

# ligand bonds from the reference, using the authors' own bond table
import re
xml = (ORIG / "folate_gaff2.xml").read_text(encoding="utf-8", errors="replace")
bonds = re.findall(r'atomName1="([^"]+)"\s+atomName2="([^"]+)"', xml)
fol_names = [n for n in names if n.startswith("L")]
fol_xyz = {n: Rl[i] for i, n in enumerate(fol_names)}
db = np.array([np.linalg.norm(fol_xyz[a] - fol_xyz[b]) for a, b in bonds
               if a in fol_xyz and b in fol_xyz])
print(f"    ligand bond median {np.median(db):.4f} A  "
      f"(a real C-C bond is ~1.4 A)")

# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("3. diagnosis")
print("=" * 90)
ratio = (np.linalg.norm(P.max(0)-P.min(0)) * 10) / np.linalg.norm(Rp.max(0)-Rp.min(0))
print(f"  protein extent: trajectory {np.linalg.norm(P.max(0)-P.min(0))*10:.2f} A  vs  "
      f"ref_structure.pdb {np.linalg.norm(Rp.max(0)-Rp.min(0)):.2f} A   ratio {ratio:.1f}x")
lr = (np.linalg.norm(L.max(0)-L.min(0)) * 10) / np.linalg.norm(Rl.max(0)-Rl.min(0))
print(f"  ligand  extent: trajectory {np.linalg.norm(L.max(0)-L.min(0))*10:.2f} A  vs  "
      f"ref_structure.pdb {np.linalg.norm(Rl.max(0)-Rl.min(0)):.2f} A   ratio {lr:.1f}x")
print(f"""
  The TRAJECTORY is in proper nanometres (protein CA-CA ~0.38 nm = 3.8 A,
  ligand bonds ~0.14 nm = 1.4 A).  The deposited ref_structure.pdb is NOT a copy
  of the trajectory: its bond lengths are ~0.14 A, i.e. the coordinate VALUES
  were written as if they were Angstrom while actually being nanometres.

  Source: step4_md_simulation.py keeps the protein in nanometres
      p = fixer.positions[...].value_in_unit(unit.nanometer)
      protein_pos.append(Vec3(p.x, p.y, p.z))
  while the ligand is converted A -> nm
      lig_pos = [Vec3(x/10.0, y/10.0, z/10.0) ...]
  then the ligand is PLACED using a centroid difference that assumes Angstrom:
      translation = prot_center - lig_center + np.array([5.0, 0.0, 0.0])

  That mismatch is why the folate ends up displaced from the protein's binding
  site, and it is a second, independent defect from the wrapped-coordinate
  resume.""")
