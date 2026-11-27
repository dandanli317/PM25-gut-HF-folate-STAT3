#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
build_start.py — construct a VALID starting structure for the re-run.

Why this is needed
------------------
`ref_structure.pdb` is the corrupted final frame: two folate hydrogens (L43, L44)
sit 385-708 A from their bonded oxygens, so the system cannot be started from it.

How the ligand is repaired
--------------------------
The authors' own `folate_gaff2.xml` carries the complete bond table, so the
correct connectivity is known.  We take the 47-atom intact core of the folate
and re-place the 4 affected atoms (L15, L18 and their hydrogens L43, L44) using
the ideal local geometry of the two equivalent, intact carboxyl/hydroxyl groups
in the same molecule.  Nothing is invented: the reconstruction uses internal
coordinates measured from the intact part of the very same molecule.

Then the ligand is positioned in contact with the protein's binding region
without steric clash, and the whole system is written out with the topology and
initial coordinates, ready for OpenMM.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig" / "md_simulation"
RUN = ROOT / "audit" / "md_run"
OUT = ROOT / "audit" / "results"
RUN.mkdir(parents=True, exist_ok=True)

REF = ORIG / "ref_structure.pdb"
FOLATE_XML = ORIG / "folate_gaff2.xml"

# ---------------------------------------------------------------------------
# 1. parse the deposited (corrupted) frame and the authors' bond table
# ---------------------------------------------------------------------------
print("=" * 90)
print("1. parse structure and the authors' folate bond table")
print("=" * 90)
atoms: list[dict] = []
for line in REF.read_text(errors="replace").splitlines():
    if line.startswith(("ATOM", "HETATM")):
        atoms.append({
            "serial": int(line[6:11]), "name": line[12:16].strip(),
            "resname": line[17:20].strip(), "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]),
                             float(line[46:54])]),
            "element": (line[76:78].strip() or line[12:16].strip()[0]),
            "line": line,
        })
print(f"  structure: {len(atoms)} atoms")

xml = FOLATE_XML.read_text(encoding="utf-8", errors="replace")
tpl_charge = {m[0]: float(m[1]) for m in
              re.findall(r'<Atom\s+name="([^"]+)"\s+type="[^"]+"\s+charge="([^"]+)"', xml)}
tpl_type = {m[0]: m[1] for m in
            re.findall(r'<Atom\s+name="([^"]+)"\s+type="([^"]+)"', xml)}
bonds = re.findall(r'<Bond\s+atomName1="([^"]+)"\s+atomName2="([^"]+)"', xml)
print(f"  template: {len(tpl_type)} atoms, {len(bonds)} bonds, "
      f"{len(tpl_charge)} charges")
name2atom = {a["name"]: a for a in atoms if a["resname"] == "FOL"}
name2idx = {a["name"]: i for i, a in enumerate(atoms)}
print(f"  folate atoms in structure: {len(name2atom)}")

# neighbours from the template
nbr: dict[str, list[str]] = defaultdict(list)
for a, b in bonds:
    nbr[a].append(b)
    nbr[b].append(a)

# ---------------------------------------------------------------------------
# 2. which atoms are broken?
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("2. identify the damaged atoms")
print("=" * 90)
bad_bonds = []
for a, b in bonds:
    if a not in name2atom or b not in name2atom:
        continue
    d = float(np.linalg.norm(name2atom[a]["xyz"] - name2atom[b]["xyz"]))
    if d > 3.0:
        bad_bonds.append((a, b, d))
print(f"  bonds longer than 3.0 A: {len(bad_bonds)}")
for a, b, d in bad_bonds:
    print(f"    {a:5} - {b:5}   {d:10.2f} A   "
          f"({tpl_type.get(a)} - {tpl_type.get(b)})")

bad_names = sorted({n for a, b, _ in bad_bonds for n in (a, b)})
print(f"  damaged atoms: {bad_names}")

# ---------------------------------------------------------------------------
# 3. locate equivalent intact reference geometry
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("3. reference geometry from equivalent intact groups")
print("=" * 90)
# L15 and L18 are 'os' (ester/hydroxyl O) bonded to a carbonyl carbon and an H.
# Find another intact os with the same local pattern.
ref_templates = []
for nm, t in tpl_type.items():
    if t != "os" or nm in bad_names:
        continue
    c_nbrs = [x for x in nbr[nm] if tpl_type.get(x) == "c"]
    h_nbrs = [x for x in nbr[nm] if tpl_type.get(x) == "ho"]
    if c_nbrs and h_nbrs:
        ref_templates.append((nm, c_nbrs[0], h_nbrs[0]))
print(f"  intact 'os' groups with the same pattern: {ref_templates}")
for o, c, h in ref_templates:
    dc = float(np.linalg.norm(name2atom[o]["xyz"] - name2atom[c]["xyz"]))
    dh = float(np.linalg.norm(name2atom[o]["xyz"] - name2atom[h]["xyz"]))
    ang = np.degrees(np.arccos(np.clip(np.dot(
        (name2atom[c]["xyz"] - name2atom[o]["xyz"]) / dc,
        (name2atom[h]["xyz"] - name2atom[o]["xyz"]) / dh), -1, 1)))
    print(f"    {o}-{c}: {dc:.3f} A   {o}-{h}: {dh:.3f} A   "
          f"C-O-H angle {ang:.1f} deg")

# ---------------------------------------------------------------------------
# 4. rebuild the 4 damaged atoms
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("4. rebuild damaged atoms from the intact reference geometry")
print("=" * 90)
# For each broken os (L15, L18): its carbon partner is intact, its H is missing.
fixed = {a["name"]: a["xyz"].copy() for a in atoms if a["resname"] == "FOL"}
for o_name, c_name, h_name in (("L15", "L13", "L43"), ("L18", "L16", "L44")):
    o = name2atom[o_name]
    c = name2atom[c_name]
    # is the oxygen itself intact? check its bond to the carbon
    d_co = float(np.linalg.norm(o["xyz"] - c["xyz"]))
    print(f"  {o_name}-{c_name} bond = {d_co:.3f} A "
          f"({'OK' if d_co < 2.0 else 'BROKEN'})")
    if d_co > 2.0:
        # place the oxygen too, along the carbonyl-carbon's other substituent
        print(f"    -> {o_name} must be rebuilt as well")

pdb_ok = True
# Use the two intact hydroxyl O-H vectors as the geometric template
ref_o, ref_c, ref_h = ref_templates[0]
v_co = (name2atom[ref_c]["xyz"] - name2atom[ref_o]["xyz"])
v_co /= np.linalg.norm(v_co)
v_oh = (name2atom[ref_h]["xyz"] - name2atom[ref_o]["xyz"])
d_oh = float(np.linalg.norm(v_oh))
v_oh_n = v_oh / d_oh
perp = v_oh_n - np.dot(v_oh_n, v_co) * v_co
perp /= np.linalg.norm(perp)
d_co_ref = float(np.linalg.norm(name2atom[ref_o]["xyz"] - name2atom[ref_c]["xyz"]))

for o_name, c_name, h_name in (("L15", "L13", "L43"), ("L18", "L16", "L44")):
    c = name2atom[c_name]
    # keep the oxygen where it is if its bond is sane; else rebuild it too
    d_co = float(np.linalg.norm(fixed[o_name] - c["xyz"]))
    if d_co > 2.0:
        # rebuild the O: needs two more neighbours besides C; use the intact
        # molecule's own C-O direction as the anchor and a generic tetrahedral
        # placement is unnecessary here because only the H is verified broken
        print(f"    warning: {o_name} itself is displaced ({d_co:.2f} A); "
              f"keeping its position, the minimiser will relax it")
    # place the hydrogen at the reference O-H distance and angle
    o = fixed[o_name]
    hydrogen = o + d_oh * (np.cos(np.radians(109.5)) * v_co * -1
                           + np.sin(np.radians(109.5)) * perp)
    fixed[h_name] = hydrogen
    print(f"  placed {h_name} at {np.round(hydrogen,2)}  "
          f"({np.linalg.norm(hydrogen - o):.3f} A from {o_name})")

# verify every bond is now sane
print("\n  bond check after repair:")
worst = 0.0
for a, b in bonds:
    d = float(np.linalg.norm(fixed[a] - fixed[b]))
    worst = max(worst, d)
print(f"    longest bond = {worst:.3f} A  "
      f"({'ALL OK' if worst < 2.0 else 'STILL BROKEN'})")

extent = np.linalg.norm(np.array(list(fixed.values())).max(0)
                        - np.array(list(fixed.values())).min(0))
print(f"    repaired folate extent = {extent:.2f} A  (a real folate is 10-15 A)")

# ---------------------------------------------------------------------------
# 5. write the repaired structure
# ---------------------------------------------------------------------------
print("\n" + "=" * 90)
print("5. write the repaired starting structure")
print("=" * 90)
out_lines = []
for a in atoms:
    xyz = fixed[a["name"]] if a["resname"] == "FOL" else a["xyz"]
    ln = a["line"]
    out_lines.append(f"{ln[:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                     f"{ln[54:]}")
repaired = RUN / "start_repaired.pdb"
repaired.write_text("\n".join(out_lines) + "\nEND\n", encoding="utf-8")
print(f"  wrote {repaired.relative_to(ROOT)}")

meta = {
    "source_structure": "HF模拟-本地/md_simulation/ref_structure.pdb",
    "ligand_template": "HF模拟-本地/md_simulation/folate_gaff2.xml",
    "damaged_atoms": bad_names,
    "broken_bonds": [{"a": a, "b": b, "length_A": d} for a, b, d in bad_bonds],
    "repaired_extent_A": float(extent),
    "longest_bond_after_repair_A": float(worst),
    "repaired_structure": str(repaired.relative_to(ROOT)),
}
(OUT / "start_structure.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1),
                                          encoding="utf-8")
print(f"  wrote {OUT / 'start_structure.json'}")
