#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""what exactly is the protein in the project's delivered complex?

The delivered 2,133-atom complex (workspace_split/STAT3_folate_md_final.pdb) and
the delivered explicit-solvent trajectory (MD/md_out) are supposed to be the same
system, but the first has 131 C-alpha atoms including ACE/NME caps and the second
has 109.  One of them is not the protein the manuscript describes.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def seq(path: Path, resname_filter=None):
    seen, order = {}, []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        rn = ln[17:20].strip()
        if resname_filter and rn not in resname_filter:
            continue
        key = (ln[21], ln[22:27])
        if key not in seen:
            seen[key] = rn
            order.append((key, rn))
    return order


print("=" * 78)
print("workspace_split/STAT3_folate_md_final.pdb")
print("=" * 78)
p = ROOT / "workspace_split" / "STAT3_folate_md_final.pdb"
order = seq(p, AA3 | {"ACE", "NME"})
print(f"  residues (protein + caps): {len(order)}")
print(f"  first 8: {[(k[1].strip(), r) for k, r in order[:8]]}")
print(f"  last  8: {[(k[1].strip(), r) for k, r in order[-8:]]}")
s = "".join(ONE.get(r, "*") for _, r in order)
print(f"  sequence ({len(s)}):")
for i in range(0, len(s), 60):
    print(f"    {i+1:>4} {s[i:i+60]}")
caps = [k[1].strip() for k, r in order if r in ("ACE", "NME")]
print(f"  cap residue numbers: {caps}")
nums = [int(k[1]) for k, _ in order]
gaps = [nums[i] for i in range(len(nums) - 1) if nums[i + 1] - nums[i] != 1]
print(f"  numbering discontinuities after residue: {gaps}")

print("\n" + "=" * 78)
print("MD/md_out/final.pdb")
print("=" * 78)
p2 = ROOT / "MD" / "md_out" / "final.pdb"
order2 = seq(p2, AA3)
print(f"  protein residues: {len(order2)}   caps: none")
s2 = "".join(ONE.get(r, "*") for _, r in order2)
print(f"  sequence ({len(s2)}):")
for i in range(0, len(s2), 60):
    print(f"    {i+1:>4} {s2[i:i+60]}")
print(f"\n  the delivered complex is the same domain plus a C-terminal tail:")
core = s[1:110]           # residues 2..110 of the capped construct (skip ACE)
print(f"  capped construct residues 2-110 == MD/md_out residues 1-109: "
      f"{core == s2}")
print(f"  extra C-terminal residues in the capped construct: "
      f"{s[110:]}  ({len(s) - 111} residues + NME cap)")
print(f"  N-terminal cap: {order[0][1]}, C-terminal cap: {order[-1][1]}")
if core != s2:
    import difflib
    for line in difflib.unified_diff([core], [s2], "capped_2-110",
                                     "MD_md_out", lineterm=""):
        print(f"    {line}")
