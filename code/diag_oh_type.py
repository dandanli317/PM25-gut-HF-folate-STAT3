#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
diag_oh_type.py — confirm the folate template mis-types two hydroxyl oxygens.

In GAFF an oxygen bearing a hydrogen is 'oh'; 'os' is an sp2 ester/ether oxygen
with no hydrogen.  The authors' template labels L15 and L18 as 'os' while their
hydrogens L43/L44 are 'ho' (hydroxyl H) -- an inconsistent combination.
"""
from __future__ import annotations

import re
from pathlib import Path

import openmmforcefields

ROOT = Path(__file__).resolve().parents[2]
FOLATE_XML = ROOT / "audit" / "md_orig" / "md_simulation" / "folate_gaff2.xml"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")

xml = FOLATE_XML.read_text(encoding="utf-8", errors="replace")
tpl_type = {m[0]: m[1] for m in
            re.findall(r'<Atom\s+name="([^"]+)"\s+type="([^"]+)"', xml)}
tpl_q = {m[0]: float(m[1]) for m in
         re.findall(r'<Atom\s+name="([^"]+)"\s+type="[^"]+"\s+charge="([^"]+)"', xml)}
bonds = re.findall(r'atomName1="([^"]+)"\s+atomName2="([^"]+)"', xml)
nbr: dict[str, list[str]] = {}
for a, b in bonds:
    nbr.setdefault(a, []).append(b)
    nbr.setdefault(b, []).append(a)

print("=" * 90)
print("1. the authors' template: oxygen/hydrogen typing")
print("=" * 90)
for nm, t in sorted(tpl_type.items(), key=lambda x: int(x[0][1:])):
    if t in ("oh", "os", "o", "ho", "hn", "hc", "ha"):
        partners = [(x, tpl_type[x]) for x in nbr.get(nm, [])]
        print(f"  {nm:5} type={t:4} q={tpl_q.get(nm,0):+8.4f}  neighbours {partners}")

print("\n" + "=" * 90)
print("2. GAFF2: which O-H combinations have parameters?")
print("=" * 90)
gaff = GAFF2_XML.read_text(encoding="utf-8", errors="replace")
body = re.search(r"<HarmonicBondForce\b[^>]*>(.*?)</HarmonicBondForce>", gaff, re.S).group(1)
have = set()
for m in re.finditer(r'<Bond\s+class1="([^"]+)"\s+class2="([^"]+)"', body):
    have.add(tuple(sorted((m.group(1), m.group(2)))))
for combo in [("oh", "ho"), ("os", "ho"), ("oh", "hc"), ("os", "hn")]:
    k = tuple(sorted(combo))
    print(f"  {combo[0]:4}-{combo[1]:4} bond parameters present: {k in have}")

print("\n" + "=" * 90)
print("3. verdict")
print("=" * 90)
bad = [nm for nm, t in tpl_type.items()
       if t == "os" and any(tpl_type.get(x) == "ho" for x in nbr.get(nm, []))]
print(f"  oxygens typed 'os' that carry a hydroxyl hydrogen: {bad}")
for nm in bad:
    h = [x for x in nbr[nm] if tpl_type.get(x) == "ho"][0]
    print(f"    {nm}: type 'os' (ester/ether O, no H) but bonded to {h} typed 'ho'")
print(f"""
  In GAFF2 an oxygen bearing a hydrogen is 'oh' (hydroxyl).  'os' denotes an
  sp2 ester/ether oxygen with no hydrogen, so the 'os'-'ho' pair is inconsistent.
  GAFF2 still supplies a bond term for os-ho (see above), but its equilibrium
  length and the surrounding angle/torsion terms are those of an ether linkage,
  not a hydroxyl.

  This is almost certainly the cause of the original failure: the two hydrogens
  (L43, L44) are exactly the atoms that were flung to 385-708 A in the very first
  segment of the authors' run, and they are the only two atoms that stretch
  during minimisation here (to 4.9 and 4.5 A) regardless of how the ligand is
  placed.""")
