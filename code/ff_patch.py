#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
ff_patch.py — guarantee that every bonded term declared in the ligand template
exists in the OpenMM System.

Why this is needed
------------------
Even after retyping L15/L18 from `os` to `oh`, the two O-H bonds were absent from
the created System: `HarmonicBondForce` contained only the C-O halves.  GAFF2 has
no `os-ho` parameters, which is the original defect, but retyping alone did not
make OpenMM emit the missing bond terms.

Rather than rely on template matching, this module inspects the System against the
authors' own bond table and adds any missing harmonic bond, using parameters taken
directly from gaff-2.11.xml for the actual GAFF types.  It also reports every
missing term, so the extent of the problem is explicit.
"""
from __future__ import annotations

import re
from pathlib import Path

import openmm
from openmm import unit

import openmmforcefields

GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
_GAFF_TEXT = GAFF2_XML.read_text(encoding="utf-8", errors="replace")


def _section(tag: str) -> str:
    m = re.search(rf"<{tag}\b[^>]*>(.*?)</{tag}>", _GAFF_TEXT, re.S)
    return m.group(1) if m else ""


_BOND_BODY = _section("HarmonicBondForce")
_ANGLE_BODY = _section("HarmonicAngleForce")


def gaff_bond_params(t1: str, t2: str):
    """(r0 in nm, k in kJ/mol/nm^2) for a GAFF class pair, or None."""
    for a, b in ((t1, t2), (t2, t1)):
        m = re.search(
            rf'<Bond\s+class1="{a}"\s+class2="{b}"\s+length="([^"]+)"\s+k="([^"]+)"',
            _BOND_BODY)
        if m:
            return float(m.group(1)), float(m.group(2))
    return None


def gaff_angle_params(t1: str, t2: str, t3: str):
    for a, c in ((t1, t3), (t3, t1)):
        m = re.search(
            rf'<Angle\s+class1="{a}"\s+class2="{t2}"\s+class3="{c}"\s+'
            rf'angle="([^"]+)"\s+k="([^"]+)"', _ANGLE_BODY)
        if m:
            return float(m.group(1)), float(m.group(2))
    return None


def parse_template(xml_path: Path):
    """Return (types, charges, bonds) from a residue template XML."""
    txt = xml_path.read_text(encoding="utf-8", errors="replace")
    types, charges = {}, {}
    for m in re.finditer(r'<Atom\s+name="([^"]+)"\s+type="([^"]+)"'
                         r'(?:\s+charge="([^"]+)")?', txt):
        name, t, q = m.group(1), m.group(2), m.group(3)
        types[name] = t
        if q is not None:
            charges[name] = float(q)
    bonds = re.findall(r'<Bond\s+atomName1="([^"]+)"\s+atomName2="([^"]+)"', txt)
    return types, charges, bonds


def audit_and_patch(system, topology, lig_atoms, types, bonds,
                    verbose: bool = True) -> dict:
    """Add any missing ligand bonds; return a report."""
    name2idx = {a.name: a.index for a in lig_atoms}
    hb = next(f for f in system.getForces()
              if isinstance(f, openmm.HarmonicBondForce))

    present = set()
    for i in range(hb.getNumBonds()):
        p1, p2, _r0, _k = hb.getBondParameters(i)
        present.add(frozenset((p1, p2)))

    missing, added, unpatchable = [], [], []
    for a, b in bonds:
        if a not in name2idx or b not in name2idx:
            continue
        key = frozenset((name2idx[a], name2idx[b]))
        if key in present:
            continue
        missing.append((a, b))
        prm = gaff_bond_params(types[a], types[b])
        if prm is None:
            unpatchable.append((a, b, types[a], types[b]))
            continue
        r0, k = prm
        hb.addBond(name2idx[a], name2idx[b], r0 * unit.nanometer,
                   k * unit.kilojoule_per_mole / unit.nanometer**2)
        added.append((a, b, types[a], types[b], r0, k))
        present.add(key)

    if verbose:
        print(f"\n  ligand bond audit: {len(bonds)} declared, "
              f"{len(bonds) - len(missing)} present, {len(missing)} missing")
        for a, b in missing:
            prm = gaff_bond_params(types[a], types[b])
            tag = (f"patched with r0={prm[0]*10:.3f} A, k={prm[1]:.0f}"
                   if prm else "NO GAFF2 PARAMETERS")
            print(f"    {a}({types[a]})-{b}({types[b]}): {tag}")
    return {"declared": len(bonds), "missing": missing,
            "added": [{"a": x[0], "b": x[1], "types": [x[2], x[3]],
                       "r0_A": x[4] * 10, "k": x[5]} for x in added],
            "unpatchable": [{"a": x[0], "b": x[1], "types": [x[2], x[3]]}
                            for x in unpatchable]}


def ligand_bond_report(system, topology, lig_atoms) -> dict:
    """Return {atomNamePair: (r0_A, k)} for all bonds touching the ligand."""
    hb = next(f for f in system.getForces()
              if isinstance(f, openmm.HarmonicBondForce))
    idx2name = {a.index: a.name for a in topology.atoms()
                if a.residue.name == "FOL"}
    out = {}
    for i in range(hb.getNumBonds()):
        p1, p2, r0, k = hb.getBondParameters(i)
        if p1 in idx2name and p2 in idx2name:
            out[(idx2name[p1], idx2name[p2])] = (r0._value * 10, k._value)
    return out
