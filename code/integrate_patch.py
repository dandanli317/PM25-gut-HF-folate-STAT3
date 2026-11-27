#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""integrate_patch.py — merge the validated bond-patching step into the rerun."""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

t = t.replace(
    "from openmm.app import (CutoffNonPeriodic, DCDReporter, ForceField, HBonds,\n"
    "                        PDBFile, Simulation, StateDataReporter)",
    "from openmm.app import (CutoffNonPeriodic, DCDReporter, ForceField, HBonds,\n"
    "                        PDBFile, Simulation, StateDataReporter)\n\n"
    "sys.path.insert(0, str(Path(__file__).resolve().parent))\n"
    "from ff_patch import (audit_and_patch, ligand_bond_report,  # noqa: E402\n"
    "                      parse_template)")

old = '''    hb = next(f for f in system.getForces()
              if isinstance(f, openmm.HarmonicBondForce))
    found = {}
    for i in range(hb.getNumBonds()):
        p1, p2, r0, k = hb.getBondParameters(i)
        for o, h in RETYPE_OS_TO_OH.items():
            if {p1, p2} == {name2idx[o], name2idx[h]}:
                found[o] = (r0._value, k._value)
    print("  corrected O-H bonds in the System (F6 verification):")
    for o, (r0, k) in sorted(found.items()):
        print(f"    {o}-{RETYPE_OS_TO_OH[o]}: r0 = {r0*10:.3f} A, "
              f"k = {k:.1f} kJ/mol/nm^2")
    if len(found) != 2 or any(k <= 0 for _, k in found.values()):
        print("  *** the O-H bonds still lack a force constant; aborting ***")
        return None
'''

new = '''    # F6b -- the authors' template declares bonds with only a `type` attribute,
    # never `class`, so OpenMM cannot look up parameters for any bond involving a
    # hydrogen: 19 of the 53 folate bonds were simply ABSENT from the System (all
    # C-H, N-H and O-H).  Audit the System against the template's own bond table
    # and add every missing term, with parameters taken from gaff-2.11.xml.
    types_t, _q, bonds_t = parse_template(folate_xml)
    lig_atoms = [a for a in atoms if a.residue.name == "FOL"]
    audit = audit_and_patch(system, prot.topology, lig_atoms, types_t, bonds_t)
    if audit["unpatchable"]:
        print(f"  *** bonds with no GAFF2 parameters: {audit['unpatchable']}; "
              f"aborting ***")
        return None
    rep = ligand_bond_report(system, prot.topology, lig_atoms)
    zeros = [k for (_r0, k) in rep.values() if k <= 0]
    print(f"  ligand bonds now in the System: {len(rep)}; "
          f"with zero force constant: {len(zeros)}")
    for o, h in RETYPE_OS_TO_OH.items():
        prm = rep.get((o, h)) or rep.get((h, o))
        if prm:
            print(f"    {o}-{h}  r0 = {prm[0]:.3f} A, k = {prm[1]:.0f} "
                  f"kJ/mol/nm^2")
    if zeros:
        print("  *** some ligand bonds still have no force constant; aborting ***")
        return None
'''

assert old in t, "F6 verification block not found"
t = t.replace(old, new)

t = t.replace('"f6_ligand_fix": b["f6"],',
              '"f6_ligand_fix": b["f6"],\n        "bond_audit": b.get("bond_audit"),')
t = t.replace(
    'return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,\n'
    '            "prot_idx": prot_idx, "name2idx": name2idx, "pairs": pairs, "f6": f6}',
    'return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,\n'
    '            "prot_idx": prot_idx, "name2idx": name2idx, "pairs": pairs, "f6": f6,\n'
    '            "bond_audit": audit}')

p.write_text(t, encoding="utf-8")
print("integrated ff_patch into md_rerun_fixed_v2.py")
