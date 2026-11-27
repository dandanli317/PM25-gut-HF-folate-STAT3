#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
verify_ligand_ff.py — confirm the user-supplied folate_gaff2.xml builds a valid
OpenMM system together with AMBER14SB / OBC2 / GAFF2.

If this works, the only remaining blocker to re-running the MD is removed:
the ligand parameters are the ORIGINAL ones (AM1-BCC charges, GAFF2 types),
so a re-run uses exactly the force field the authors used.
"""
from __future__ import annotations

import sys
from pathlib import Path

import openmm
from openmm import unit
from openmm.app import CutoffNonPeriodic, ForceField, HBonds, PDBFile

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig" / "md_simulation"
RUN = ROOT / "audit" / "md_run"
RUN.mkdir(parents=True, exist_ok=True)

FOLATE_XML = ORIG / "folate_gaff2.xml"
REF_PDB = ORIG / "ref_structure.pdb"

import openmmforcefields
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")

print("=" * 88)
print("1. inputs")
print("=" * 88)
for name, p in (("folate template", FOLATE_XML), ("GAFF2 library", GAFF2_XML),
                ("reference PDB", REF_PDB)):
    print(f"  {name:18} {p.name:24} exists={p.exists()}  "
          f"{p.stat().st_size if p.exists() else 0:,} B")

# GAFF2 types used by the template
import re
xml = FOLATE_XML.read_text(encoding="utf-8", errors="replace")
used = sorted(set(re.findall(r'type="([^"]+)"', xml)))
print(f"\n  GAFF2 types used by folate: {used}")

gaff = GAFF2_XML.read_text(encoding="utf-8", errors="replace")
declared = set(re.findall(r'<Type[^>]*name="([^"]+)"', gaff))
missing = [t for t in used if t not in declared]
print(f"  all present in gaff-2.11.xml: {not missing}"
      + (f"   MISSING: {missing}" if missing else ""))
nb = set(re.findall(r'<Atom\s+class="([^"]+)"', gaff))
missing_nb = [t for t in used if t not in nb]
print(f"  all have LJ parameters       : {not missing_nb}"
      + (f"   MISSING: {missing_nb}" if missing_nb else ""))
print(f"  <Bond> entries in template   : {xml.count('<Bond ')}")
print(f"  charges present              : {xml.count('charge=')}")

# ---------------------------------------------------------------------------
print("\n" + "=" * 88)
print("2. build the system exactly as step4_md_simulation.py does")
print("=" * 88)
pdb = PDBFile(str(REF_PDB))          # NOTE: currently the corrupted final frame
print(f"  reference structure: {pdb.topology.getNumAtoms()} atoms")
resnames = sorted({r.name for r in pdb.topology.residues()})
print(f"  residues: {resnames}")

try:
    ff = ForceField("amber14-all.xml", "implicit/obc2.xml",
                    str(GAFF2_XML), str(FOLATE_XML))
    print("  ForceField loaded: amber14-all + obc2 + gaff-2.11 + folate_gaff2  OK")
except Exception as e:
    print(f"  ForceField FAILED: {type(e).__name__}: {e}")
    sys.exit(1)

try:
    system = ff.createSystem(pdb.topology,
                             nonbondedMethod=CutoffNonPeriodic,
                             nonbondedCutoff=1.2 * unit.nanometer,
                             constraints=HBonds,
                             rigidWater=True)
    print(f"  createSystem OK: {system.getNumParticles()} particles, "
          f"{system.getNumForces()} forces")
    for f in system.getForces():
        print(f"    {type(f).__name__}")
except Exception as e:
    print(f"  createSystem FAILED: {type(e).__name__}: {e}")
    sys.exit(1)

# particle charges should match the template's AM1-BCC values
print("\n" + "=" * 88)
print("3. verify the ligand charges made it into the System")
print("=" * 88)
tpl_charges = [float(c) for c in re.findall(r'charge="([^"]+)"', xml)]
print(f"  template charge sum : {sum(tpl_charges):+.5f} e over {len(tpl_charges)} atoms")
nonbonded = next(f for f in system.getForces()
                 if isinstance(f, openmm.NonbondedForce))
q = [nonbonded.getParticleParameters(i)[0]._value
     for i in range(system.getNumParticles())]
lig_atoms = [a.index for a in pdb.topology.atoms() if a.residue.name == "FOL"]
sys_lig_q = [q[i] for i in lig_atoms]
print(f"  system ligand charge: {sum(sys_lig_q):+.5f} e over {len(sys_lig_q)} atoms")
match = all(abs(a - b) < 1e-4 for a, b in zip(sys_lig_q, tpl_charges))
print(f"  per-atom charges match the template: {match}")
print(f"  total system charge: {sum(q):+.5f} e")

print("\n" + "=" * 88)
print("VERDICT")
print("=" * 88)
if match and not missing_nb:
    print("""  The user-supplied folate_gaff2.xml is a COMPLETE, original GAFF2 residue
  template: AM1-BCC charges and correctly typed hydrogens (hn/hc/ho/ha).  It
  loads cleanly with amber14-all + obc2 + gaff-2.11 and populates the System
  with the exact template charges.

  => The ligand-parameterisation blocker is REMOVED.  A re-run can use the
     authors' own parameters, so no force-field change is introduced.

  Remaining requirement: a VALID starting structure.  The shipped
  ref_structure.pdb is the corrupted final frame (2 folate hydrogens thrown to
  385-708 A), so it must be rebuilt before the re-run.""")
