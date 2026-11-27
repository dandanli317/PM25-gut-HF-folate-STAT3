#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_rerun_docked.py — 5 ns run started from a physically placed binding pose.

Why a wrapper instead of editing the main script
------------------------------------------------
`md_rerun_fixed_v2.py` builds the system from the deposited final frame and
places the folate at a generic offset from the protein centroid.  Over 45 ps that
ligand merely drifted away (centroid drift 11.5 A, zero H-bond contacts), so the
run could not test binding.

This wrapper reuses every validated part of that script -- the F6 bond patch,
the unit checks, the staged minimisation, the unwrapped trajectory, the
checkpoint logic -- and replaces only the ligand placement, using the pose found
by `place_ligand_docked.py` (rigid-body scan scored with the system's own
NonbondedForce: -605 kJ/mol, minimum atom distance 2.72 A, 21 contacts).

It also lowers the checkpoint interval, because the previous run's only
checkpoint came after a full 250,000-step segment and the process was killed
45,000 steps in, losing that work.
"""
from __future__ import annotations

import importlib.util
import shutil
import sys
from pathlib import Path

import numpy as np
from openmm.app import PDBFile

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "audit" / "scripts"
RUN_SRC = ROOT / "audit" / "md_run_fixed"
RUN_DST = ROOT / "audit" / "md_run_docked"
ORIG = ROOT / "audit" / "md_orig"

RUN_DST.mkdir(parents=True, exist_ok=True)

# ---- load the validated rerun module -------------------------------------
spec = importlib.util.spec_from_file_location("rerun", SCRIPTS / "md_rerun_fixed_v2.py")
rerun = importlib.util.module_from_spec(spec)
sys.modules["rerun"] = rerun
spec.loader.exec_module(rerun)

# ---- redirect its output directory ---------------------------------------
rerun.RUN = RUN_DST
rerun.LOG_PATH = RUN_DST / "md_progress.log"

# the F6-corrected ligand template already exists; copy it across
src_xml = RUN_SRC / "folate_gaff2_corrected.xml"
dst_xml = RUN_DST / "folate_gaff2_corrected.xml"
if src_xml.exists() and not dst_xml.exists():
    shutil.copy2(src_xml, dst_xml)

# ---- use the docked pose as the start ------------------------------------
DOCKED = RUN_SRC / "start_docked.pdb"
if not DOCKED.exists():
    raise SystemExit(f"docked start not found: {DOCKED}\n"
                     f"run place_ligand_docked.py first")


def build_system_docked():
    """Same as rerun.build_system(), but the ligand is not moved."""
    import csv, re, openmm, openmmforcefields
    from openmm import unit
    from openmm.app import CutoffNonPeriodic, ForceField, HBonds
    from ff_patch import audit_and_patch, ligand_bond_report, parse_template

    folate_xml, f6 = rerun.make_corrected_template()
    print(f"  F6 ligand fix: retyped {f6['retyped_atoms']} os -> oh")

    prot = PDBFile(str(DOCKED))
    atoms = list(prot.topology.atoms())
    lig_idx = [a.index for a in atoms if a.residue.name == "FOL"]
    prot_idx = [a.index for a in atoms if a.residue.name != "FOL"]
    name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}
    element = {a.index: a.element.symbol for a in atoms}
    print(f"  starting structure: {prot.topology.getNumAtoms()} atoms, "
          f"ligand from the force-field-derived docking pose")

    ff = ForceField("amber14-all.xml", "implicit/obc2.xml",
                    str(rerun.GAFF2_XML), str(folate_xml))
    system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                             nonbondedCutoff=rerun.CUTOFF_NM * unit.nanometer,
                             constraints=HBonds, rigidWater=True)

    types_t, _q, bonds_t = parse_template(folate_xml)
    lig_atoms = [a for a in atoms if a.residue.name == "FOL"]
    audit = audit_and_patch(system, prot.topology, lig_atoms, types_t, bonds_t)
    if audit["unpatchable"]:
        raise SystemExit(f"unpatchable bonds: {audit['unpatchable']}")
    rep = ligand_bond_report(system, prot.topology, lig_atoms)
    zeros = [k for (_r0, k) in rep.values() if k <= 0]
    print(f"  ligand bonds in the System: {len(rep)}; zero force constant: "
          f"{len(zeros)}")
    if zeros:
        raise SystemExit("ligand bonds without a force constant")

    X = rerun._xyz(prot.positions)
    ca = [i for i in prot_idx if atoms[i].name == "CA"]
    dca = np.linalg.norm(np.diff(X[ca], axis=0), axis=1)
    ext = float(np.linalg.norm(X[prot_idx].max(0) - X[prot_idx].min(0)))
    print(f"  protein extent {ext:.3f} nm ({ext*10:.1f} A); CA-CA median "
          f"{np.median(dca)*10:.2f} A")

    pairs = [(a, b) for a, b in re.findall(
        r'atomName1="(L\d+)"\s*atomName2="(L\d+)"',
        folate_xml.read_text(encoding="utf-8", errors="replace"))
        if a in name2idx and b in name2idx]
    d0 = np.array([np.linalg.norm(X[name2idx[a]] - X[name2idx[b]])
                   for a, b in pairs]) * 10
    print(f"  starting ligand bonds: min {d0.min():.3f} median "
          f"{np.median(d0):.3f} max {d0.max():.3f} A")
    ligc = X[lig_idx]
    dmin = float(np.linalg.norm(
        ligc[:, None, :] - X[prot_idx][None, :, :], axis=2).min()) * 10
    ncon = int((np.linalg.norm(ligc[:, None, :] - X[prot_idx][None, :, :],
                               axis=2).min(0) < 0.45).sum())
    print(f"  ligand-protein: min distance {dmin:.2f} A, {ncon} contacts <4.5 A")

    pos = X.copy()
    return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,
            "prot_idx": prot_idx, "name2idx": name2idx, "pairs": pairs,
            "f6": f6, "bond_audit": audit, "element": element}


rerun.build_system = build_system_docked

if __name__ == "__main__":
    # checkpoint every 25,000 steps (0.025 ns) instead of every 250,000
    sys.argv = [sys.argv[0], "--ns", "5", "--segment-steps", "25000"] + sys.argv[1:]
    print("=" * 94)
    print("5 ns re-run from a force-field-derived docking pose")
    print(f"  output directory : {RUN_DST.relative_to(ROOT)}")
    print(f"  checkpoint every : 25,000 steps (0.025 ns)")
    print("=" * 94)
    sys.exit(rerun.main())
