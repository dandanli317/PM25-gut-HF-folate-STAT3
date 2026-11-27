#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
md_rerun_fixed.py — corrected 5 ns re-run of STAT3 SH2 + folate
================================================================
Integrates every fix for the defects found in `step4_md_simulation.py` and in the
authors' ligand template.  The ligand uses the AUTHORS' OWN GAFF2 residue
template with exactly one, documented type correction (F6).

Conditions reproduced
---------------------
  AMBER14SB (protein) + GAFF2 (ligand) + OBC2 implicit solvent
  310 K Langevin, 1 fs timestep, CutoffNonPeriodic 1.2 nm, HBonds constraints
  100 ps equilibration + 5 ns production

DEFECTS FIXED
-------------
F1  Trajectory reporter wrapped coordinates.
      `DCDReporter(file, interval)` defaults to enforcePeriodicBox=True -> False.

F2  Restart from wrapped DCD coordinates.
      `traj = md.load_dcd(...); resume_positions = traj.xyz[-1]` fed wrapped
      coordinates back as the next segment's start, tearing the ligand apart.
      -> now an OpenMM checkpoint (saveCheckpoint / loadCheckpoint).

F3  Mixed nanometre / Angstrom conventions.
      The protein was kept in nm, the ligand converted A->nm, and the ligand was
      then PLACED using a centroid difference that assumes Angstrom.  Separately,
      `PDBFile.writeFile` was handed nanometre values although it expects
      Angstrom -- which is why `ref_structure.pdb` is 10x too small.
      -> one convention (nm) throughout, with a write/read round-trip check.

F4  No geometry validation anywhere.
      -> bond-length and clash checks before minimisation, after minimisation,
         after equilibration and at the end; the run aborts loudly on failure.

F5  Destructive restarts (the original deleted its own DCD/CSV on resume).
      -> a checkpoint after every segment; the trajectory is never removed.

F6  THE CRITICAL DEFECT -- the ligand template mis-types two hydroxyl oxygens.
      In folate_gaff2.xml, L15 and L18 are typed `os` while their hydrogens
      L43/L44 are `ho`.  GAFF2 provides parameters for `oh-ho` but NOT for
      `os-ho`, so those two O-H bonds were built with ZERO force constant and the
      hydrogens were free to drift away -- exactly what happened in the authors'
      run, where L43/L44 reached 385-708 A in the very first segment.
      -> L15 and L18 are retyped `os` -> `oh`, the correct GAFF type for an
         oxygen bearing a hydrogen.  Charges and all other types are untouched,
         and the resulting bonded terms are verified non-zero before running.

Usage
-----
  python audit/scripts/md_rerun_fixed.py --ns 0.05            # smoke test
  python audit/scripts/md_rerun_fixed.py --ns 5               # full 5 ns
  python audit/scripts/md_rerun_fixed.py --ns 5 --resume      # continue
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import openmm
import openmmforcefields
from openmm import LangevinMiddleIntegrator, Platform, Vec3, unit
from openmm.app import (CutoffNonPeriodic, DCDReporter, ForceField, HBonds,
                        PDBFile, Simulation, StateDataReporter)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ff_patch import (audit_and_patch, ligand_bond_report,  # noqa: E402
                      parse_template)

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig"
GAFF2_XML = (Path(openmmforcefields.__file__).parent /
             "ffxml/amber/gaff/ffxml/gaff-2.11.xml")
FOLATE_XML_SRC = ORIG / "md_simulation" / "folate_gaff2.xml"
PROT_PDB = ORIG / "md_results" / "STAT3_folate_md_final.pdb"
CSV_POSE = ROOT / "workspace_split" / "md_5ns_results" / "ligand_displacement.csv"
RUN = ROOT / "audit" / "md_run_fixed"
OUT = ROOT / "audit" / "results"
RUN.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# durable progress log: stdout for the job, a file for the record
# ---------------------------------------------------------------------------
LOG_PATH = RUN / "md_progress.log"


def _log(msg: str = "") -> None:
    """Print and append to the on-disk progress log (flushed immediately)."""
    print(msg, flush=True)
    try:
        import datetime
        stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with LOG_PATH.open("a", encoding="utf-8") as fh:
            fh.write(f"[{stamp}] {msg}\n")
    except Exception:
        pass


TEMPERATURE = 310.0
TIMESTEP_FS = 1.0
CUTOFF_NM = 1.2
EQUIL_PS = 100.0

# F6: hydroxyl oxygens wrongly typed as ester oxygens in the authors' template
RETYPE_OS_TO_OH = {"L15": "L43", "L18": "L44"}


def make_corrected_template() -> tuple[Path, dict]:
    xml = FOLATE_XML_SRC.read_text(encoding="utf-8", errors="replace")
    changed = []
    for name in RETYPE_OS_TO_OH:
        xml, n = re.subn(rf'(<Atom\s+name="{name}"\s+type=")os(")', r"\1oh\2", xml)
        if n:
            changed.append(name)
    out = RUN / "folate_gaff2_corrected.xml"
    out.write_text(xml, encoding="utf-8")
    return out, {
        "retyped_atoms": changed, "from_type": "os", "to_type": "oh",
        "reason": ("GAFF2 has no os-ho bond parameters, so the two O-H bonds were "
                   "built with zero force constant; 'oh' is the correct type for an "
                   "oxygen bearing a hydrogen"),
        "charges_unchanged": True,
    }


def _xyz(positions) -> np.ndarray:
    if isinstance(positions, np.ndarray):
        return positions
    return np.array([[p.x, p.y, p.z] for p in positions])


def validate(label, positions, pairs, name2idx, lo=0.08, hi=0.20) -> bool:
    pos = _xyz(positions)
    d = np.array([np.linalg.norm(pos[name2idx[a]] - pos[name2idx[b]])
                  for a, b in pairs])
    bad = int(((d < lo) | (d > hi)).sum())
    print(f"    [{label:12}] folate bonds: min {d.min():.4f} median "
          f"{np.median(d):.4f} max {d.max():.4f} nm  ({bad}/{len(d)} out of range)"
          f"  -> {'OK' if bad == 0 else '*** INVALID ***'}")
    return bad == 0


def clash_check(positions, lig_idx, prot_idx) -> float:
    pos = _xyz(positions)
    d = float(np.linalg.norm(pos[lig_idx][:, None, :] - pos[prot_idx][None, :, :],
                             axis=2).min())
    print(f"    minimum ligand-protein distance: {d:.3f} nm ({d*10:.2f} A)")
    return d


def build_system():
    print("=" * 94)
    print("STEP 1  build the system (single unit convention: nm)")
    print("=" * 94)
    folate_xml, f6 = make_corrected_template()
    print(f"  F6 ligand fix: retyped {f6['retyped_atoms']} os -> oh")
    print(f"     {folate_xml.relative_to(ROOT)}")

    prot = PDBFile(str(PROT_PDB))
    atoms = list(prot.topology.atoms())
    lig_idx = [a.index for a in atoms if a.residue.name == "FOL"]
    prot_idx = [a.index for a in atoms if a.residue.name != "FOL"]
    name2idx = {a.name: a.index for a in atoms if a.index in set(lig_idx)}
    element = {a.index: a.element.symbol for a in atoms}
    print(f"  topology: {prot.topology.getNumAtoms()} atoms "
          f"({len(prot_idx)} protein + {len(lig_idx)} ligand)")

    ff = ForceField("amber14-all.xml", "implicit/obc2.xml", str(GAFF2_XML),
                    str(folate_xml))
    system = ff.createSystem(prot.topology, nonbondedMethod=CutoffNonPeriodic,
                             nonbondedCutoff=CUTOFF_NM * unit.nanometer,
                             constraints=HBonds, rigidWater=True)
    print("  force field: amber14-all + implicit/obc2 + gaff-2.11 "
          "+ folate_gaff2(corrected)")
    print(f"  system: {system.getNumParticles()} particles, "
          f"{system.getNumForces()} forces")

    # F6b -- the authors' template declares bonds with only a `type` attribute,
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

    X = _xyz(prot.positions)
    ca = [i for i in prot_idx if atoms[i].name == "CA"]
    dca = np.linalg.norm(np.diff(X[ca], axis=0), axis=1)
    ext = float(np.linalg.norm(X[prot_idx].max(0) - X[prot_idx].min(0)))
    print(f"  protein extent {ext:.3f} nm ({ext*10:.1f} A); "
          f"CA-CA median {np.median(dca)*10:.2f} A")
    if ext < 3.0 or not (3.0 < np.median(dca) * 10 < 4.5):
        print("  *** protein geometry is not in nm; aborting ***")
        return None

    rows = list(csv.DictReader(CSV_POSE.open(encoding="utf-8")))
    L = np.array([[float(r[f"Initial_{a}_nm"]) for a in "XYZ"] for r in rows])
    idx_by_name = {f"L{i+1}": i for i in range(len(rows))}
    pairs = [(a, b) for a, b in re.findall(
        r'atomName1="(L\d+)"\s*atomName2="(L\d+)"',
        folate_xml.read_text(encoding="utf-8", errors="replace"))
        if a in name2idx and b in name2idx]
    d0 = np.array([np.linalg.norm(L[idx_by_name[a]] - L[idx_by_name[b]])
                   for a, b in pairs])
    print(f"  ligand pose: extent {np.linalg.norm(L.max(0)-L.min(0)):.3f} nm; "
          f"bonds min {d0.min():.4f} median {np.median(d0):.4f} "
          f"max {d0.max():.4f} nm")

    P = X[prot_idx]
    base = L - L.mean(0) + P.mean(0)
    best = None
    for dist in np.arange(0.6, 4.01, 0.05):
        for ax in np.eye(3):
            t = base + ax * dist
            dm = float(np.linalg.norm(t[:, None, :] - P[None, :, :], axis=2).min())
            if best is None or abs(dm - 0.33) < abs(best[0] - 0.33):
                best = (dm, t.copy(), dist, tuple(np.round(ax, 3)))
    dm, Lp, dist, ax = best
    print(f"  ligand placed: offset {dist:.2f} nm along {ax}, min distance {dm:.3f} nm")

    pos = X.copy()
    for k, i in enumerate(lig_idx):
        pos[i] = Lp[k]
    return {"prot": prot, "system": system, "pos": pos, "lig_idx": lig_idx,
            "element": element,
            "prot_idx": prot_idx, "name2idx": name2idx, "pairs": pairs, "f6": f6,
            "bond_audit": audit}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", type=float, default=5.0)
    ap.add_argument("--segment-steps", type=int, default=250_000)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    b = build_system()
    if b is None:
        return 1
    prot, system, pos = b["prot"], b["system"], b["pos"]
    lig_idx, prot_idx = b["lig_idx"], b["prot_idx"]
    name2idx, pairs = b["name2idx"], b["pairs"]
    element = b["element"]

    print("\n" + "=" * 94)
    print("STEP 2  write / re-read the starting structure (unit round-trip)")
    print("=" * 94)
    start = RUN / "start.pdb"
    with start.open("w") as fh:
        PDBFile.writeFile(prot.topology,
                          [Vec3(*(np.asarray(p, float) * 10.0)) for p in pos], fh)
    cX = _xyz(PDBFile(str(start)).positions)
    cext = float(np.linalg.norm(cX[prot_idx].max(0) - cX[prot_idx].min(0)))
    print(f"  {start.relative_to(ROOT)}: protein extent after round-trip "
          f"{cext:.3f} nm ({cext*10:.1f} A)  "
          f"{'OK' if cext > 3.0 else '*** COMPRESSED ***'}")
    if cext < 3.0:
        return 1
    pos = cX

    print("\n  pre-run validation:")
    if not validate("start", pos, pairs, name2idx):
        return 1
    clash_check(pos, lig_idx, prot_idx)

    # ---- create the Simulation once (both paths need it) -----------------
    sim = Simulation(prot.topology, system,
                     LangevinMiddleIntegrator(TEMPERATURE * unit.kelvin,
                                              1.0 / unit.picosecond,
                                              TIMESTEP_FS * unit.femtoseconds),
                     Platform.getPlatformByName("CPU"))

    # ---- resume shortcut -------------------------------------------------
    # A checkpoint restores the complete state (positions, velocities and the
    # step counter), so rebuilding it by re-running the staged minimisation and
    # the 100 ps equilibration is pure waste -- roughly 2.5 h on this CPU.  The
    # checkpoint is therefore probed first and STEP 3 is skipped when resuming.
    resumed = False
    if args.resume:
        for cand in (RUN / "production.chk", RUN / "equilibrated.chk"):
            if cand.exists():
                sim.loadCheckpoint(str(cand))
                resumed = True
                _log(f"  RESUME: loaded {cand.name}; skipping minimisation and "
                     f"equilibration")
                _log(f"  checkpoint step count = "
                     f"{int(sim.context.getStepCount()):,}")
                break
        if not resumed:
            _log("  --resume given but no checkpoint found; running from scratch")

    if not resumed:
        print("\n" + "=" * 94)
        print("STEP 3  minimise and equilibrate (100 ps)")
        print("=" * 94)
        sim = Simulation(prot.topology, system,
                         LangevinMiddleIntegrator(TEMPERATURE * unit.kelvin,
                                                  1.0 / unit.picosecond,
                                                  TIMESTEP_FS * unit.femtoseconds),
                         Platform.getPlatformByName("CPU"))
        sim.context.setPositions([Vec3(*map(float, p)) for p in pos])
        print("  initial PE = "
              f"{sim.context.getState(getEnergy=True).getPotentialEnergy()}")

        # --- staged relaxation ------------------------------------------------
        # A freshly placed ligand can sit in a bad contact; running dynamics straight
        # away drives the force to infinity and the coordinates become NaN.  So the
        # ligand's heavy atoms are held while everything else relaxes, then released
        # in stages.  This is the standard way to seat a ligand safely.
        heavy = [i for i in lig_idx if element[i] != "H"]
        xyz0 = _xyz(sim.context.getState(getPositions=True).getPositions())
        for stage, k in enumerate((5.0e5, 5.0e4, 0.0), start=1):
            if k > 0:
                r = openmm.CustomExternalForce(
                    "0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
                r.addGlobalParameter("k", k)
                for pn in ("x0", "y0", "z0"):
                    r.addPerParticleParameter(pn)
                for i in heavy:
                    r.addParticle(i, [float(v) for v in xyz0[i]])
                system.addForce(r)
                sim.context.reinitialize(preserveState=True)
            sim.minimizeEnergy(maxIterations=5000)
            st = sim.context.getState(getPositions=True, getEnergy=True)
            pos_s = _xyz(st.getPositions())
            d = np.array([np.linalg.norm(pos_s[name2idx[a]] - pos_s[name2idx[b]])
                          for a, b in pairs])
            finite = bool(np.all(np.isfinite(pos_s)))
            print(f"    stage {stage} (k={k:8.0f}): PE = {st.getPotentialEnergy()}, "
                  f"ligand bonds max {d.max():.4f} nm, finite = {finite}")
            if not finite:
                print("  *** coordinates became NaN; aborting ***")
                return 1
            if k > 0:
                system.removeForce(system.getNumForces() - 1)
                sim.context.reinitialize(preserveState=True)

        st = sim.context.getState(getPositions=True, getEnergy=True)
        print(f"  after staged minimisation PE = {st.getPotentialEnergy()}")
        if not validate("minimised", st.getPositions(), pairs, name2idx):
            return 1
        clash_check(st.getPositions(), lig_idx, prot_idx)
        # final guard: no atom may be absurdly far from the protein
        pos_s = _xyz(st.getPositions())
        span = float(np.linalg.norm(pos_s.max(0) - pos_s.min(0)))
        print(f"    system span after minimisation: {span:.3f} nm")
        if span > 60.0:
            print("  *** system span is unphysical; aborting ***")
            return 1

        sim.context.setVelocitiesToTemperature(TEMPERATURE * unit.kelvin)
        sim.step(int(EQUIL_PS * 1000 / TIMESTEP_FS))
        st = sim.context.getState(getPositions=True)
        if not validate("equilibrated", st.getPositions(), pairs, name2idx):
            return 1
        clash_check(st.getPositions(), lig_idx, prot_idx)
        # checkpoint the equilibrated state so a crash during production (or a
        # restart) never repeats the 100 ps equilibration
        sim.saveCheckpoint(str(RUN / "equilibrated.chk"))
        print("  equilibrated state checkpointed -> equilibrated.chk")

    print("\n" + "=" * 94)
    print("STEP 4  production (F1: enforcePeriodicBox=False)")
    print("=" * 94)
    total = int(args.ns * 1e6)
    traj = RUN / "production.dcd"
    log = RUN / "production.csv"
    ckpt = RUN / "production.chk"

    # (checkpoint already loaded above, before STEP 3)
    # Reporters must be attached on BOTH paths -- the original code attached them
    # only when not resuming, so a resumed run wrote no trajectory at all.
    # DEFECT A fix: append=resumed.  DCDReporter defaults to append=False, so a
    # resumed run used to TRUNCATE the existing trajectory and keep only the new
    # frames.  StateDataReporter would likewise rewrite the CSV header.
    sim.reporters.append(DCDReporter(str(traj), 1000, append=resumed,
                                     enforcePeriodicBox=False))
    sim.reporters.append(StateDataReporter(
        str(log), 1000, append=resumed, step=True, time=True,
        potentialEnergy=True, temperature=True, speed=True, separator=","))
    print(f"  trajectory -> {traj.name} (appending), log -> {log.name}")

    # Seed the step counter from the context so that resuming continues from the
    # checkpoint instead of adding a further `total` steps on top of it.
    t0 = time.time()
    # DEFECT B fix: the context step counter also counts the equilibration
    # (EQUIL_PS * 1000 / TIMESTEP_FS steps).  Subtract it so `done` is the number
    # of PRODUCTION steps actually completed.
    EQUIL_STEPS = int(EQUIL_PS * 1000 / TIMESTEP_FS)
    raw_steps = int(sim.context.getStepCount()) if resumed else 0
    done = max(0, raw_steps - EQUIL_STEPS) if resumed else 0
    if resumed:
        _log(f"  context step counter {raw_steps:,} - equilibration "
             f"{EQUIL_STEPS:,} = {done:,} production steps completed")
    if resumed:
        _log(f"  resuming at step {done:,} of {total:,} "
             f"({100*done/total:.1f}%); {total-done:,} steps remaining")
        if done >= total:
            _log("  checkpoint already at or beyond the target; nothing to do")
            return 0
    try:
        while done < total:
            chunk = min(args.segment_steps, total - done)
            sim.step(chunk)
            done += chunk
            sim.saveCheckpoint(str(ckpt))
            el = time.time() - t0
            eta = (f"  ETA {(total-done)/(done/el)/60:.1f} min"
                   if el > 5 and done else "")
            _log(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  "
                 f"{el:7.1f}s  {done/el:,.0f} steps/s{eta}")
    except KeyboardInterrupt:
        print("\n  interrupted -- checkpoint already saved, safe to resume")
    except Exception as exc:            # noqa: BLE001
        print(f"\n  *** production aborted: {type(exc).__name__}: {exc}")
        try:
            sim.saveCheckpoint(str(ckpt))
            print("  emergency checkpoint written")
        except Exception:
            pass
        raise
    # remove the old inline progress print (now inside the loop)
    if False:
        el = time.time() - t0
        eta = f"  ETA {(total-done)/(done/el)/60:.1f} min" if el > 5 and done else ""
        print(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  {el:7.1f}s  "
              f"{done/el:,.0f} steps/s{eta}")

    st = sim.context.getState(getPositions=True)
    with (RUN / "final.pdb").open("w") as fh:
        PDBFile.writeFile(prot.topology, st.getPositions(), fh)
    sim.saveCheckpoint(str(ckpt))
    print("\n  final validation:")
    ok = validate("final", st.getPositions(), pairs, name2idx)
    clash_check(st.getPositions(), lig_idx, prot_idx)

    (OUT / "md_rerun_fixed.json").write_text(json.dumps({
        "ns": args.ns, "steps": done,
        "steps_per_second": done / (time.time() - t0),
        "trajectory": str(traj.relative_to(ROOT)),
        "checkpoint": str(ckpt.relative_to(ROOT)),
        "enforce_periodic_box": False,
        "restart_method": "OpenMM checkpoint (saveState/loadState)",
        "force_field": ["amber14-all.xml", "implicit/obc2.xml", "gaff-2.11.xml",
                        "folate_gaff2_corrected.xml"],
        "f6_ligand_fix": b["f6"],
        "bond_audit": b.get("bond_audit"),
        "final_geometry_valid": bool(ok),
    }, indent=1), encoding="utf-8")
    print(f"\nwrote {OUT / 'md_rerun_fixed.json'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
