#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md_rerun_audit_01_check_pilot.py -- is the 5 ns pilot MD analysis trustworthy?

The workspace contains two molecular-dynamics projects for the same nominal
system (STAT3 SH2 + folate):

  A. HF模拟-本地/ + MD/md_out/    OpenMM, AMBER14SB + GAFF2, OBC2 *implicit*
     solvent, 5 ns, protein 580-710 with ACE/NME caps.
     Reported: Cα RMSD 1.42 nm, 0 protein-ligand hydrogen bonds in 50 frames,
     ligand centre-of-mass displacement 144.9 nm.

  B. STAT3_GROMACS/run and run_2S   GROMACS, Amber99SB-ILDN + TIP3P *explicit*
     solvent, 50 ns, protein 580-688.
     Reported: Cα RMSD 3.3-3.5 Å, 1.4 hydrogen bonds per frame, ligand retained.

A displacement of 144 nm in 5 ns is not diffusion: the RMS displacement of a
free particle with D = 1e-9 m^2/s after 5 ns is sqrt(6 D t) = 5.5 nm.  This
script checks the raw coordinates of the pilot trajectory, so that the two
projects are not silently averaged into one "MD result".

It writes audit/results/pilot_md_coord_check.json and prints a verdict.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

# the directory name contains non-ASCII characters, so find it rather than
# hard-coding it (a hard-coded path in an ASCII script would be mangled)
cand = [p for p in ROOT.iterdir() if p.is_dir() and "HF" in p.name and
        (p / "md_simulation").is_dir()]
if not cand:
    raise SystemExit("FATAL: could not find the pilot MD directory")
PILOT = cand[0]
print(f"  pilot MD directory: {PILOT.name}")

import os
STAGE = Path(os.environ.get("PILOT_STAGE", r"C:\Users\Huawei\AppData\Local\Temp\pilotmd"))
dcd = STAGE / "traj.dcd" if (STAGE / "traj.dcd").exists() else PILOT / "md_simulation" / "production_trajectory_part1.dcd"
xl = STAGE / "prod.csv" if (STAGE / "prod.csv").exists() else PILOT / "md_simulation" / "production_md_part1.csv"
ref = STAGE / "ref.pdb" if (STAGE / "ref.pdb").exists() else PILOT / "md_simulation" / "ref_structure.pdb"

import mdtraj as md  # noqa: E402

res = {"pilot_directory": PILOT.name}
for p in (dcd, ref):
    print(f"  {p.name}: exists={p.exists()} size={p.stat().st_size if p.exists() else 0}")
    res[f"{p.name}_bytes"] = p.stat().st_size if p.exists() else 0

# ---- the reference structure: how many residues, is the ligand a molecule?
top = md.load(str(ref)).topology
prot = [r for r in top.residues if r.name in
        {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
         "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
         "HID", "HIE", "HIP"}]
caps = [r for r in top.residues if r.name in ("ACE", "NME", "NH2", "NMA")]
lig = [r for r in top.residues if r.name not in
       {r2.name for r2 in prot} | {"ACE", "NME", "NH2", "NMA", "HOH"}]
seq = [r.resSeq for r in prot]
print(f"  reference: {len(prot)} protein residues "
      f"({seq[0]}-{seq[-1]}), caps {[c.name for c in caps]}, "
      f"ligand-like {[(r.name, r.n_atoms) for r in lig][:4]}")
res["protein_residues"] = len(prot)
res["protein_range"] = [int(seq[0]), int(seq[-1])]
res["caps"] = [c.name for c in caps]
res["ligand_residues"] = [(r.name, int(r.n_atoms)) for r in lig]

# ---- the trajectory: coordinate sanity
tr = md.load(str(dcd), top=str(ref))
print(f"  trajectory: {tr.n_frames} frames x {tr.n_atoms} atoms")
xyz = tr.xyz
res["n_frames"] = int(tr.n_frames)
res["n_atoms"] = int(tr.n_atoms)
res["max_abs_coord_nm"] = float(np.abs(xyz).max())
res["frame_max_abs_nm"] = [float(np.abs(xyz[f]).max()) for f in range(tr.n_frames)][:10]

lig_idx = np.array([a.index for r in tr.topology.residues
                    for a in r.atoms if r.name == (lig[0].name if lig else "")])
prot_idx = np.array([a.index for r in tr.topology.residues
                     if r.name in {r2.name for r2 in prot} for a in r.atoms])
print(f"  protein atoms {len(prot_idx)}, ligand atoms {len(lig_idx)}")
if len(lig_idx) and len(prot_idx):
    com_l = xyz[:, lig_idx].mean(axis=1)
    com_p = xyz[:, prot_idx].mean(axis=1)
    d = np.linalg.norm(com_l - com_p, axis=1)
    res["ligand_to_protein_com_nm"] = {"first": float(d[0]), "last": float(d[-1]),
                                       "min": float(d.min()), "max": float(d.max())}
    print(f"  ligand-protein COM distance: first {d[0]:.2f} nm, last {d[-1]:.2f} nm, "
          f"max {d.max():.2f} nm")
    step = np.linalg.norm(np.diff(com_l, axis=0), axis=1)
    res["ligand_max_step_nm"] = float(step.max())
    print(f"  largest frame-to-frame ligand COM step: {step.max():.3f} nm")

# ---- what the reported analysis used
if xl.exists():
    lines = xl.read_text(encoding="utf-8", errors="replace").splitlines()
    res["csv_lines"] = len(lines)
    res["csv_header"] = lines[0][:200] if lines else ""
    print(f"  production_md_part1.csv: {len(lines)} lines, header {lines[0][:120]}")

OUT.joinpath("pilot_md_coord_check.json").write_text(
    json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\n  wrote {OUT / 'pilot_md_coord_check.json'}")
