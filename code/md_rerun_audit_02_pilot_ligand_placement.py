#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md_rerun_audit_02_pilot_ligand_placement.py -- where was the ligand?

The pilot 5 ns OpenMM run reports zero protein-ligand hydrogen bonds.  Before
calling that a scientific negative result, check the starting geometry: if the
ligand never entered the binding site, the run tested nothing.

Also re-derives the numbers quoted in md_5ns_results/md_enhanced_summary.txt
(ligand displacement 144.9 nm, binding-site distance 12.5 -> 152.9 nm) so the
discrepancy can be stated exactly.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "audit" / "results"
STAGE = Path(os.environ.get("PILOT_STAGE", r"C:\Users\Huawei\AppData\Local\Temp\pilotmd"))

import mdtraj as md  # noqa: E402

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}

tr = md.load(str(STAGE / "traj.dcd"), top=str(STAGE / "ref.pdb"))
top = tr.topology
prot = np.array([a.index for r in top.residues if r.name in AA3 for a in r.atoms
                 if a.element.symbol != "H"])
lig = np.array([a.index for r in top.residues if r.name == "FOL" for a in r.atoms
                if a.element.symbol != "H"])
print(f"  {tr.n_frames} frames, protein heavy {len(prot)}, ligand heavy {len(lig)}")

mind = []
for f in range(tr.n_frames):
    x = tr.xyz[f]
    d = np.linalg.norm(x[prot][:, None, :] - x[lig][None, :, :], axis=2) * 10.0
    mind.append(float(d.min()))
mind = np.array(mind)
print(f"  minimum protein-ligand heavy-atom distance: frame 0 = "
      f"{mind[0]:.1f} A, min over run = {mind.min():.1f} A, "
      f"last = {mind[-1]:.1f} A")

# contact count: any protein heavy atom within 4.5 A of the ligand
ncont = []
for f in range(tr.n_frames):
    x = tr.xyz[f]
    d = np.linalg.norm(x[prot][:, None, :] - x[lig][None, :, :], axis=2) * 10.0
    ncont.append(int((d < 4.5).any(axis=1).sum()))
ncont = np.array(ncont)
print(f"  protein heavy atoms within 4.5 A of the ligand: max over run "
      f"{ncont.max()}, frames with any contact {int((ncont > 0).sum())}/"
      f"{tr.n_frames}")

# distance from the ligand to the crystallographic STAT3 SH2 phosphotyrosine
# pocket cannot be defined without a reference, so report the ligand-to-protein
# centroid distance as a coarse placement metric instead
com_l = tr.xyz[:, lig].mean(axis=1)
com_p = tr.xyz[:, prot].mean(axis=1)
dcom = np.linalg.norm(com_l - com_p, axis=1) * 10.0
print(f"  ligand-to-protein centroid distance: {dcom[0]:.0f} A -> "
      f"{dcom[-1]:.0f} A")

res = {
    "n_frames": int(tr.n_frames),
    "min_heavy_distance_A": {"frame0": round(float(mind[0]), 2),
                             "min": round(float(mind.min()), 2),
                             "final": round(float(mind[-1]), 2)},
    "contacts_4p5A": {"max": int(ncont.max()),
                      "frames_with_any": int((ncont > 0).sum())},
    "ligand_protein_centroid_A": {"frame0": round(float(dcom[0]), 1),
                                  "final": round(float(dcom[-1]), 1)},
    "verdict": ("ligand never within 4.5 A of the protein"
                if ncont.max() == 0 else "ligand in contact at some point"),
}
(OUT / "pilot_md_ligand_placement.json").write_text(
    json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\n  VERDICT: {res['verdict']}")
print(f"  wrote {OUT / 'pilot_md_ligand_placement.json'}")
