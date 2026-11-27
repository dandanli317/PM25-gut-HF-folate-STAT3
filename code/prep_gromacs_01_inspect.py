#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
prep_gromacs_01_inspect.py — inspect what the delivered MD gives us for a
GROMACS re-run.

Questions answered
------------------
1. Is the protein capped (ACE/NME) or does it have free termini?  This decides
   how pdb2gmx must be called.
2. What are the ligand atom names / elements / coordinates?
3. What is the protein-ligand geometry at frame 0 (the pose we would inherit)?
4. Is the pose physically sane, or does it need relaxation before production?
"""
from __future__ import annotations

import json
import shutil
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
OUT = ROOT / "audit" / "results"
STAGE = Path(tempfile.gettempdir()) / "gm_prep"
STAGE.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

import mdtraj as md  # noqa: E402

for n in ("final.pdb", "trajectory.dcd"):
    shutil.copy2(SRC / n, STAGE / n)

# ---- first frame: this is the pose the re-run would start from -----------
traj = md.load_dcd(str(STAGE / "trajectory.dcd"), top=str(STAGE / "final.pdb"),
                   frame=0)
top = traj.topology
res_by_chain = {}
for r in top.residues:
    res_by_chain.setdefault(r.chain.index, []).append(r)

print("=" * 88)
print("1. chains and termini")
print("=" * 88)
for ci, residues in res_by_chain.items():
    prot = [r for r in residues if r.name not in ("HOH", "UNK", "NA", "CL")]
    if not prot:
        print(f"  chain {ci}: no protein residues (water/ion/ligand only)")
        continue
    print(f"  chain {ci}: {len(prot)} protein residues")
    print(f"    first 3: {[(r.name, r.resSeq) for r in prot[:3]]}")
    print(f"    last 3 : {[(r.name, r.resSeq) for r in prot[-3:]]}")
    capped_n = prot[0].name in ("ACE", "NME")
    capped_c = prot[-1].name in ("ACE", "NME")
    print(f"    N-terminus capped: {capped_n}   C-terminus capped: {capped_c}")

# ---- ligand details -------------------------------------------------------
lig_sel = np.asarray(top.select("resname UNK"), dtype=int)
lig_res = [r for r in top.residues if r.name == "UNK"]
print("\n" + "=" * 88)
print("2. ligand")
print("=" * 88)
print(f"  residue name : UNK   atoms: {len(lig_sel)}")
elems = Counter(top.atom(i).element.symbol for i in lig_sel)
print(f"  elements     : {dict(elems)}")
print("  atom names   :")
names = [top.atom(i).name for i in lig_sel]
for k in range(0, len(names), 10):
    print("    " + " ".join(f"{n:>4}" for n in names[k:k + 10]))

# ---- geometry ------------------------------------------------------------
prot_sel = np.asarray(top.select("not water and not resname NA CL and "
                                 "not resname UNK"), dtype=int)
xyz = traj.xyz[0]
box = traj.unitcell_lengths[0][0] if traj.unitcell_lengths is not None else None
d = xyz[lig_sel][:, None, :] - xyz[prot_sel][None, :, :]
if box:
    d -= box * np.round(d / box)
dm = np.linalg.norm(d, axis=2)
print("\n" + "=" * 88)
print("3. protein-ligand geometry at frame 0")
print("=" * 88)
print(f"  protein atoms: {len(prot_sel)}")
print(f"  minimum distance        : {dm.min()*10:.2f} A")
print(f"  protein atoms < 2.5 A   : {int((dm.min(0) < 0.25).sum())}")
print(f"  protein atoms < 3.0 A   : {int((dm.min(0) < 0.30).sum())}")
print(f"  protein atoms < 4.5 A   : {int((dm.min(0) < 0.45).sum())}")
pairs = np.argwhere(dm < 0.25)
print(f"  close-contact pairs (<2.5 A): {len(pairs)}")
if len(pairs):
    seen = set()
    for li, pi in pairs[:12]:
        res = top.atom(prot_sel[pi]).residue
        key = (top.atom(lig_sel[li]).name, f"{res.name}{res.resSeq}",
               top.atom(prot_sel[pi]).name)
        if key in seen:
            continue
        seen.add(key)
        print(f"    ligand {key[0]:>5} -- {key[1]:>8} {key[2]:>5}  "
              f"{dm[li, pi]*10:.2f} A")

summary = {
    "n_protein_residues": sum(1 for r in top.residues
                              if r.name not in ("HOH", "UNK", "NA", "CL")),
    "n_protein_atoms": int(len(prot_sel)),
    "n_ligand_atoms": int(len(lig_sel)),
    "ligand_elements": dict(elems),
    "ligand_atom_names": names,
    "box_nm": float(box) if box else None,
    "min_pl_distance_A": float(dm.min() * 10),
    "protein_atoms_under_2p5A": int((dm.min(0) < 0.25).sum()),
    "protein_atoms_under_3A": int((dm.min(0) < 0.30).sum()),
    "protein_atoms_under_4p5A": int((dm.min(0) < 0.45).sum()),
}
(OUT / "gromacs_prep_inspect.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {OUT / 'gromacs_prep_inspect.json'}")
