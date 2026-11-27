#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
mdlib.py — shared helpers for the recovered-trajectory analysis.

Two traps this module exists to avoid:
  1. MDTraj's Cython layer cannot open non-ASCII paths -> everything is staged
     through an ASCII temp directory.
  2. PDB serial numbers are NOT contiguous (1..2134 with 2133 atoms), so
     `serial - 1` is not a valid trajectory index -> serials are mapped to
     0-based positions by order of appearance.
"""
from __future__ import annotations

import shutil
import tempfile
from collections import defaultdict, deque
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ORIG = ROOT / "audit" / "md_orig" / "md_simulation"
DEP = ROOT / "workspace_split" / "STAT3_folate_md_final.pdb"
STAGE = Path(tempfile.gettempdir()) / "dsh_traj"
STAGE.mkdir(parents=True, exist_ok=True)


def stage_trajectory() -> tuple[Path, Path]:
    dcd, top = STAGE / "traj.dcd", STAGE / "top.pdb"
    shutil.copy2(ORIG / "production_trajectory_part1.dcd", dcd)
    shutil.copy2(ORIG / "ref_structure.pdb", top)
    return dcd, top


def load_connectivity():
    """Return (serial->idx, idx->(resname, atomname, element), ligand idxs,
    protein idxs, ligand bonds (local), protein CA idxs)."""
    serial_to_idx: dict[int, int] = {}
    info: list[tuple[str, str, str]] = []
    conect: dict[int, set[int]] = defaultdict(set)
    for line in DEP.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            serial_to_idx[int(line[6:11])] = len(info)
            info.append((line[17:20].strip(), line[12:16].strip(),
                         (line[76:78].strip() or line[12:16].strip()[0])))
        elif line.startswith("CONECT"):
            p = [int(x) for x in line.split()[1:]]
            conect[p[0]].update(p[1:])

    lig = [i for i, a in enumerate(info) if a[0] == "FOL"]
    prot = [i for i, a in enumerate(info) if a[0] != "FOL"]
    lig_set = set(lig)
    pairs = sorted({tuple(sorted((serial_to_idx[i], serial_to_idx[j])))
                    for i in conect for j in conect[i]
                    if serial_to_idx.get(i) in lig_set
                    and serial_to_idx.get(j) in lig_set})
    pos = {g: k for k, g in enumerate(lig)}
    lig_bonds_local = [(pos[a], pos[b]) for a, b in pairs]
    ca = [i for i in prot if info[i][1] == "CA"]
    return info, lig, prot, lig_bonds_local, ca


def unwrap(coords: np.ndarray, bonds: list[tuple[int, int]],
           box: float) -> np.ndarray:
    """Place every atom in the image that keeps its bonds at reference length."""
    adj = defaultdict(list)
    for a, b in bonds:
        adj[a].append(b)
        adj[b].append(a)
    out = coords.copy()
    seen, q = {0}, deque([0])
    while q:
        a = q.popleft()
        for b in adj[a]:
            if b in seen:
                continue
            d = out[b] - out[a]
            d -= box * np.round(d / box)
            out[b] = out[a] + d
            seen.add(b)
            q.append(b)
    return out


def kabsch(a: np.ndarray, b: np.ndarray) -> float:
    A, B = a - a.mean(0), b - b.mean(0)
    U, S, Vt = np.linalg.svd(A.T @ B)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))
