#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_15_make_2S_start.py -- 路径 B：只修手性，不碰拓扑、不装任何新软件

为什么这条路成立（先讲清楚，否则看起来像在作弊）
---------------------------------------------------
GROMACS 的 .itp 里只有 atom type、电荷、键/角/二面角参数，**没有坐标、也没有
立体化学**。手性只存在于坐标文件（.gro）里。而 GAFF2 的原子类型和 Gasteiger
电荷都是由**连接关系**决定的——(2R) 和 (2S) 是镜像异构体，连接关系完全相同，
所以：

  * 原子类型逐原子相同
  * Gasteiger 电荷逐原子相同（Gasteiger 只用图，不用三维坐标）
  * 键/角/二面角参数完全相同
  * 也不存在"约束手性的 improper"（GAFF2 对 sp3 手性碳不设 improper）

也就是说 **(2R) 与 (2S) 的 folic.itp 在数值上是同一个文件**。唯一的差别在坐标。
所以修手性 = 把起始结构里配体的坐标改掉，一个字节的拓扑都不用动，
**不需要 acpype、不需要 AmberTools、不需要 antechamber/sqm**。

改坐标的做法
------------
对 Cα 做一次**精确反射**：把 CH2CH2COOH 支链 + Hα 关于平面
(Cα, N, 羧基C) 镜像。反射是等距变换，所有键长键角逐位不变，只有构型翻转；
承载结合姿态的蝶啶-PABA 刚性核心完全不动。

输出（STAT3_GROMACS/run_2S/）
-----------------------------
  start_2S.gro      只替换了配体 51 个坐标的起始结构
  em.mdp nvt.mdp npt.mdp md.mdp complex.top folic.itp posre.itp   原样复制
  run_md_2S.bat         EM -> NVT -> NPT -> 50 ns 生产
  verify_2S.txt         本脚本的验证报告
"""
from __future__ import annotations

import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "STAT3_GROMACS" / "run"
DST = ROOT / "STAT3_GROMACS" / "run_2S"
RES = ROOT / "audit" / "results"
DST.mkdir(parents=True, exist_ok=True)

ELEM = {1: "H", 6: "C", 7: "N", 8: "O"}


# --------------------------------------------------------------------------
# 1. 读拓扑
# --------------------------------------------------------------------------
def parse_itp(path: Path):
    types, atoms, bonds = {}, [], []
    section = None
    for ln in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            section = s.strip("[] ").strip().lower()
            continue
        f = s.split()
        if section == "atomtypes" and len(f) >= 6:
            types[f[0]] = int(float(f[1]))              # atomic number
        elif section == "atoms" and len(f) >= 7:
            atoms.append({"nr": int(f[0]), "type": f[1], "name": f[4],
                          "charge": float(f[6])})
        elif section == "bonds" and len(f) >= 2:
            bonds.append((int(f[0]), int(f[1])))
    return types, atoms, bonds


types, itp_atoms, itp_bonds = parse_itp(SRC / "folic.itp")
N = len(itp_atoms)
z = [types[a["type"]] for a in itp_atoms]
elems = [ELEM.get(v, "?") for v in z]
print("=" * 80)
print("1. folic.itp")
print("=" * 80)
print(f"  atoms {N}, bonds {len(itp_bonds)}, atom types {len(types)}")
print(f"  elements {dict(zip(*np.unique(elems, return_counts=True)))}")
print(f"  charge sum {sum(a['charge'] for a in itp_atoms):+.5f}")

# --------------------------------------------------------------------------
# 2. 读起始结构，取出配体坐标
# --------------------------------------------------------------------------
def read_gro(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = int(lines[1].strip())
    body = lines[2:2 + n]
    box = lines[2 + n]
    xyz = np.array([[float(ln[20:28]), float(ln[28:36]), float(ln[36:44])]
                    for ln in body], dtype=float)
    return lines, body, box, xyz


gro_name = "md.gro"
for i, a in enumerate(sys.argv):
    if a == "--from" and i + 1 < len(sys.argv):
        gro_name = sys.argv[i + 1]
gro_path = SRC / gro_name
if not gro_path.exists():
    sys.exit(f"FATAL: {gro_path} not found")
lines, body, box_line, xyz = read_gro(gro_path)
print("\n" + "=" * 80)
print("2. starting structure")
print("=" * 80)
print(f"  {gro_path.name}: {len(body)} atoms, box {box_line.strip()}")

lig_idx = [i for i, ln in enumerate(body) if ln[5:10].strip() == "FOL"]
if len(lig_idx) != N:
    sys.exit(f"FATAL: found {len(lig_idx)} FOL atoms, expected {N}")
if lig_idx != list(range(lig_idx[0], lig_idx[0] + N)):
    sys.exit("FATAL: the FOL atoms are not contiguous - atom order assumption "
             "broken")
prot_idx = [i for i in range(lig_idx[0])]
print(f"  FOL atoms: {len(lig_idx)}, indices {lig_idx[0]+1}-{lig_idx[-1]+1} "
      f"(contiguous: yes)")
print(f"  first / last atom: {body[lig_idx[0]][10:20].strip()} / "
      f"{body[lig_idx[-1]][10:20].strip()}")

L = xyz[lig_idx].copy()          # nm, itp atom order
P = xyz[prot_idx]
vals = [float(x) for x in box_line.split()]
if len(vals) >= 9:
    # GROMACS order: v1x v2y v3z v1y v2x v3y v1z v2z v3x
    v1 = np.array([vals[0], vals[3], vals[6]])
    v2 = np.array([vals[4], vals[1], vals[7]])
    v3 = np.array([vals[8], vals[5], vals[2]])
elif len(vals) == 3:
    v1, v2, v3 = (np.array([vals[0], 0, 0]), np.array([0, vals[1], 0]),
                  np.array([0, 0, vals[2]]))
else:
    sys.exit(f"FATAL: cannot parse the box line: {box_line!r}")
H = np.column_stack([v1, v2, v3])          # box vectors as columns
Hinv = np.linalg.inv(H)
print(f"  box vectors (nm):\n    v1={np.round(v1,4)}\n    v2={np.round(v2,4)}"
      f"\n    v3={np.round(v3,4)}")


def mic(d):
    """minimum-image displacement for a triclinic box (fractional rounding)"""
    s = (Hinv @ d.T).T
    s -= np.round(s)
    return (H @ s.T).T


def unwrap(pos, bonds, start=0):
    """walk the bond graph and pull every atom next to its parent"""
    adj = {k: [] for k in range(len(pos))}
    for i, j in bonds:
        adj[i - 1].append(j - 1)
        adj[j - 1].append(i - 1)
    out = pos.copy()
    seen = {start}
    stack = [start]
    n_shift = 0
    while stack:
        k = stack.pop()
        for nb in adj[k]:
            if nb in seen:
                continue
            d = mic((out[nb] - out[k])[None, :])[0]
            if np.abs(out[k] + d - out[nb]).max() > 1e-9:
                n_shift += 1
            out[nb] = out[k] + d
            seen.add(nb)
            stack.append(nb)
    return out, n_shift, len(seen)


ca_idx = [i for i in prot_idx if body[i][10:15].strip() == "CA"]
ca_xyz = xyz[ca_idx]
ca_d = np.linalg.norm(np.diff(ca_xyz, axis=0), axis=1) * 10
print(f"  protein C-alpha: {len(ca_idx)} atoms, consecutive distance "
      f"{ca_d.min():.2f}-{ca_d.max():.2f} A "
      f"({'whole' if ca_d.max() < 4.6 else 'BROKEN across PBC'})")

L_raw = L.copy()
L, n_shift, n_reach = unwrap(L, itp_bonds, start=0)
print(f"  ligand unwrap: {n_shift} atom(s) moved, {n_reach}/{N} atoms reached")
if n_reach != N:
    sys.exit("FATAL: the ligand bond graph is not connected")
bl_raw = np.array([np.linalg.norm(L_raw[i - 1] - L_raw[j - 1])
                   for i, j in itp_bonds]) * 10
bl_unw = np.array([np.linalg.norm(L[i - 1] - L[j - 1])
                   for i, j in itp_bonds]) * 10
print(f"  ligand bond lengths raw     : {bl_raw.min():.3f} - "
      f"{bl_raw.max():.3f} A")
print(f"  ligand bond lengths unwrapped: {bl_unw.min():.3f} - "
      f"{bl_unw.max():.3f} A")
n_bad = int((bl_unw > 2.0).sum())
if n_bad:
    print(f"  {n_bad} of {len(itp_bonds)} bonds are longer than 2 A after "
          f"unwrapping")
if n_bad > 2:
    Dm = np.linalg.norm(L[:, None, :] - L[None, :, :], axis=2) * 10
    np.fill_diagonal(Dm, np.inf)
    nn = Dm.min(axis=1)
    print(f"  nearest-neighbour distance inside the ligand: "
          f"{nn.min():.2f}-{nn.max():.2f} A (a real folate cannot go below "
          f"~0.95 A)")
    sys.exit(
        f"FATAL: the ligand block in {gro_name} is not a chemically valid "
        f"structure ({n_bad} bonds longer than 2 A, closest atom pair "
        f"{nn.min():.2f} A).\n"
        "  This is a real defect in the delivered starting structure, not a "
        "periodic-image artefact:\n"
        "  the atoms are collapsed onto each other, so the molecule has to be "
        "rebuilt by an energy\n"
        "  minimisation before it is a molecule at all.  Reflecting a broken "
        "structure would produce\n"
        "  nonsense.  Use --from md.gro (the equilibrated end state, whose "
        "ligand is chemically sane)\n"
        "  instead, and say so in the methods.")

# put the ligand into the protein's periodic image
shift = mic((L.mean(axis=0) - P.mean(axis=0))[None, :])[0]
L += P.mean(axis=0) + shift - L.mean(axis=0)
print(f"  ligand shifted into the protein image by "
      f"{np.round(shift, 3)} nm")

d = L[:, None, :] - P[None, :, :]
d = mic(d.reshape(-1, 3)).reshape(d.shape)
d = np.linalg.norm(d, axis=2) * 10
print(f"  min protein-ligand distance before: {d.min():.2f} A "
      f"({int((d.min(0) < 4.5).sum())} protein atoms within 4.5 A)")
bl_before = bl_unw
print(f"  ligand bond lengths before: {bl_before.min():.3f} - "
      f"{bl_before.max():.3f} A")

# --------------------------------------------------------------------------
# 3. 判断构型（RDKit）
# --------------------------------------------------------------------------
from rdkit import Chem, RDLogger                       # noqa: E402
from rdkit.Chem import AllChem, rdDetermineBonds       # noqa: E402

RDLogger.DisableLog("rdApp.*")


def build(coords):
    m = Chem.RWMol()
    conf = Chem.Conformer(N)
    for k in range(N):
        a = Chem.Atom(elems[k])
        a.SetNoImplicit(True)
        m.AddAtom(a)
        conf.SetAtomPosition(k, (float(coords[k][0] * 10),
                                 float(coords[k][1] * 10),
                                 float(coords[k][2] * 10)))
    for i, j in itp_bonds:
        m.AddBond(i - 1, j - 1, Chem.BondType.SINGLE)
    mol = m.GetMol()
    mol.AddConformer(conf)
    rdDetermineBonds.DetermineBondOrders(mol, charge=0,
                                        allowChargedFragments=False)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def cip(mol):
    cc = Chem.FindMolChiralCenters(mol, includeUnassigned=True,
                                  useLegacyImplementation=False)
    return dict(cc)


def alpha_carbon(mol):
    patt = Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C")
    hits = mol.GetSubstructMatches(patt)
    if not hits:
        sys.exit("FATAL: cannot locate the glutamate alpha carbon")
    idx = hits[0][0]
    a = mol.GetAtomWithIdx(idx)
    nbrs = list(a.GetNeighbors())
    if len(nbrs) != 4:
        sys.exit("FATAL: alpha carbon does not have four substituents")

    def is_carbonyl(b):
        return any(nb.GetSymbol() == "O" and
                   mol.GetBondBetweenAtoms(b.GetIdx(), nb.GetIdx())
                   .GetBondType() == Chem.BondType.DOUBLE
                   for nb in b.GetNeighbors())
    n_i = [b for b in nbrs if b.GetSymbol() == "N"][0].GetIdx()
    h_i = [b for b in nbrs if b.GetSymbol() == "H"][0].GetIdx()
    carb = [b for b in nbrs if b.GetSymbol() == "C"]
    cco = [b for b in carb if is_carbonyl(b)][0].GetIdx()
    cbe = [b for b in carb if not is_carbonyl(b)][0].GetIdx()
    return idx, n_i, cco, cbe, h_i


def triple_sign(mol):
    ca, n_i, cco, cbe, h_i = alpha_carbon(mol)
    conf = mol.GetConformer()
    p = np.array([list(conf.GetAtomPosition(k))
                  for k in (ca, n_i, cco, cbe, h_i)])
    u = p[1:] - p[0]
    return float(np.linalg.det(np.stack([u[0] - u[3], u[1] - u[3],
                                        u[2] - u[3]])))


REF_S = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
         "C(=O)NC(=N3)N")
ref = Chem.AddHs(Chem.MolFromSmiles(REF_S))
AllChem.EmbedMolecule(ref, randomSeed=0xF00D)
AllChem.MMFFOptimizeMolecule(ref)
Chem.AssignStereochemistryFrom3D(ref)
ref_sign = triple_sign(ref)

print("\n" + "=" * 80)
print("3. configuration before the fix")
print("=" * 80)
print(f"  reference (2S) triple product: {ref_sign:+.4f}")
mol0 = build(L)
cc0 = cip(mol0)
key0 = Chem.InchiToInchiKey(Chem.MolToInchi(mol0))
sgn0 = triple_sign(mol0)
print(f"  CIP {cc0}   InChIKey {key0}")
print(f"  triple product {sgn0:+.4f}  ratio {sgn0/ref_sign:+.2f}")

if key0.endswith("LBPRGKRZSA-N"):
    print("  already (2S) - nothing to do")
    out_xyz = L
    verdict = "already (2S)"
elif key0.endswith("GFCCVEGCSA-N"):
    verdict = "(2R) -> (2S)"
    print("  (2R) confirmed - applying the reflection")

    ca, n_i, cco, cbe, h_i = alpha_carbon(mol0)
    # 支链 = 从 Cβ 出发、不经过 Cα 能到达的所有原子
    adj = {k: [] for k in range(N)}
    for i, j in itp_bonds:
        adj[i - 1].append(j - 1)
        adj[j - 1].append(i - 1)
    seen, stack = {cbe}, [cbe]
    while stack:
        k = stack.pop()
        for nb in adj[k]:
            if nb == ca or nb in seen:
                continue
            seen.add(nb)
            stack.append(nb)
    move = sorted(seen | {h_i})
    print(f"  reflecting {len(move)} atoms through the (Ca, N, Ccarboxyl) plane")

    A = L[ca] * 10
    normal = np.cross(L[n_i] * 10 - A, L[cco] * 10 - A)
    normal /= np.linalg.norm(normal)
    out_xyz = L.copy()
    Q = L[move] * 10
    Q = Q - 2.0 * np.outer((Q - A) @ normal, normal)
    out_xyz[move] = Q / 10.0
else:
    sys.exit(f"FATAL: unrecognised InChIKey {key0}")

mol1 = build(out_xyz)
cc1 = cip(mol1)
key1 = Chem.InchiToInchiKey(Chem.MolToInchi(mol1))
sgn1 = triple_sign(mol1)
print("\n" + "=" * 80)
print("4. configuration after the fix")
print("=" * 80)
print(f"  CIP {cc1}   InChIKey {key1}")
print(f"  triple product {sgn1:+.4f}  ratio {sgn1/ref_sign:+.2f}")
if not key1.endswith("LBPRGKRZSA-N"):
    sys.exit("FATAL: the result is not natural (2S) folic acid")
print("  OK: natural (2S) folic acid")

# ---------------------------------------------------------------- isometry
bl_after = np.array([np.linalg.norm(out_xyz[i - 1] - out_xyz[j - 1])
                     for i, j in itp_bonds]) * 10
dd = float(np.abs(bl_after - bl_before).max())
print(f"\n  bond lengths after: {bl_after.min():.3f} - {bl_after.max():.3f} A")
print(f"  max |bond length change| = {dd:.2e} A  (must be ~0: a reflection is "
      f"an isometry)")

# ------------------------------------------------------------- steric check
d2 = out_xyz[:, None, :] - P[None, :, :]
d2 = mic(d2.reshape(-1, 3)).reshape(d2.shape)
d2 = np.linalg.norm(d2, axis=2) * 10
print(f"\n  min protein-ligand distance after: {d2.min():.2f} A "
      f"({int((d2.min(0) < 4.5).sum())} protein atoms within 4.5 A)")
if d2.min() < 1.2:
    print("  WARNING: severe overlap introduced - the minimisation must fix it;")
    print("           consider a short restrained EM before the normal EM")

# ---------------------------------------------------------------- write gro
# Reflecting 11 atoms puts some of them where a water molecule already sits.
# Those overlaps are what makes a first minimisation blow up if left alone, and
# removing a dozen waters out of 5,677 (0.2%) is a smaller change to the system
# than relying on the minimiser to untangle them.
def clashing_water(lig_pos, body, xyz, H, Hinv, cutoff_A=2.2):
    solv = [i for i, ln in enumerate(body) if ln[5:10].strip() == "SOL"]
    groups, cur, last = [], [], None
    for i in solv:
        rn = body[i][0:5]
        if last is not None and rn != last and cur:
            groups.append(cur)
            cur = []
        cur.append(i)
        last = rn
    if cur:
        groups.append(cur)
    drop = []
    for g in groups:
        d = lig_pos[:, None, :] - xyz[g][None, :, :]
        d = np.linalg.norm(mic(d.reshape(-1, 3)), axis=1) * 10
        if d.min() < cutoff_A:
            drop.extend(g)
    return drop


dropped = clashing_water(out_xyz, body, xyz, H, Hinv)
keep = np.ones(len(body), dtype=bool)
keep[dropped] = False
body2 = [ln for ln, k in zip(body, keep) if k]
n_drop_mol = len(dropped) // 3
print(f"\n  water molecules overlapping the reflected ligand: {n_drop_mol} "
      f"(< 2.2 A) -> removed")
print(f"  atoms {len(body)} -> {len(body2)}")

lig_new = [i for i, ln in enumerate(body2) if ln[5:10].strip() == "FOL"]
assert len(lig_new) == N
new_lines = list(lines)
new_lines[1] = f"{len(body2):>5d}"
for k, ln in enumerate(body2):
    new_lines[2 + k] = ln
for k, gi in enumerate(lig_new):
    old = body2[gi]
    new_lines[2 + gi] = (old[:20] +
                         f"{out_xyz[k][0]:8.3f}{out_xyz[k][1]:8.3f}"
                         f"{out_xyz[k][2]:8.3f}" + old[44:])
tail = lines[2 + len(body):]
out_lines = new_lines[:2 + len(body2)] + tail
gro_out = DST / "start_2S.gro"
with open(gro_out, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\n".join(out_lines) + "\n")
print(f"  wrote {gro_out}")

n_changed = sum(1 for k, gi in enumerate(lig_new)
                if new_lines[2 + gi] != body2[gi])
print(f"  ligand lines changed: {n_changed} of {N}")

# ------------------------------------------------------------ copy the rest
for f in ("em.mdp", "nvt.mdp", "npt.mdp", "md.mdp", "complex.top",
          "folic.itp", "posre.itp"):
    s = SRC / f
    if s.exists():
        shutil.copy2(s, DST / f)
        print(f"  copied {f}")

# the removed waters must also disappear from [ molecules ]
if n_drop_mol:
    top_path = DST / "complex.top"
    txt = top_path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"^\[\s*molecules\s*\]\s*$", txt, re.M)
    if m:
        head, tail_top = txt[:m.end()], txt[m.end():]
        mm = re.search(r"^(\s*SOL\s+)(\d+)(\s*)$", tail_top, re.M)
        if not mm:
            sys.exit("FATAL: cannot find the SOL line in [ molecules ]")
        new_n = int(mm.group(2)) - n_drop_mol
        tail_top = (tail_top[:mm.start()] + f"{mm.group(1)}{new_n}"
                    + mm.group(3) + tail_top[mm.end():])
        top_path.write_text(head + tail_top, encoding="utf-8")
        print(f"  complex.top: SOL {mm.group(2)} -> {new_n}")
    else:
        sys.exit("FATAL: cannot find [ molecules ] in complex.top")

# --------------------------------------------------------------------- bat
bat = """@echo off
REM ============================================================
REM  (2S)-folate re-run.  Same topology, same protocol, same GROMACS.
REM  The ONLY change is the ligand configuration in the starting
REM  structure: start_2S.gro.
REM  Expected wall time on the same machine that took 73 h for 50 ns last
REM  time: about 3 days.  Production is checkpointed, so if it dies just
REM  run this file again and it resumes from md.cpi instead of restarting.
REM
REM  Topology (complex.top / folic.itp) is byte-identical to the old run,
REM  which is correct because GAFF2 atom types and Gasteiger charges depend
REM  on connectivity only, and a mirror image has the same connectivity.
REM ============================================================
setlocal
set GMX=%~dp0..\\gromacs\\bin\\gmx.exe
set GMXLIB=%~dp0..\\gromacs\\share\\gromacs\\top
cd /d %~dp0

if not exist "%GMX%" (
    echo [ERROR] gmx.exe not found at "%GMX%"
    pause
    exit /b 1
)

echo [1/4] Energy minimization ...
"%GMX%" grompp -f em.mdp -c start_2S.gro -p complex.top -o em.tpr -maxwarn 5
if errorlevel 1 goto :err
"%GMX%" mdrun -deffnm em -nt %NUMBER_OF_PROCESSORS%
if errorlevel 1 goto :err
findstr /C:"converged to Fmax" em.log >nul 2>&1
if errorlevel 1 (
    echo [WARN] EM did not report "converged to Fmax" - inspect em.log.
    echo        GROMACS returns 0 even when the minimiser stops on nsteps,
    echo        so this warning is the only signal.  Production is still
    echo        started; if em.log shows LINCS warnings, stop and fix it.
)

echo [2/4] NVT equilibration (100 ps) ...
"%GMX%" grompp -f nvt.mdp -c em.gro -r em.gro -p complex.top -o nvt.tpr -maxwarn 5
if errorlevel 1 goto :err
"%GMX%" mdrun -deffnm nvt -nt %NUMBER_OF_PROCESSORS%
if errorlevel 1 goto :err

echo [3/4] NPT equilibration (100 ps) ...
"%GMX%" grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p complex.top -o npt.tpr -maxwarn 5
if errorlevel 1 goto :err
"%GMX%" mdrun -deffnm npt -nt %NUMBER_OF_PROCESSORS%
if errorlevel 1 goto :err

echo [4/4] Production MD (50 ns) ...
"%GMX%" grompp -f md.mdp -c npt.gro -t npt.cpt -p complex.top -o md.tpr -maxwarn 5
if errorlevel 1 goto :err
"%GMX%" mdrun -deffnm md -cpi md.cpi -append -nt %NUMBER_OF_PROCESSORS%
if errorlevel 1 goto :err

echo.
echo ============ ALL DONE ============
echo Verify the result FIRST (chirality must be S):
echo    python -X utf8 audit/scripts/md50_16_check_gro.py --gro STAT3_GROMACS/run_2S/md.gro --itp STAT3_GROMACS/run_2S/folic.itp
if errorlevel 1 echo    ^^^^ FAILED - do not use this trajectory
echo =================================
pause
exit /b 0

:err
echo.
echo [ERROR] A step failed. See the log above.
pause
exit /b 1
"""
with open(DST / "run_md_2S.bat", "w", encoding="utf-8", newline="\r\n") as fh:
    fh.write(bat)
print(f"  wrote {DST / 'run_md_2S.bat'}")

# ------------------------------------------------------------------ report
rep = f"""path B verification: chirality-only correction
=============================================

source structure : {gro_path.name} ({len(body)} atoms, box {box_line.strip()})
output structure : {gro_out.name}
topology         : complex.top / folic.itp  (COPIED UNCHANGED)

why the topology can be reused
  .itp files carry atom types, charges and bonded parameters, not coordinates
  and not stereochemistry.  GAFF2 atom types and Gasteiger charges are derived
  from connectivity, and (2R)/(2S) folate have identical connectivity.
  GAFF2 places no chirality-enforcing improper on an sp3 carbon either.
  Therefore the (2R) and (2S) ligand topologies are numerically the same file,
  and correcting the enantiomer needs no re-parameterisation, no acpype and no
  AmberTools.

what was changed
  The CH2CH2COOH branch plus H-alpha were reflected through the plane
  (C-alpha, N, carboxyl-C).  A reflection is an isometry, so every bond length
  and angle is preserved exactly and only the configuration flips; the rigid
  pteroyl-PABA core that carries the binding pose was not touched.

configuration
  before : CIP {cc0}  InChIKey {key0}  triple product {sgn0:+.4f}
  after  : CIP {cc1}  InChIKey {key1}  triple product {sgn1:+.4f}
  reference (2S) triple product {ref_sign:+.4f}
  verdict: {verdict}

geometry
  max |bond-length change|      : {dd:.2e} A  (0 = isometry confirmed)
  ligand bond lengths after     : {bl_after.min():.3f} - {bl_after.max():.3f} A
  min protein-ligand distance
      before                    : {d.min():.2f} A
      after                     : {d2.min():.2f} A
  protein atoms within 4.5 A
      before / after            : {int((d.min(0) < 4.5).sum())} / {int((d2.min(0) < 4.5).sum())}

limitation to state in the methods
  The ligand still carries Gasteiger charges (unchanged from the previous run).
  That is the weakness of path B: AM1-BCC is the expected standard for a GAFF2
  ligand, and folate is polar enough that the difference matters for the
  electrostatics.  Say so explicitly.
"""
with open(DST / "verify_2S.txt", "w", encoding="utf-8", newline="\n") as fh:
    fh.write(rep)
print(f"  wrote {DST / 'verify_2S.txt'}")

summary = {
    "source_gro": str(gro_path.relative_to(ROOT)),
    "output_gro": str(gro_out.relative_to(ROOT)),
    "topology_changed": False,
    "n_atoms_total": len(body),
    "n_ligand_atoms": N,
    "ligand_residue": "FOL",
    "cip_before": {str(k): v for k, v in cc0.items()},
    "cip_after": {str(k): v for k, v in cc1.items()},
    "inchikey_before": key0,
    "inchikey_after": key1,
    "triple_product_before": sgn0,
    "triple_product_after": sgn1,
    "triple_reference_2S": ref_sign,
    "verdict": verdict,
    "max_bond_length_change_A": dd,
    "min_pl_distance_A": {"before": float(d.min()), "after": float(d2.min())},
    "contacts_4p5A": {"before": int((d.min(0) < 4.5).sum()),
                      "after": int((d2.min(0) < 4.5).sum())},
    "ligand_lines_changed": n_changed,
    "waters_removed": n_drop_mol,
    "n_atoms_out": len(body2),
    "charge_model": "Gasteiger (unchanged) - path B limitation",
}
(RES / "md50_pathB_2S.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"  wrote {RES / 'md50_pathB_2S.json'}")
print("\ndone - run STAT3_GROMACS/run_2S/run_md_2S.bat on the remote machine")
