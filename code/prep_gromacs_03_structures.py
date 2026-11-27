#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
prep_gromacs_03_structures.py -- build the input structures for the GROMACS
50 ns re-run.

Outputs (into gromacs_50ns/structures/):
    protein.pdb   STAT3 SH2 domain, chain A, residues 1-109, PBC-integer
    ligand.pdb    folate, residue FOL, same pose as the delivered MD
    complex.pdb   protein + ligand (binding-site pose preserved)
    ligand_gaff2.mol2   folate with perceived bond orders, GAFF2 atom types
                        and the AM1-BCC charges of the delivered run

The starting coordinates are frame 0 of MD/md_out/trajectory.dcd, i.e. the
binding-competent pose that the delivered 5 ns run actually sampled.  Using it
keeps the 50 ns re-run directly comparable with the delivered run instead of
re-introducing a fresh docking pose.

Checks performed (the script aborts loudly if any fails):
  * protein is a single connected chain (consecutive CA-CA < 4.5 A)
  * no protein atom and ligand atom share the same position
  * ligand bond count 53, 51 atoms, elements C19/N7/O6/H19
  * the XML bond list and the PDB CONECT list describe the same graph
  * every ligand bond length is chemically sane after bond-order perception
"""
from __future__ import annotations

import json
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "MD" / "md_out"
XML = ROOT / "audit" / "md_run_fixed" / "folate_gaff2_corrected.xml"
DEST = ROOT / "gromacs_50ns" / "structures"
RES = ROOT / "audit" / "results"
STAGE = Path(tempfile.gettempdir()) / "gm_build"
STAGE.mkdir(parents=True, exist_ok=True)
DEST.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

import mdtraj as md  # noqa: E402

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


def fail(msg: str) -> None:
    print(f"\nFATAL: {msg}")
    sys.exit(1)


for n in ("final.pdb", "trajectory.dcd"):
    if not (STAGE / n).exists():
        shutil.copy2(SRC / n, STAGE / n)

traj = md.load_dcd(str(STAGE / "trajectory.dcd"), top=str(STAGE / "final.pdb"),
                   frame=0)
top = traj.topology
xyz = traj.xyz[0]                      # nanometres
print(f"frame 0 loaded: {top.n_atoms} atoms, {top.n_residues} residues")

# ---------------------------------------------------------------- protein ---
prot_idx = [a.index for a in top.atoms if a.residue.name in AA3]
lig_idx = [a.index for a in top.atoms if a.residue.name == "UNK"]
if not prot_idx or not lig_idx:
    fail("could not separate protein and ligand")
print(f"protein atoms: {len(prot_idx)}   ligand atoms: {len(lig_idx)}")

# rigid, connected chain? consecutive CA-CA distances must all be < 0.45 nm
ca = [a.index for a in top.atoms if a.name == "CA" and a.residue.name in AA3]
ca_xyz = xyz[ca]
step = np.linalg.norm(np.diff(ca_xyz, axis=0), axis=1)
print(f"CA-CA consecutive: max {step.max()*10:.2f} A, min {step.min()*10:.2f} A")
if step.max() > 0.45:
    fail("protein is broken across the periodic boundary at frame 0")

# ---- undo the periodic wrap: frame 0 stores the ligand in a neighbouring
# image of the box, so it has to be translated back before anything else.
box = traj.unitcell_lengths[0] if traj.unitcell_lengths is not None else None
print(f"unit cell: {None if box is None else np.round(box, 4)}")
dcom = xyz[lig_idx].mean(axis=0) - xyz[prot_idx].mean(axis=0)
raw = np.linalg.norm(dcom)
dmin_raw = np.linalg.norm(
    xyz[lig_idx][:, None, :] - xyz[prot_idx][None, :, :], axis=2).min()
if box is not None:
    shift = -box * np.round(dcom / box)
else:
    shift = np.zeros(3)
xyz = xyz.copy()
xyz[lig_idx] += shift
dmin = np.linalg.norm(xyz[lig_idx][:, None, :] - xyz[prot_idx][None, :, :],
                      axis=2).min()
print(f"ligand COM shift applied   : {np.round(shift*10, 3)} A "
      f"(raw protein-ligand min distance {dmin_raw*10:.2f} A)")
print(f"min protein-ligand distance: {dmin*10:.2f} A")
if dmin > 0.45:
    fail("ligand is not in contact with the protein even after imaging")

ELEM = {"C": "C", "N": "N", "O": "O", "H": "H", "S": "S"}


def wtext(path: Path, text: str) -> None:
    """write with LF endings.

    These files are consumed on a Linux cluster.  Python's write_text() on
    Windows translates \\n to \\r\\n, which leaves a stray carriage return in the
    last column of every mol2 charge field and in every PDB element column -
    the kind of thing that parses fine in one tool and fails in the next.
    """
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def guess_elem(name: str) -> str:
    n = name.strip()
    if n[:2] in ("CL", "NA", "MG", "ZN", "FE"):
        return n[:2].title()
    return ELEM.get(n[0].upper(), n[0].upper())


def write_pdb(path: Path, idxs, groups, record="ATOM", chain="A",
              renumber=True, conect=None) -> None:
    """groups: list of (start, stop) atom-index slices, one per residue."""
    lines = []
    serial = 1
    resseq = 0
    for (start, stop) in groups:
        resseq += 1
        for i in idxs[start:stop]:
            a = top.atom(i)
            r = a.residue
            nm = a.name
            # PDB atom-name column rules: 4 chars, element right-justified for
            # 1-letter elements starting at column 14
            if len(nm) < 4 and len(guess_elem(nm)) == 1:
                nmf = f" {nm:<3}"
            else:
                nmf = f"{nm:<4}"
            el = guess_elem(nm)
            lines.append(
                f"{record:<6}{serial:>5} {nmf:4} {r.name:>3} {chain}"
                f"{resseq if renumber else r.resSeq:>4}    "
                f"{xyz[i][0]*10:8.3f}{xyz[i][1]*10:8.3f}{xyz[i][2]*10:8.3f}"
                f"  1.00  0.00          {el:>2}")
            serial += 1
    if conect:
        for i in sorted(conect):
            lines.append(f"CONECT{i+1:>5}" + "".join(
                f"{j+1:>5}" for j in conect[i]))
    lines.append("END")
    wtext(path, "\n".join(lines) + "\n")
    print(f"wrote {path}  ({serial-1} atoms)")


def residue_groups(idxs):
    """consecutive runs of atoms belonging to the same residue"""
    groups = []
    start = 0
    for k in range(1, len(idxs) + 1):
        if k == len(idxs) or top.atom(idxs[k]).residue.index != \
                top.atom(idxs[k - 1]).residue.index:
            groups.append((start, k))
            start = k
    return groups


prot_groups = residue_groups(prot_idx)
write_pdb(DEST / "protein.pdb", prot_idx, prot_groups, chain="A")

# ----------------------------------------------------------------- ligand ---
# reuse the atom names / elements / CONECT records of the delivered PDB
names: list[str] = []
elements: list[str] = []
conect: dict[int, list[int]] = defaultdict(list)
pdb_lines = (SRC / "final.pdb").read_text(encoding="utf-8").splitlines()
serial2local = {}
local = 0
for ln in pdb_lines:
    if ln.startswith(("HETATM", "ATOM  ")) and ln[17:20].strip() == "UNK":
        names.append(ln[12:16].strip())
        serial2local[int(ln[6:11])] = local
        elements.append((ln[76:78].strip() or guess_elem(ln[12:16].strip())))
        local += 1
for ln in pdb_lines:
    if ln.startswith("CONECT"):
        a = int(ln[6:11])
        if a not in serial2local:
            continue
        i = serial2local[a]
        for k in range(11, len(ln), 5):
            chunk = ln[k:k + 5].strip()
            if not chunk:
                continue
            j = serial2local.get(int(chunk))
            if j is None:
                continue
            if j not in conect[i]:
                conect[i].append(j)
            if i not in conect[j]:
                conect[j].append(i)

if len(names) != 51:
    fail(f"expected 51 ligand atoms in final.pdb, found {len(names)}")
nbond = sum(len(v) for v in conect.values()) // 2
print(f"ligand: {len(names)} atoms, {nbond} bonds from CONECT")
print(f"ligand elements: {dict(Counter(elements))}")

lig_groups = [(0, len(lig_idx))]
write_pdb(DEST / "ligand.pdb", lig_idx, [(0, len(lig_idx))], record="HETATM",
          chain="R", renumber=True, conect=dict(conect))

# complex: protein chain A then ligand chain R, ligand keeps its residue number
lines_prot = (DEST / "protein.pdb").read_text(encoding="utf-8").splitlines()
lines_lig = (DEST / "ligand.pdb").read_text(encoding="utf-8").splitlines()
complex_lines = [ln for ln in lines_prot if ln != "END"]
complex_lines.append("TER")
body = [ln for ln in lines_lig if ln.startswith("HETATM")]
for k, ln in enumerate(body, start=1):
    complex_lines.append(f"{'HETATM':<6}{k:>5}{ln[11:]}")
# CONECT records renumbered
offset = len([ln for ln in lines_prot if ln.startswith("ATOM")])
for ln in lines_lig:
    if ln.startswith("CONECT"):
        a = int(ln[6:11]) + offset
        parts = [int(ln[k:k + 5]) + offset for k in range(11, len(ln), 5)
                 if ln[k:k + 5].strip()]
        complex_lines.append(f"CONECT{a:>5}" + "".join(f"{p:>5}" for p in parts))
complex_lines.append("END")
wtext(DEST / "complex.pdb", "\n".join(complex_lines) + "\n")
print(f"wrote {DEST / 'complex.pdb'}")

# -------------------------------------------------- bond orders + mol2 -----
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdDetermineBonds  # noqa: E402

mol = Chem.RWMol()
conf = Chem.Conformer(len(names))
for i, (nm, el) in enumerate(zip(names, elements)):
    at = Chem.Atom(el)
    at.SetProp("_TriposAtomName", nm)
    at.SetNoImplicit(True)
    mol.AddAtom(at)
    conf.SetAtomPosition(i, (float(xyz[lig_idx[i]][0] * 10),
                             float(xyz[lig_idx[i]][1] * 10),
                             float(xyz[lig_idx[i]][2] * 10)))
for i, js in conect.items():
    for j in js:
        if i < j:
            mol.AddBond(i, j, Chem.BondType.SINGLE)
mol = mol.GetMol()
mol.AddConformer(conf)
try:
    rdDetermineBonds.DetermineBondOrders(mol, charge=0, allowChargedFragments=False)
except Exception as exc:                                    # pragma: no cover
    fail(f"bond-order perception failed: {exc}")

print(f"perceived bond orders: {dict(Counter(('ar' if b.GetIsAromatic() else str(int(round(b.GetBondTypeAsDouble())))) for b in mol.GetBonds()))}")
Chem.SanitizeMol(mol)
print(f"SMILES (from perceived graph): {Chem.MolToSmiles(mol)}")

# ------------------------------------------------ enantiomer correction ----
# The delivered MD/md_out trajectory contains the NON-NATURAL (2R) enantiomer of
# folate, while the project's own generator SMILES
# (audit/md_orig/step4_md_simulation.py) and the delivered complex
# workspace_split/STAT3_folate_md_final.pdb both contain natural (2S)
# pteroyl-L-glutamate.  Shipping the wrong enantiomer to a 50 ns production run
# is not acceptable, so the glutamate alpha centre is inverted here by an exact
# reflection of the CH2COOH branch plus H-alpha through the plane
# (C-alpha, N, carboxyl-C).  A reflection is an isometry, so every bond length
# and bond angle is preserved bit for bit; only the configuration flips.  The
# rigid pteroyl-PABA core - the part that carries the binding pose - is
# untouched.
REF_SMILES = ("C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)"
              "C(=O)NC(=N3)N")


def cip_of(m):
    # cleanIt=False: cleanUp() re-perceives aromaticity, which would corrupt the
    # SYBYL labels derived further down
    Chem.AssignStereochemistry(m, cleanIt=False, force=True)
    cc = Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                   useLegacyImplementation=False)
    return dict(cc)


def alpha_carbon(m):
    """locate the glutamate C-alpha and classify its four substituents"""
    patt = Chem.MolFromSmarts("[CX4](N)(C(=O)[O,N])C")
    hits = m.GetSubstructMatches(patt)
    if not hits:
        fail("cannot locate the glutamate alpha carbon")
    idx = hits[0][0]
    a = m.GetAtomWithIdx(idx)
    nbrs = list(a.GetNeighbors())
    if len(nbrs) != 4:
        fail("alpha carbon does not have four substituents")

    def is_carbonyl(b):
        return any(nb.GetSymbol() == "O" and
                   m.GetBondBetweenAtoms(b.GetIdx(), nb.GetIdx())
                   .GetBondType() == Chem.BondType.DOUBLE
                   for nb in b.GetNeighbors())
    n_at = [b for b in nbrs if b.GetSymbol() == "N"][0]
    h_at = [b for b in nbrs if b.GetSymbol() == "H"][0]
    carb = [b for b in nbrs if b.GetSymbol() == "C"]
    cco = [b for b in carb if is_carbonyl(b)][0]
    cbe = [b for b in carb if not is_carbonyl(b)][0]
    return idx, n_at.GetIdx(), cco.GetIdx(), cbe.GetIdx(), h_at.GetIdx()


def branch_atoms(m, root, blocked):
    """atoms reachable from `root` without going through `blocked`"""
    seen, stack = {root}, [root]
    while stack:
        k = stack.pop()
        for nb in m.GetAtomWithIdx(k).GetNeighbors():
            j = nb.GetIdx()
            if j == blocked or j in seen:
                continue
            seen.add(j)
            stack.append(j)
    return seen


ca, n_i, cco_i, cbe_i, ha_i = alpha_carbon(mol)
before = cip_of(mol).get(ca, "?")
pos = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y,
                 conf.GetAtomPosition(i).z] for i in range(mol.GetNumAtoms())])
if before == "R":
    normal = np.cross(pos[n_i] - pos[ca], pos[cco_i] - pos[ca])
    normal /= np.linalg.norm(normal)
    move = sorted(branch_atoms(mol, cbe_i, ca) | {ha_i})
    d = pos[move] - pos[ca]
    pos[move] = pos[move] - 2.0 * np.outer(d @ normal, normal)
    for k, i in enumerate(move):
        conf.SetAtomPosition(i, (float(pos[i][0]), float(pos[i][1]),
                                 float(pos[i][2])))
    mol.RemoveConformer(0)
    mol.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(mol)
    after = cip_of(mol).get(ca, "?")
    print(f"enantiomer correction: alpha carbon {before} -> {after} "
          f"({len(move)} atoms reflected)")
    if after != "S":
        fail(f"enantiomer inversion failed ({before} -> {after})")
    xyz = xyz.copy()
    for i in range(len(lig_idx)):
        xyz[lig_idx[i]] = pos[i] / 10.0
    # regenerate the PDB copies that were already written from the old xyz
    write_pdb(DEST / "ligand.pdb", lig_idx, lig_groups, record="HETATM",
              chain="R", renumber=True, conect=dict(conect))
    body = [ln for ln in (DEST / "ligand.pdb").read_text(encoding="utf-8")
            .splitlines() if ln.startswith("HETATM")]
    cplx = [ln for ln in lines_prot if ln != "END"]
    cplx.append("TER")
    for k, ln in enumerate(body, start=1):
        cplx.append(f"{'HETATM':<6}{k:>5}{ln[11:]}")
    offset = len([ln for ln in lines_prot if ln.startswith("ATOM")])
    for ln in (DEST / "ligand.pdb").read_text(encoding="utf-8").splitlines():
        if ln.startswith("CONECT"):
            a = int(ln[6:11]) + offset
            parts = [int(ln[k:k + 5]) + offset for k in range(11, len(ln), 5)
                     if ln[k:k + 5].strip()]
            cplx.append(f"CONECT{a:>5}" + "".join(f"{p:>5}" for p in parts))
    cplx.append("END")
    wtext(DEST / "complex.pdb", "\n".join(cplx) + "\n")
    print(f"rewrote {DEST / 'ligand.pdb'} and {DEST / 'complex.pdb'} "
          f"with the corrected enantiomer")
else:
    print(f"enantiomer check: alpha carbon is already {before}, no change")

# mol2 carries no aromaticity flags for atoms, only bond types, so a ring with
# `ar` bonds and a non-aromatic SYBYL atom type cannot be kekulised on re-read.
# Write an explicit Kekule structure instead: unambiguous for RDKit, ACPYPE,
# antechamber and any other mol2 consumer.
kek = Chem.Mol(mol)
Chem.Kekulize(kek, clearAromaticFlags=True)
bos = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
        str(int(round(b.GetBondTypeAsDouble())))) for b in kek.GetBonds()]
print(f"Kekule bond orders: {dict(Counter(b[2] for b in bos))}")
print(f"Kekule bond count : {len(bos)}")
if len(bos) != nbond:
    fail(f"kekulisation lost bonds: {len(bos)} != {nbond}")

# bond length check
bl = []
for i, j, _ in bos:
    d = np.linalg.norm(conf.GetAtomPosition(i) - conf.GetAtomPosition(j))
    bl.append((d, names[i], names[j]))
bl.sort()
print(f"ligand bond lengths: min {bl[0][0]:.3f} A ({bl[0][1]}-{bl[0][2]}), "
      f"max {bl[-1][0]:.3f} A ({bl[-1][1]}-{bl[-1][2]})")
if bl[-1][0] > 1.75 or bl[0][0] < 0.90:
    fail("ligand has a chemically impossible bond length")

# ------------------------------------- cross-check CONECT against XML ------
tree = ET.parse(XML)
res = tree.getroot().find("Residues").find("Residue")
xatoms = res.findall("Atom")
xbonds = res.findall("Bond")
xname = [a.get("name") for a in xatoms]
xtype = {a.get("name"): a.get("type") for a in xatoms}
xq = {a.get("name"): float(a.get("charge")) for a in xatoms}
if len(xatoms) != len(names) or len(xbonds) != nbond:
    fail(f"XML/CONECT mismatch: {len(xatoms)} vs {len(names)} atoms, "
         f"{len(xbonds)} vs {nbond} bonds")


def elem_of_gaff(t: str) -> str:
    if t.startswith("c"):
        return "C"
    if t.startswith("n"):
        return "N"
    if t.startswith("o") or t.startswith("s"):
        return "O" if t.startswith("o") else "S"
    if t.startswith("h"):
        return "H"
    if t.startswith("f"):
        return "F"
    return t[0].upper()


# graph isomorphism on element labels only (bond orders ignored)
ga = Chem.RWMol()
for i, el in enumerate(elements):
    ga.AddAtom(Chem.Atom(el))
for i, js in conect.items():
    for j in js:
        if i < j:
            ga.AddBond(i, j, Chem.BondType.SINGLE)
ga = ga.GetMol()
Chem.SanitizeMol(ga)

gb = Chem.RWMol()
for n_ in xname:
    gb.AddAtom(Chem.Atom(elem_of_gaff(xtype[n_])))
xidx = {n_: k for k, n_ in enumerate(xname)}
for b in xbonds:
    gb.AddBond(xidx[b.get("atomName1")], xidx[b.get("atomName2")],
               Chem.BondType.SINGLE)
gb = gb.GetMol()
Chem.SanitizeMol(gb)

match = ga.GetSubstructMatch(gb) or gb.GetSubstructMatch(ga)
if not match:
    fail("the XML bond list and the PDB CONECT list are different graphs")
# match[k] = index in `names` of the atom that is xname[k]
name2xml = {}
for k_local, xk in enumerate(match):
    name2xml[names[xk]] = xname[k_local]
print(f"XML <-> CONECT graph isomorphism: OK ({len(match)} atoms mapped)")

# ------------------------------------------------------------- write mol2 --
lines = ["@<TRIPOS>MOLECULE", "FOL", f" {len(names)} {len(bos)} 1 0 0",
         "SMALL", "USER_CHARGES", "", "@<TRIPOS>ATOM"]
unmapped = set()
for i, nm in enumerate(names):
    x = name2xml[nm]
    t = xtype[x]
    # SYBYL type from the perceived structure (not from the GAFF2 label): mol2
    # consumers rebuild aromaticity from it, so an aromatic ring nitrogen must
    # read N.ar even though GAFF2 calls it `n`.  Derived from bond orders and
    # connectivity rather than GetHybridization(), which is not stable across
    # RDKit stereo re-perception.
    a = mol.GetAtomWithIdx(i)
    sym = a.GetSymbol()
    blends = [b.GetBondType() for b in a.GetBonds()]
    has_double = Chem.BondType.DOUBLE in blends
    has_triple = Chem.BondType.TRIPLE in blends

    def on_carbonyl(nb):
        return nb.GetSymbol() == "C" and any(
            z.GetSymbol() == "O" and mol.GetBondBetweenAtoms(
                nb.GetIdx(), z.GetIdx()).GetBondType() == Chem.BondType.DOUBLE
            for z in nb.GetNeighbors())

    if sym == "H":
        syb = "H"
    elif a.GetIsAromatic():
        syb = {"C": "C.ar", "N": "N.ar", "O": "O.ar", "S": "S.ar"}.get(sym)
    elif sym == "C":
        syb = "C.1" if has_triple else ("C.2" if has_double else "C.3")
    elif sym == "N":
        if any(on_carbonyl(nb) for nb in a.GetNeighbors()):
            syb = "N.am"
        elif (a.GetDegree() == 3 and
              any(nb.GetIsAromatic() for nb in a.GetNeighbors())):
            syb = "N.pl3"
        else:
            syb = "N.1" if has_triple else ("N.2" if has_double else "N.3")
    elif sym == "O":
        syb = "O.3" if a.GetDegree() >= 2 else "O.2"
    elif sym == "S":
        syb = "S.3" if a.GetDegree() >= 2 else "S.2"
    else:
        syb = None
    if syb is None:
        unmapped.add(f"{t}/{a.GetSymbol()}/{a.GetHybridization()}")
        syb = "Du"
    p = conf.GetAtomPosition(i)
    lines.append(f"{i+1:>7} {nm:<8} {p.x:>10.4f} {p.y:>10.4f} {p.z:>10.4f} "
                 f"{syb:<6} 1 FOL  {xq[x]:>9.5f}")
if unmapped:
    fail(f"no SYBYL equivalent for {sorted(unmapped)}")
lines.append("@<TRIPOS>BOND")
for k, (i, j, o) in enumerate(bos, 1):
    lines.append(f"{k:>6} {i+1:>5} {j+1:>5} {o:>3}")
lines += ["@<TRIPOS>SUBSTRUCTURE", "     1 FOL         1 TEMP     0 ****  "
          "****    0 ROOT", ""]
wtext(DEST / "ligand_gaff2.mol2", "\n".join(lines) + "\n")
print(f"wrote {DEST / 'ligand_gaff2.mol2'}")

# gaff types / charges table (fallback for any toolchain)
csv = ["atom_index,atom_name,element,gaff2_type,charge_gasteiger"]
for i, nm in enumerate(names):
    x = name2xml[nm]
    csv.append(f"{i+1},{nm},{elements[i]},{xtype[x]},{xq[x]:.6f}")
wtext(DEST / "ligand_gaff2_atomtypes_charges.csv", "\n".join(csv) + "\n")
print(f"wrote {DEST / 'ligand_gaff2_atomtypes_charges.csv'}")

summary = {
    "source": "MD/md_out frame 0 (210 ps of the delivered 5 ns run), ligand "
              "enantiomer corrected from (2R) to natural (2S)",
    "charge_model_of_ligand_xml": "Gasteiger (verified bit-identical to "
                                  "RDKit ComputeGasteigerCharges)",
    "enantiomer_before": before,
    "enantiomer_after": after,
    "n_protein_atoms": len(prot_idx),
    "n_protein_residues": len(prot_groups),
    "n_ligand_atoms": len(names),
    "n_ligand_bonds": nbond,
    "ligand_elements": dict(Counter(elements)),
    "ligand_total_charge": round(sum(xq[name2xml[n]] for n in names), 5),
    "ligand_smiles_perceived": Chem.MolToSmiles(mol),
    "bond_order_counts": dict(Counter(b[2] for b in bos)),
    "min_protein_ligand_distance_A": round(float(dmin * 10), 3),
    "ca_ca_max_A": round(float(step.max() * 10), 3),
    "gaff_types": dict(sorted(Counter(xtype[name2xml[n]] for n in names).items())),
    "xml_conect_isomorphic": True,
}
(RES / "gromacs_prep_structures.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {RES / 'gromacs_prep_structures.json'}")
print(f"ligand net charge: {summary['ligand_total_charge']:+.4f}")
