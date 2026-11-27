#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_09_test_tools.py -- exercise the two python tools this package
ships for the remote machine, using synthetic inputs built from the real
structures.

merge_complex.py and build_index.py are the only custom code that runs on the
remote machine, and a mistake in either produces a topology that is wrong in a
way GROMACS does not always catch (a mis-joined coordinate file still minimises,
it just minimises the wrong thing).  So they are tested here.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S = ROOT / "gromacs_50ns" / "structures"
TOOLS = ROOT / "gromacs_50ns" / "tools"
WORK = ROOT / "audit" / "_tmp" / "gromacs_tool_test"
if WORK.exists():
    shutil.rmtree(WORK)
WORK.mkdir(parents=True)
print(f"work directory: {WORK}")


def pdb_to_gro(pdb: Path, gro: Path, resname=None, start_res=1):
    """write a GROMACS .gro from a PDB (nm, fixed width)"""
    atoms = []
    for ln in pdb.read_text(encoding="utf-8").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            atoms.append((ln[17:20].strip() if resname is None else resname,
                          ln[12:16].strip(),
                          float(ln[30:38]) / 10, float(ln[38:46]) / 10,
                          float(ln[46:54]) / 10))
    lines = [f"{pdb.name} -> gro", f"{len(atoms)}"]
    last = None
    res = start_res - 1
    for k, (rn, an, x, y, z) in enumerate(atoms, start=1):
        if rn != last:
            res += 1
            last = rn
        lines.append(f"{res:>5d}{rn:<5s}{an:>5s}{k:>5d}"
                     f"{x:>8.3f}{y:>8.3f}{z:>8.3f}")
    lines.append("  4.00000  4.00000  4.00000")
    gro.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(atoms)


print("=" * 78)
print("1. merge_complex.py")
print("=" * 78)
protein_gro = WORK / "protein.gro"
n_prot = pdb_to_gro(S / "protein.pdb", protein_gro)
print(f"  synthetic protein.gro: {n_prot} atoms")

# ligand gro, in the order of the mol2 (which is the order of ligand.pdb)
mol2 = (S / "ligand_gaff2.mol2").read_text(encoding="utf-8").splitlines()
i_a, i_b = mol2.index("@<TRIPOS>ATOM"), mol2.index("@<TRIPOS>BOND")
lig_atoms = [ln.split() for ln in mol2[i_a + 1:i_b]]
lig_gro = WORK / "FOL.acpype" / "FOL_GMX.gro"
lig_gro.parent.mkdir(parents=True, exist_ok=True)
lines = ["FOL", f"{len(lig_atoms)}"]
for k, a in enumerate(lig_atoms, start=1):
    lines.append(f"{1:>5d}{'FOL':<5s}{a[1]:>5s}{k:>5d}"
                 f"{float(a[2])/10:>8.3f}{float(a[3])/10:>8.3f}"
                 f"{float(a[4])/10:>8.3f}")
lines.append("  4.00000  4.00000  4.00000")
lig_gro.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"  synthetic FOL_GMX.gro: {len(lig_atoms)} atoms")

# a minimal ligand itp with an [ atoms ] section in the same order
itp = WORK / "FOL.acpype" / "FOL_GMX.itp"
itp.parent.mkdir(parents=True, exist_ok=True)
itp_lines = ["[ atomtypes ]", "  ca  ca  12.01  0.0  A  3.39967e-01  3.59824e-01",
             "", "[ moleculetype ]", "FOL  3", "",
             "[ atoms ]"]
for k, a in enumerate(lig_atoms, start=1):
    itp_lines.append(f"{k:>6d} {'ca':<6s} {1:>6d} {'FOL':<6s} {a[1]:<6s} "
                     f"{k:>6d} {float(a[8]):>10.6f} {12.01:>10.4f}")
itp_lines += ["", "[ bonds ]", "  1  2  1  0.14  300000"]
itp.write_text("\n".join(itp_lines) + "\n", encoding="utf-8")

top = WORK / "topol.top"
top.write_text("""\
; minimal topology shaped like the one pdb2gmx writes
#include "amber14sb.ff/forcefield.itp"

[ moleculetype ]
Protein_chain_A     3

[ atoms ]
    1  N  1  TRP  N  1  0.0  14.01

#include "amber14sb.ff/tip3p.itp"
#include "amber14sb.ff/ions.itp"

[ system ]
complex

[ molecules ]
Protein_chain_A     1
""", encoding="utf-8")

rc = subprocess.run([sys.executable, "-X", "utf8", str(TOOLS / "merge_complex.py"),
                     "--protein", str(protein_gro), "--ligand", str(lig_gro),
                     "--topol", str(top), "--ligand-itp", "FOL.acpype/FOL_GMX.itp",
                     "--ligand-name", "FOL", "--out", str(WORK / "complex.gro")],
                    capture_output=True, text=True)
print(rc.stdout.rstrip())
if rc.returncode != 0:
    print(rc.stderr.rstrip())
    sys.exit("FATAL: merge_complex.py failed")

gro = (WORK / "complex.gro").read_text(encoding="utf-8").splitlines()
declared = int(gro[1])
actual = len(gro) - 3
print(f"  complex.gro declares {declared} atoms, has {actual} "
      f"(expected {n_prot + len(lig_atoms)})")
assert declared == actual == n_prot + len(lig_atoms), "atom count mismatch"
# the protein atom lines must be byte-identical to the input
assert gro[2:2 + n_prot] == (protein_gro.read_text(encoding="utf-8")
                             .splitlines()[2:2 + n_prot]), \
    "the protein atoms were rewritten"
print("  protein half is byte-identical to protein.gro  OK")
lig_block = gro[2 + n_prot:2 + n_prot + len(lig_atoms)]
assert all(ln[5:10].strip() == "FOL" for ln in lig_block), "ligand resname wrong"
print(f"  ligand half: {len(lig_block)} lines, resname FOL  OK")

patched = top.read_text(encoding="utf-8")
assert '#include "FOL.acpype/FOL_GMX.itp"' in patched, "ligand include missing"
assert "#include \"FOL.acpype/FOL_GMX.itp\"" in patched
assert patched.index('FOL.acpype/FOL_GMX.itp') < patched.index("[ moleculetype ]"), \
    "the ligand include must come before the first moleculetype"
assert "FOL                 1" in patched or "FOL" in patched.split("[ molecules ]")[1]
print("  topol.top: include before [ moleculetype ], FOL added to [ molecules ]  OK")

# idempotency: run again, the include must not be duplicated
subprocess.run([sys.executable, "-X", "utf8", str(TOOLS / "merge_complex.py"),
                "--protein", str(protein_gro), "--ligand", str(lig_gro),
                "--topol", str(top), "--ligand-itp", "FOL.acpype/FOL_GMX.itp",
                "--ligand-name", "FOL", "--out", str(WORK / "complex.gro")],
               capture_output=True, text=True)
again = top.read_text(encoding="utf-8")
assert again.count("FOL.acpype/FOL_GMX.itp") == 1, "include was duplicated"
assert again.count("FOL                 1") <= 1
print("  second run is idempotent  OK")

print("\n" + "=" * 78)
print("2. build_index.py")
print("=" * 78)
ndx = WORK / "base.ndx"
total = n_prot + len(lig_atoms) + 100        # + 100 fake water oxygens


def block(name, lo, hi):
    atoms = list(range(lo, hi + 1))
    out = [f"[ {name} ]"]
    for i in range(0, len(atoms), 15):
        out.append(" ".join(f"{a:>6d}" for a in atoms[i:i + 15]))
    return out


lines = []
lines += block("System", 1, total)
lines += block("Protein", 1, n_prot)
lines += block("FOL", n_prot + 1, n_prot + len(lig_atoms))
lines += block("Water", n_prot + len(lig_atoms) + 1, total)
lines += ["[ Ion ]"]
ndx.write_text("\n".join(lines) + "\n", encoding="utf-8")
rc = subprocess.run([sys.executable, "-X", "utf8",
                     str(TOOLS / "build_index.py"), str(ndx),
                     str(WORK / "index.ndx")], capture_output=True, text=True)
print(rc.stdout.rstrip())
if rc.returncode != 0:
    print(rc.stderr.rstrip())
    sys.exit("FATAL: build_index.py failed")
out = (WORK / "index.ndx").read_text(encoding="utf-8")
assert "[ Protein_FOL ]" in out and "[ Water_and_ions ]" in out
print("  both derived groups present  OK")
shutil.rmtree(WORK, ignore_errors=True)
print("\nall tool tests passed")
