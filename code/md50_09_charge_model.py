#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""which charge model is in folic.itp?

The delivered run's ligand topology came from a different input file than
gromacs_50ns/structures/ligand_gaff2.mol2 (different atom names, and the
opposite configuration), so its charge model is not known a priori.  If the
per-element charge multisets match the RDKit Gasteiger charges of the delivered
XML, it is Gasteiger; if the magnitudes are systematically larger it is AM1-BCC.
"""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "STAT3_GROMACS" / "run"
CSV = ROOT / "gromacs_50ns" / "structures" / "ligand_gaff2_atomtypes_charges.csv"

types, atoms = {}, []
section = None
for ln in (RUN / "folic.itp").read_text(encoding="utf-8",
                                       errors="replace").splitlines():
    s = ln.split(";")[0].strip()
    if not s:
        continue
    if s.startswith("["):
        section = s.strip("[] ").strip().lower()
        continue
    f = s.split()
    if section == "atomtypes" and len(f) >= 6:
        types[f[0]] = int(float(f[1]))
    elif section == "atoms" and len(f) >= 7:
        atoms.append((f[1], f[4], float(f[6])))

el = {1: "H", 6: "C", 7: "N", 8: "O"}
run_q = defaultdict(list)
for t, name, q in atoms:
    run_q[el.get(types[t], "?")].append(q)

ref_q = defaultdict(list)
for ln in CSV.read_text(encoding="utf-8").splitlines()[1:]:
    if ln.strip():
        i, nm, e, t, q = ln.split(",")
        ref_q[e].append(float(q))

print(f"  folic.itp: {len(atoms)} atoms; "
      f"charge sum {sum(q for *_, q in atoms):+.5f}")
print(f"  {'el':>2} {'n':>3} {'run min':>9} {'run max':>9} {'ref min':>9} "
      f"{'ref max':>9}  max|sorted diff|")
for e in ("O", "N", "C", "H"):
    a = np.sort(run_q[e])
    b = np.sort(ref_q[e])
    if len(a) != len(b):
        print(f"  {e:>2} {len(a):>3}  (different atom counts, cannot compare)")
        continue
    print(f"  {e:>2} {len(a):>3} {a.min():9.4f} {a.max():9.4f} "
          f"{b.min():9.4f} {b.max():9.4f}  {np.abs(a-b).max():.4f}")

allrun = np.sort([q for *_, q in atoms])
allref = np.sort([q for v in ref_q.values() for q in v])
print(f"\n  extreme charges run: {allrun[:3]} ... {allrun[-3:]}")
print(f"  extreme charges ref: {allref[:3]} ... {allref[-3:]}")
print(f"  max |difference| over all sorted charges: "
      f"{np.abs(allrun - allref).max():.4f}")

summary = {
    "folic_itp_atoms": len(atoms),
    "net_charge": round(float(sum(q for *_, q in atoms)), 5),
    "max_abs_diff_vs_gasteiger_sorted": round(
        float(np.abs(allrun - allref).max()), 4),
    "per_element_max_abs_diff": {
        e: round(float(np.abs(np.sort(run_q[e]) - np.sort(ref_q[e])).max()), 4)
        for e in ("O", "N", "C", "H")
        if len(run_q[e]) == len(ref_q[e])},
}
(ROOT / "audit" / "results" / "md50_charge_model.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\nwrote {ROOT / 'audit' / 'results' / 'md50_charge_model.json'}")
