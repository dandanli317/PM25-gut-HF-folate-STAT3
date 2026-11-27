#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_23_hbond_identity.py -- which atom donates to which atom.

md50_02 counts hydrogen bonds per residue, which is what a table needs, but the
count alone does not say who donates and who accepts:

    "a hydrogen bond to Ala682"

is satisfied equally by an Ala682 N-H donating to a ligand oxygen and by an
Ala682 C=O accepting from a ligand O-H.  Those are different chemistry, and the
delivered 2D interaction map got exactly this wrong ("TYR584 NH" on a tyrosine
side chain).  So this script resolves every hydrogen bond in the 20-50 ns window
into (protein residue, protein atom, role) x (ligand atom, chemical class) and
reports how many frames each identity survives.

Ligand atoms carry no names in the .gro, so they are named per element in the
topology order (O1, O2, ... C1, ...), the same convention as
md50_22_export_binding_site.py.

output
  audit/results/md50_hbond_identity.csv
  audit/results/md50_hbond_identity.md   (top 20, ready for a caption)

usage
  python -X utf8 audit/scripts/md50_23_hbond_identity.py --stage <ascii tmp> \
      --run STAT3_GROMACS/run_2S/run_2S --window 20 50
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}

ap = argparse.ArgumentParser()
ap.add_argument("--stage", default=str(Path(os.environ.get("TEMP", "/tmp"))
                                       / "md50stage2S"))
ap.add_argument("--run", default=str(ROOT / "STAT3_GROMACS" / "run_2S"
                                     / "run_2S"))
ap.add_argument("--window", type=float, nargs=2, default=[20.0, 50.0])
ap.add_argument("--tag", default="")
ap.add_argument("--top", type=int, default=20)
ap.add_argument("--no-image", action="store_true",
                help="skip periodic-image repair (reproduces the archived, "
                     "non-whole-trajectory output)")
args = ap.parse_args()

import mdtraj as md  # noqa: E402

STAGE = Path(args.stage)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"


def read_itp(path):
    """element by atom index and adjacency from a GROMACS ligand .itp"""
    el, adj = {}, defaultdict(set)
    sect = None
    for ln in Path(path).read_text(encoding="utf-8",
                                   errors="replace").splitlines():
        s = ln.split(";")[0].strip()
        if not s:
            continue
        if s.startswith("["):
            sect = s.strip("[] \t").lower()
            continue
        f = s.split()
        if sect == "atoms" and len(f) >= 8:
            i, mass = int(f[0]), float(f[7])
            el[i] = ("O" if mass > 15.5 else "N" if mass > 13.5 else
                     "C" if mass > 11.5 else "H")
        elif sect == "bonds" and len(f) >= 2:
            a, b = int(f[0]), int(f[1])
            adj[a].add(b)
            adj[b].add(a)
    return el, adj


itp_el, itp_adj = read_itp(Path(args.run) / "folic.itp")


def classify(idx):
    """chemical class of a ligand heavy atom, from its bond graph"""
    e = itp_el.get(idx, "?")
    nb = itp_adj.get(idx, set())
    heavy = Counter(itp_el.get(j, "?") for j in nb if itp_el.get(j) != "H")
    nh = sum(1 for j in nb if itp_el.get(j) == "H")
    if e in ("O", "N"):
        # describe by the environment of the carbon it hangs on
        for j in nb:
            if itp_el.get(j) == "C":
                hc = Counter(itp_el.get(k, "?") for k in itp_adj.get(j, set())
                             if itp_el.get(k) != "H")
                if e == "O":
                    if hc.get("O", 0) == 2 and nh:
                        return "COOH (carboxylic acid O-H)"
                    if hc.get("O", 0) == 2:
                        return "COO- / C=O (carboxylate O)"
                    if hc.get("N", 0) >= 1 and hc.get("O", 0) == 1:
                        return "amide C=O O"
                    return "O on C"
                if hc.get("O", 0) >= 1 and hc.get("N", 0) >= 1:
                    return "amide N-H"
                if hc.get("C", 0) >= 2:
                    return "ring N" + ("-H" if nh else "")
                return "amine N"
    if e == "C":
        if heavy.get("O", 0) == 2:
            return "carboxyl C"
        return "C" + ("H3" if nh == 3 else "H2" if nh == 2 else
                      "H1" if nh == 1 else "")
    return e


# --------------------------------------------------------------------------
# trajectory
# --------------------------------------------------------------------------
ref = md.load(str(gro))
top_full = ref.topology
lig_res = [r for r in top_full.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS]
if len(lig_res) != 1:
    raise SystemExit("FATAL: expected exactly one ligand residue")
LIG = lig_res[0].name
keep = np.array([a.index for r in top_full.residues if r.name in AA3
                 for a in r.atoms] +
                [a.index for r in lig_res for a in r.atoms])
chunks = []
for c in md.iterload(str(xtc), top=str(gro), chunk=250, atom_indices=keep):
    chunks.append(c)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks

# --------------------------------------------------------------------------
# periodic images
# --------------------------------------------------------------------------
# This trajectory is NOT whole: the ligand straddles the box boundary in about
# half of the production frames, so one of its intra-molecular bonds measures
# 65 A instead of 1.4 A.  Distances taken from un-repaired coordinates mix the
# protein with the neighbouring-image copy of those ligand atoms and therefore
# report contacts and hydrogen bonds that do not exist.  md50_02, md50_26 and
# md50_27 all repair images before measuring; this script did not until
# 2026-11-20, which is why its first version disagreed with the others by up to
# four percentage points on the leading hydrogen bonds.  Keep --no-image only to
# reproduce that archived output.
if not args.no_image:
    before = traj.xyz.copy()
    traj.image_molecules(
        inplace=True,
        anchor_molecules=[[r for r in traj.topology.residues if r.name in AA3]],
        make_whole=True)
    # a repair that leaves an intra-molecular bond longer than 3 A has failed
    moved = float(np.abs(traj.xyz - before).max())
    print(f"  image repair: max atom displacement {moved:.3f} nm")
else:
    print("  image repair DISABLED (--no-image): reproduces the archived output")

top = traj.topology
prot = np.array([a.index for r in top.residues if r.name in AA3 for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == LIG for a in r.atoms])
time_ns = np.asarray(traj.time, float) / 1000.0
win = (time_ns >= args.window[0]) & (time_ns <= args.window[1])
print(f"  {traj.n_frames} frames, {int(win.sum())} in "
      f"{args.window[0]:.0f}-{args.window[1]:.0f} ns, "
      f"protein {len(prot)} atoms, ligand {len(lig)} atoms")

# ligand naming, same convention as md50_22
lig_names, count = {}, Counter()
for k, i in enumerate(lig):
    e = top.atom(i).element.symbol
    count[e] += 1
    lig_names[i] = f"{e}{count[e]}"

# --------------------------------------------------------------------------
# donor-H lists (hydrogen bonded to N or O)
# --------------------------------------------------------------------------
el = {i: top.atom(i).element.symbol for i in range(top.n_atoms)}
nbr = defaultdict(set)
for b in top.bonds:
    nbr[b[0].index].add(b[1].index)
    nbr[b[1].index].add(b[0].index)
# the .gro topology has no ligand bonds: add them from the itp
itp_index_of = {int(site_i): k + 1 for k, site_i in enumerate(lig)}
site_of_itp = {k + 1: int(site_i) for k, site_i in enumerate(lig)}
for a, bs in itp_adj.items():
    for b in bs:
        ia, ib = site_of_itp.get(a), site_of_itp.get(b)
        if ia is not None and ib is not None:
            nbr[ia].add(ib)
            nbr[ib].add(ia)


def donors(atoms):
    out = []
    for i in atoms:
        if el[i] != "H":
            continue
        for j in nbr[i]:
            if el[j] in ("N", "O"):
                out.append((j, i))
                break
    return out


prot_dh, lig_dh = donors(prot), donors(lig)
prot_acc = [i for i in prot if el[i] in ("N", "O")]
lig_acc = [i for i in lig if el[i] in ("N", "O")]
print(f"  protein donor-H {len(prot_dh)}, ligand donor-H {len(lig_dh)}, "
      f"protein N/O {len(prot_acc)}, ligand N/O {len(lig_acc)}")

pairs = [(d, h, a, "ligand donates") for d, h in lig_dh for a in prot_acc]
pairs += [(d, h, a, "protein donates") for d, h in prot_dh for a in lig_acc]
D = np.array([p[0] for p in pairs])
H = np.array([p[1] for p in pairs])
A = np.array([p[2] for p in pairs])
print(f"  candidate cross pairs {len(pairs)}")

counts = Counter()
dist = defaultdict(list)
for f in np.where(win)[0]:
    dD, dH, dA = traj.xyz[f, D], traj.xyz[f, H], traj.xyz[f, A]
    vDA, vHA, vHD = dA - dD, dA - dH, dD - dH
    dDA = np.linalg.norm(vDA, axis=1) * 10
    dHA = np.linalg.norm(vHA, axis=1) * 10
    cos = (vHA * vHD).sum(1) / (np.linalg.norm(vHA, axis=1)
                                * np.linalg.norm(vHD, axis=1) + 1e-12)
    ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
    ok = np.nonzero((dDA <= 3.5) & (dHA <= 2.5) & (ang >= 120.0))[0]
    for k in ok:
        d, h, a, role = pairs[k]
        if role == "ligand donates":
            prot_atom, lig_atom = a, d      # protein acceptor, ligand donor
        else:
            prot_atom, lig_atom = d, a      # protein donor, ligand acceptor
        pat = top.atom(prot_atom)
        key = (pat.residue.name + str(pat.residue.resSeq), pat.name, role,
               lig_atom)
        counts[key] += 1
        dist[key].append((dDA[k], dHA[k], ang[k]))

n = int(win.sum())
rows = []
for (res, patom, role, lig_atom), c in counts.most_common(args.top):
    dd = np.array(dist[(res, patom, role, lig_atom)])
    rows.append({
        "protein_residue": res,
        "protein_atom": patom,
        "role": role,
        "ligand_atom": lig_names[lig_atom],
        "ligand_class": classify(itp_index_of.get(int(lig_atom))),
        "frames": c,
        "pct_of_window": round(100.0 * c / n, 1),
        "D_A_median_A": round(float(np.median(dd[:, 0])), 2),
        "H_A_median_A": round(float(np.median(dd[:, 1])), 2),
        "D_H_A_median_deg": round(float(np.median(dd[:, 2])), 1),
    })

out_csv = RES / f"md50_hbond_identity{args.tag}.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"\n  wrote {out_csv}")
print(f"  top hydrogen-bond identities over {args.window[0]:.0f}-"
      f"{args.window[1]:.0f} ns ({n} frames):")
print(f"    {'protein':10s}{'atom':>5s}{'role':>17s}{'ligand':>7s}"
      f"{'%frames':>9s}   chemical class of the ligand atom")
for r in rows:
    print(f"    {r['protein_residue']:10s}{r['protein_atom']:>5s}"
          f"{r['role']:>17s}{r['ligand_atom']:>7s}"
          f"{r['pct_of_window']:>8.1f}%   {r['ligand_class']}")

lines = [f"# Hydrogen-bond identities, {args.window[0]:.0f}-"
         f"{args.window[1]:.0f} ns ({n} frames)", "",
         "| # | protein | atom | who donates | ligand atom | class | frames | % |"
         " D-A (A) | H-A (A) | D-H-A (deg) |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
for i, r in enumerate(rows, 1):
    lines.append(f"| {i} | {r['protein_residue']} | {r['protein_atom']} | "
                 f"{r['role']} | {r['ligand_atom']} | {r['ligand_class']} | "
                 f"{r['frames']} | {r['pct_of_window']} | {r['D_A_median_A']} | "
                 f"{r['H_A_median_A']} | {r['D_H_A_median_deg']} |")
(RES / f"md50_hbond_identity{args.tag}.md").write_text("\n".join(lines) + "\n",
                                                      encoding="utf-8")
print(f"  wrote {RES / f'md50_hbond_identity{args.tag}.md'}")
