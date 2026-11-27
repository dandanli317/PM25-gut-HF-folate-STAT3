#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_27_two_criteria.py -- evaluate the two published contact criteria on the
*identical* frames of the *same* trajectory.

Why this exists
---------------
Two definitions of "the ligand touches the protein" are in circulation:

  L (loose)   any protein N/O atom within 3.5 A of any ligand N/O atom
              -- the criterion of the remote analysis (their Table 4)
  S (strict)  a Baker-Hubbard hydrogen bond: D...A <= 3.5 A, H...A <= 2.5 A,
              D-H...A >= 120 deg, with the donor identified from the topology
              -- the criterion used everywhere else in this project

md50_26 evaluated L over 0-50 ns at 50 ps (1001 frames) and md50_23 evaluated S
over 20-50 ns at 10 ps (3000 frames), so the two published tables differ in
window *and* sampling as well as in definition.  Any comparison between them
therefore mixes a definition effect with a sampling effect.

This script removes that confound: it walks the production window once and, on
each frame, evaluates both criteria on the same coordinates and reports them
side by side, including per-frame counts so the two definitions can be seen to
move together.

outputs (audit/results/)
  md50_two_criteria<tag>.csv          every cross pair: loose %, strict %, role
  md50_two_criteria<tag>.npz          per-frame counts and per-pair occupancies
  md50_two_criteria_summary.json      both tags, the numbers the figure cites

usage
  python -X utf8 audit/scripts/md50_27_two_criteria.py \
      --stage %TEMP%/md50stage2S --run STAT3_GROMACS/run_2S/run_2S --tag 2S
"""
from __future__ import annotations

import argparse
import csv
import json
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

DA_MAX, HA_MAX, ANG_MIN = 3.5, 2.5, 120.0

ap = argparse.ArgumentParser()
ap.add_argument("--stage", required=True)
ap.add_argument("--run", required=True)
ap.add_argument("--tag", default="2S")
ap.add_argument("--window", type=float, nargs=2, default=[20.0, 50.0])
ap.add_argument("--top", type=int, default=15)
args = ap.parse_args()

import mdtraj as md  # noqa: E402

STAGE = Path(args.stage)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"


def read_itp(path):
    """element by 1-based atom serial and bond adjacency from a GROMACS .itp"""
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

# --------------------------------------------------------------------------
# trajectory (protein + ligand only)
# --------------------------------------------------------------------------
ref = md.load(str(gro))
top_full = ref.topology
lig_res = [r for r in top_full.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS]
if len(lig_res) != 1:
    raise SystemExit("FATAL: expected exactly one ligand residue")
LIG = lig_res[0].name
keep = np.array([a.index for r in top_full.residues if r.name in AA3
                 for a in r.atoms] + [a.index for a in lig_res[0].atoms])
chunks = []
for c in md.iterload(str(xtc), top=str(gro), chunk=250, atom_indices=keep):
    chunks.append(c)
traj = md.join(chunks) if len(chunks) > 1 else chunks[0]
del chunks
traj.image_molecules(
    inplace=True,
    anchor_molecules=[[r for r in traj.topology.residues if r.name in AA3]],
    make_whole=True)

top = traj.topology
prot = np.array([a.index for r in top.residues if r.name in AA3 for a in r.atoms])
lig = np.array([a.index for r in top.residues if r.name == LIG for a in r.atoms])
el = {i: top.atom(i).element.symbol for i in range(top.n_atoms)}

# ligand atom labels, identical convention to md50_22/md50_23/md50_26
lig_name, cnt = {}, Counter()
for i in lig:
    cnt[el[i]] += 1
    lig_name[int(i)] = f"{el[i]}{cnt[el[i]]}"

time_ns = np.asarray(traj.time, float) / 1000.0
sel = np.where((time_ns >= args.window[0]) & (time_ns <= args.window[1]))[0]
n_frames = len(sel)
print(f"  {traj.n_frames} frames loaded, {n_frames} in "
      f"{args.window[0]:.0f}-{args.window[1]:.0f} ns "
      f"(dt = {np.diff(time_ns)[0] * 1000:.0f} ps)")

# --------------------------------------------------------------------------
# topologies: N/O atoms for the loose criterion, donor-H for the strict one
# --------------------------------------------------------------------------
pNO = np.array([i for i in prot if el[i] in ("N", "O")])
lNO = np.array([i for i in lig if el[i] in ("N", "O")])

nbr = defaultdict(set)
for b in top.bonds:
    nbr[b[0].index].add(b[1].index)
    nbr[b[1].index].add(b[0].index)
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
print(f"  protein N/O {len(pNO)}, ligand N/O {len(lNO)}; "
      f"protein donor-H {len(prot_dh)}, ligand donor-H {len(lig_dh)}")

# strict candidate triples (D, H, A) with the donor side recorded
triples = [(d, h, a, "ligand donates") for d, h in lig_dh for a in pNO]
triples += [(d, h, a, "protein donates") for d, h in prot_dh for a in lNO]
D = np.array([t[0] for t in triples])
H = np.array([t[1] for t in triples])
A = np.array([t[2] for t in triples])
print(f"  strict candidate triples {len(triples)}")

# --------------------------------------------------------------------------
# one pass over the frames: both criteria, same coordinates
# --------------------------------------------------------------------------
loose_counts = Counter()          # (ligand idx, protein idx) -> frames
strict_counts = Counter()         # (ligand idx, protein idx, role) -> frames
# per-residue occupancy must count a residue once per frame, not once per pair,
# otherwise a residue that makes three contacts in one frame would score 300%
loose_res_frames = Counter()      # residue label -> frames with >=1 loose pair
strict_res_frames = Counter()     # residue label -> frames with >=1 strict bond
loose_per_frame = np.zeros(n_frames, int)
strict_per_frame = np.zeros(n_frames, int)

res_of = {int(i): f"{top.atom(i).residue.name}{top.atom(i).residue.resSeq}"
          for i in pNO}


for k, f in enumerate(sel):
    x = traj.xyz[f]

    # ---- loose: every protein N/O within 3.5 A of every ligand N/O
    d = np.linalg.norm(x[pNO][:, None, :] - x[lNO][None, :, :], axis=2) * 10.0
    pi, li = np.nonzero(d <= DA_MAX)
    loose_per_frame[k] = len(pi)
    for a, b in zip(pi, li):
        loose_counts[(int(lNO[b]), int(pNO[a]))] += 1
    for a in set(pi.tolist()):
        loose_res_frames[res_of[int(pNO[a])]] += 1

    # ---- strict: Baker-Hubbard, evaluated on the same frame
    vDA = x[A] - x[D]
    vHA = x[A] - x[H]
    vHD = x[D] - x[H]
    dDA = np.linalg.norm(vDA, axis=1) * 10
    dHA = np.linalg.norm(vHA, axis=1) * 10
    cosang = (vHA * vHD).sum(1) / (np.linalg.norm(vHA, axis=1)
                                   * np.linalg.norm(vHD, axis=1) + 1e-12)
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    ok = np.nonzero((dDA <= DA_MAX) & (dHA <= HA_MAX) & (ang >= ANG_MIN))[0]
    strict_per_frame[k] = len(ok)
    hit_res = set()
    for j in ok:
        dd, hh, aa, role = triples[j]
        if role == "ligand donates":
            lig_atom, prot_atom = dd, aa
        else:
            lig_atom, prot_atom = aa, dd
        strict_counts[(int(lig_atom), int(prot_atom), role)] += 1
        hit_res.add(res_of.get(int(prot_atom)))
    for rl in hit_res:
        if rl:
            strict_res_frames[rl] += 1

print(f"  loose distinct pairs {len(loose_counts)}, "
      f"strict distinct pairs {len(strict_counts)} "
      f"({len({(li, pi) for (li, pi, _r) in strict_counts})} distinct "
      f"protein-ligand pairs)")

# --------------------------------------------------------------------------
# per-pair table: both criteria side by side
# --------------------------------------------------------------------------
# A pair can satisfy the geometry in both directions when both partners carry a
# hydrogen (e.g. a backbone N and a ligand N).  Keeping only "the last role seen"
# mislabels such pairs, so keep the full role breakdown and report the dominant
# one, flagging any pair with a substantial minor direction.
strict_by_pair = defaultdict(lambda: defaultdict(int))
for (li, pi, role), c in strict_counts.items():
    strict_by_pair[(li, pi)][role] += c


def role_of(roles):
    if not roles:
        return "", ""
    total = sum(roles.values())
    major = max(roles, key=roles.get)
    minor = [(r, c) for r, c in roles.items() if r != major]
    if minor and max(c for _r, c in minor) >= 0.10 * total:
        return major, "both"
    return major, ""


rows = []
for (li, pi), c in loose_counts.items():
    roles = strict_by_pair.get((li, pi), {})
    s = sum(roles.values())
    role, both = role_of(roles)
    pa = top.atom(pi)
    rows.append({
        "ligand_atom": lig_name[li],
        "ligand_index0": int(np.where(lig == li)[0][0]),
        "protein_residue": f"{pa.residue.name}{pa.residue.resSeq}",
        "protein_atom": pa.name,
        "loose_frames": c,
        "loose_pct": round(100.0 * c / n_frames, 1),
        "strict_frames": s,
        "strict_pct": round(100.0 * s / n_frames, 1),
        "strict_role": role or "",
        "strict_role_mixed": both,
        "strict_only": False,
    })
known = {(r["ligand_atom"], r["protein_residue"], r["protein_atom"])
         for r in rows}
for (li, pi), roles in strict_by_pair.items():
    key = (lig_name[li], f"{top.atom(pi).residue.name}{top.atom(pi).residue.resSeq}",
           top.atom(pi).name)
    if key in known:
        continue
    role, both = role_of(roles)
    rows.append({
        "ligand_atom": lig_name[li],
        "ligand_index0": int(np.where(lig == li)[0][0]),
        "protein_residue": f"{top.atom(pi).residue.name}{top.atom(pi).residue.resSeq}",
        "protein_atom": top.atom(pi).name,
        "loose_frames": 0, "loose_pct": 0.0,
        "strict_frames": sum(roles.values()),
        "strict_pct": round(100.0 * sum(roles.values()) / n_frames, 1),
        "strict_role": role,
        "strict_role_mixed": both,
        "strict_only": True,
    })
rows.sort(key=lambda r: (-r["strict_pct"], -r["loose_pct"]))

out_csv = RES / f"md50_two_criteria_{args.tag}.csv"
with open(out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
np.savez_compressed(
    RES / f"md50_two_criteria_{args.tag}.npz",
    time_ns=time_ns[sel],
    loose_per_frame=loose_per_frame,
    strict_per_frame=strict_per_frame,
)

# --------------------------------------------------------------------------
# summary: the numbers the figure and the manuscript quote
# --------------------------------------------------------------------------
loose_res = {k: round(100.0 * v / n_frames, 1)
             for k, v in loose_res_frames.items()}
strict_res = {k: round(100.0 * v / n_frames, 1)
              for k, v in strict_res_frames.items()}

loose_pairs = set(loose_counts)
strict_pairs = {(li, pi) for (li, pi, _r) in strict_counts}

n_loose_only = len(loose_pairs - strict_pairs)
n_both = len(loose_pairs & strict_pairs)
n_strict_only = len(strict_pairs - loose_pairs)

# how many loose contacts are non-reciprocal (not a hydrogen bond at all)
print(f"\n  loose-only pairs {n_loose_only}, in both {n_both}, "
      f"strict-only {n_strict_only}")
print(f"  strict pairs per frame: {strict_per_frame.mean():.2f} +- "
      f"{strict_per_frame.std():.2f} (min {strict_per_frame.min()}, "
      f"max {strict_per_frame.max()})")
print(f"  loose pairs per frame : {loose_per_frame.mean():.2f} +- "
      f"{loose_per_frame.std():.2f} (min {loose_per_frame.min()}, "
      f"max {loose_per_frame.max()})")
frames_with_strict = int((strict_per_frame > 0).sum())
frames_with_loose = int((loose_per_frame > 0).sum())
print(f"  frames with >=1 strict bond {frames_with_strict}/{n_frames} "
      f"({100.0 * frames_with_strict / n_frames:.1f}%), "
      f"with >=1 loose contact {frames_with_loose}/{n_frames} "
      f"({100.0 * frames_with_loose / n_frames:.1f}%)")

summary_path = RES / "md50_two_criteria_summary.json"
summary = {}
if summary_path.exists():
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
summary[args.tag] = {
    "window_ns": args.window,
    "n_frames": n_frames,
    "dt_ps": float(np.diff(time_ns)[0] * 1000),
    "criteria": {
        "loose": "any protein N/O within 3.5 A of any ligand N/O (remote Table 4)",
        "strict": "Baker-Hubbard: D..A <= 3.5 A, H..A <= 2.5 A, angle >= 120 deg",
    },
    "n_protein_NO": int(len(pNO)),
    "n_ligand_NO": int(len(lNO)),
    "pairs": {"loose": len(loose_pairs), "strict": len(strict_pairs),
              "both": n_both, "loose_only": n_loose_only,
              "strict_only": n_strict_only},
    "residues": {"loose": len(loose_res), "strict": len(strict_res),
                 "both": len(set(loose_res) & set(strict_res))},
    "per_residue_occupancy_pct": {
        "loose": dict(sorted(loose_res.items(), key=lambda kv: -kv[1])),
        "strict": dict(sorted(strict_res.items(), key=lambda kv: -kv[1])),
    },
    "per_frame": {
        "loose_mean": float(loose_per_frame.mean()),
        "loose_sd": float(loose_per_frame.std()),
        "loose_min": int(loose_per_frame.min()),
        "loose_max": int(loose_per_frame.max()),
        "strict_mean": float(strict_per_frame.mean()),
        "strict_sd": float(strict_per_frame.std()),
        "strict_min": int(strict_per_frame.min()),
        "strict_max": int(strict_per_frame.max()),
        "frames_with_strict_pct": round(100.0 * frames_with_strict / n_frames, 1),
        "frames_with_loose_pct": round(100.0 * frames_with_loose / n_frames, 1),
    },
    "top_strict": [{k: r[k] for k in ("ligand_atom", "protein_residue",
                                      "protein_atom", "strict_pct",
                                      "loose_pct", "strict_role")}
                   for r in rows if r["strict_frames"] > 0][:12],
    "top_loose": [{k: r[k] for k in ("ligand_atom", "protein_residue",
                                     "protein_atom", "loose_pct",
                                     "strict_pct")} for r in rows][:12],
}
summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=1),
                        encoding="utf-8")

print(f"\n  {'ligand':>7s} {'protein':>10s} {'atom':>5s} "
      f"{'loose%':>8s} {'strict%':>8s}  role")
for r in rows[:args.top]:
    print(f"  {r['ligand_atom']:>7s} {r['protein_residue']:>10s} "
          f"{r['protein_atom']:>5s} {r['loose_pct']:7.1f}% "
          f"{r['strict_pct']:7.1f}%  {r['strict_role']}")
print(f"\n  wrote {out_csv}")
print(f"  wrote {summary_path}")
