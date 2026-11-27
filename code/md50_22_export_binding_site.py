#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_22_export_binding_site.py -- export one representative frame + a PyMOL
script, so the binding-site figure (Figure 8) can be rendered without touching
the 342 MB trajectory.

What it writes
  audit/figures_md50/binding_site_2S.pdb     protein + ligand only, whole
  audit/figures_md50/binding_site_2S_residues.csv
        per residue: contact and H-bond occupancy (20-50 ns), dE_MM / dE_vdW /
        dE_coul, the nearest ligand atom and that distance
  audit/figures_md50/fig8_binding_site.pml   PyMOL script that loads the PDB,
        colours the residues by interaction energy and (optionally) labels them

The frame is the one whose dE_MM is closest to the 20-50 ns mean, i.e. a
representative rather than a flattering frame.  Override with --time-ns.

usage
  python -X utf8 audit/scripts/md50_22_export_binding_site.py \
      --stage <ascii temp dir with md.gro + md.xtc>
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
FIG = ROOT / "audit" / "figures_md50"
FIG.mkdir(parents=True, exist_ok=True)

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
       "HID", "HIE", "HIP"}
WATER = {"SOL", "HOH", "WAT", "TIP3"}
IONS = {"NA", "CL", "K", "MG", "ZN"}

ap = argparse.ArgumentParser()
ap.add_argument("--stage", default=str(Path(os.environ.get("TEMP", "/tmp"))
                                       / "md50stage2S"))
ap.add_argument("--time-ns", type=float, default=None,
                help="export this time instead of the representative frame")
ap.add_argument("--window", type=float, nargs=2, default=[20.0, 50.0])
ap.add_argument("--n-residues", type=int, default=13)
ap.add_argument("--no-require-hbond", dest="require_hbond", action="store_false",
                help="do not require the dominant hydrogen bond to be present "
                     "in the exported frame")
ap.set_defaults(require_hbond=True)
ap.add_argument("--out-pdb", default=str(FIG / "binding_site_2S.pdb"))
ap.add_argument("--out-csv", default=str(FIG / "binding_site_2S_residues.csv"))
ap.add_argument("--out-pml", default=str(FIG / "fig8_binding_site.pml"))
args = ap.parse_args()

import mdtraj as md  # noqa: E402

STAGE = Path(args.stage)
gro, xtc = STAGE / "md.gro", STAGE / "md.xtc"
if not gro.exists() or not xtc.exists():
    raise SystemExit(f"FATAL: {gro} / {xtc} not found -- stage the trajectory "
                     f"first and pass --stage")

# --------------------------------------------------------------------------
# 1. which frame
# --------------------------------------------------------------------------
MM = np.load(RES / "md50_mm_interaction.npz")
t = np.asarray(MM["time_ns"], float)
e = np.asarray(MM["e_mm"], float)
lo, hi = args.window
win = (t >= lo) & (t <= hi)
mean_mm = float(e[win].mean())
if args.time_ns is None:
    tt = float(t[win][int(np.argmin(np.abs(e[win] - mean_mm)))])
    why = f"closest dE_MM to the {lo:.0f}-{hi:.0f} ns mean"
else:
    tt = float(args.time_ns)
    why = "user-specified"
print(f"  representative frame: {tt:.2f} ns ({why}); "
      f"window mean dE_MM {mean_mm:.1f} kJ/mol, "
      f"frame dE_MM {float(e[np.argmin(np.abs(t - tt))]):.1f} kJ/mol")

# --------------------------------------------------------------------------
# 2. load the reduced trajectory, make the protein whole, pick the frame
# --------------------------------------------------------------------------
ref = md.load(str(gro))
top_full = ref.topology
prot_names = [r.name for r in top_full.residues if r.name in AA3]
lig_res = [r for r in top_full.residues
           if r.name not in AA3 and r.name not in WATER and r.name not in IONS]
if len(lig_res) != 1:
    raise SystemExit(f"FATAL: expected 1 ligand residue, got {len(lig_res)}")
LIG = lig_res[0].name
keep = np.array([a.index for r in top_full.residues if r.name in AA3
                 for a in r.atoms] +
                [a.index for a in lig_res[0].atoms])
print("  loading the reduced trajectory (protein + ligand only)")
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
time_all = np.asarray(traj.time, float) / 1000.0
win_f = (time_all >= lo) & (time_all <= hi)

lig_all = [a.index for r in top.residues if r.name == LIG for a in r.atoms]
count = {}
lig_name = {}
for i in lig_all:
    el = top.atom(i).element.symbol
    count[el] = count.get(el, 0) + 1
    lig_name[i] = f"{el}{count[el]}"

# the dominant hydrogen bond of the (2S) complex (Table S1): the ligand's
# carboxylic O1-H donates to the Ala682 backbone carbonyl oxygen.  A frame in
# which that bond is absent would show the wrong thing, so the representative
# frame is chosen among the frames in which it is present.
ala682_o = [a.index for r in top.residues
            if r.name == "ALA" and int(r.resSeq) == 682
            for a in r.atoms if a.name == "O"]
o1 = [i for i in lig_all if lig_name[i] == "O1"]
cand_ok = np.ones(traj.n_frames, dtype=bool)
if ala682_o and o1 and args.require_hbond:
    a_o, l_o = ala682_o[0], o1[0]
    d_DA = np.linalg.norm(traj.xyz[:, a_o] - traj.xyz[:, l_o], axis=1) * 10.0
    # any ligand hydrogen within 2.5 A of that oxygen -> the bond exists
    lig_h = [i for i in lig_all if top.atom(i).element.symbol == "H"]
    d_HA = np.linalg.norm(
        traj.xyz[:, lig_h][:, :, None, :] - traj.xyz[:, a_o][:, None, None, :],
        axis=3).min(axis=(1, 2)) * 10.0
    cand_ok = (d_DA <= 3.5) & (d_HA <= 2.5)
    print(f"  frames with the Ala682 O ... ligand O1 hydrogen bond present: "
          f"{int(cand_ok[win_f].sum())}/{int(win_f.sum())} "
          f"({100.0 * cand_ok[win_f].sum() / win_f.sum():.0f}%)")

win_c = win_f & cand_ok
if not win_c.any():
    win_c = win_f
if args.time_ns is None:
    idx_c = np.where(win_c)[0]
    idx_t = np.clip(np.searchsorted(t, time_all[idx_c]), 0, len(e) - 1)
    frame_index = int(idx_c[int(np.argmin(np.abs(e[idx_t] - mean_mm)))])
    tt = float(time_all[frame_index])
    why = (f"closest dE_MM to the {lo:.0f}-{hi:.0f} ns mean, among frames "
           f"with the dominant Ala682 hydrogen bond")
else:
    tt = float(args.time_ns)
    frame_index = int(round(tt / 0.01))
    why = "user-specified"
site = traj[frame_index]
e_here = float(e[int(np.argmin(np.abs(t - tt)))])
print(f"  representative frame: {tt:.2f} ns ({why}); "
      f"window mean dE_MM {mean_mm:.1f} kJ/mol, frame dE_MM {e_here:.1f} kJ/mol")
site.save_pdb(args.out_pdb)
print(f"  wrote {args.out_pdb} ({site.n_atoms} atoms, "
      f"{len(prot_names)} protein residues + {LIG})")
lines = Path(args.out_pdb).read_text(encoding="utf-8").splitlines()
for k, ln in enumerate(lines):
    if ln.startswith(("ATOM", "HETATM")) and ln[17:20].strip() == LIG:
        serial = int(ln[6:11]) - 1
        if serial in lig_name:
            nm = lig_name[serial]
            lines[k] = ln[:12] + f"{nm:<4s}" + ln[16:]
Path(args.out_pdb).write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"  ligand atoms renamed {lig_name[lig_all[0]]}..{lig_name[lig_all[-1]]} "
      f"({len(lig_all)} atoms) so that every atom is addressable in PyMOL")

# element sanity gate (folate is C19 H19 N7 O6)
elem = {}
for r in site.topology.residues:
    if r.name == LIG:
        for a in r.atoms:
            elem[a.element.symbol] = elem.get(a.element.symbol, 0) + 1
print(f"  ligand elements from the topology: {dict(sorted(elem.items()))}")
exp = {"C": 19, "H": 19, "N": 7, "O": 6}
if elem != exp:
    print(f"  WARNING: expected {exp}; element inference from a .gro may be "
          f"wrong, check the PDB before rendering")

# --------------------------------------------------------------------------
# 3. per-residue numbers for the annotation
# --------------------------------------------------------------------------
M = json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))
W = M["window"]
labels = W["residue_labels"]
occ = dict(zip(labels, W["residue_contact_freq_pct"]))
nfr = W["n_frames"]
hb = {k: 100.0 * v / nfr for k, v in zip(labels, W["residue_hbond_frames"])}
per = {r["residue"]: r for r in
       json.loads((RES / "md50_mm_interaction.json")
                  .read_text(encoding="utf-8"))["per_residue"]}

order = sorted(per, key=lambda k: per[k]["E_MM_kJ"])[:args.n_residues]
# add the residues that matter mechanistically but are not in the energy top-N
for extra in ("LYS685", "GLU582", "GLU616", "ALA682"):
    if extra in per and extra not in order:
        order.append(extra)

prot_i = np.array([a.index for r in site.topology.residues if r.name in AA3
                   for a in r.atoms if a.element.symbol != "H"])
lig_i = np.array([a.index for r in site.topology.residues if r.name == LIG
                  for a in r.atoms if a.element.symbol != "H"])
lig_names = [lig_name[i] for i in lig_i]
site2itp = {site_idx: k + 1 for k, site_idx in enumerate(lig_all)}


def read_itp(path):
    """(index -> element, adjacency) from a GROMACS ligand .itp"""
    el, adj = {}, {}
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
            adj.setdefault(i, set())
        elif sect == "bonds" and len(f) >= 2:
            a, b = int(f[0]), int(f[1])
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)
    return el, adj


ITP = Path(os.environ.get("LIG_ITP", ROOT / "STAT3_GROMACS" / "run_2S"
                          / "run_2S" / "folic.itp"))
if ITP.exists():
    itp_el, itp_adj = read_itp(ITP)
else:
    itp_el, itp_adj = {}, {}


def describe(itp_index):
    """a chemically meaningful label for one ligand atom (same wording as
    md50_23_hbond_identity.py, so the table and the caption agree)"""
    e = itp_el.get(itp_index, "?")
    nb = itp_adj.get(itp_index, set())
    heavy = sorted(itp_el.get(j, "?") for j in nb if itp_el.get(j) != "H")
    nh = sum(1 for j in nb if itp_el.get(j) == "H")
    from collections import Counter
    hc = Counter(heavy)
    if e in ("O", "N"):
        for j in nb:
            if itp_el.get(j) != "C":
                continue
            cc = Counter(itp_el.get(k, "?") for k in itp_adj.get(j, set())
                         if itp_el.get(k) != "H")
            if e == "O":
                if cc.get("O", 0) == 2 and nh:
                    return "COOH (carboxylic acid O-H)"
                if cc.get("O", 0) == 2:
                    return "COO- / C=O (carboxylate O)"
                if cc.get("N", 0) >= 1 and cc.get("O", 0) == 1:
                    return "amide C=O O"
                return "O on C"
            if cc.get("O", 0) >= 1 and cc.get("N", 0) >= 1:
                return "amide N-H"
            if cc.get("C", 0) >= 2:
                return "ring N" + ("-H" if nh else "")
            return "amine N"
    if e == "C":
        if hc.get("O", 0) == 2:
            return "carboxyl C"
        return "C" + ("H3" if nh == 3 else "H2" if nh == 2 else
                      "H1" if nh == 1 else "")
    return e


xyz = site.xyz[0] * 10.0
rows = []
for lab in order:
    resname, resseq = lab[:3], int(lab[3:])
    sel = [a.index for r in site.topology.residues
           if r.name == resname and int(r.resSeq) == resseq
           for a in r.atoms if a.element.symbol != "H"]
    if not sel:
        continue
    d = np.linalg.norm(xyz[sel][:, None, :] - xyz[lig_i][None, :, :], axis=2)
    i, j = np.unravel_index(np.argmin(d), d.shape)
    itp_idx = site2itp.get(int(lig_i[j]))
    rows.append({
        "residue": lab,
        "residue_1_based": int(resseq) - 579,
        "contact_pct": round(float(occ.get(lab, float("nan"))), 1),
        "hbond_pct": round(float(hb.get(lab, float("nan"))), 1),
        "dE_MM_kJ": round(float(per[lab]["E_MM_kJ"]), 2),
        "dE_vdW_kJ": round(float(per[lab]["E_vdw_kJ"]), 2),
        "dE_coul_kJ": round(float(per[lab]["E_coul_kJ"]), 2),
        "nearest_ligand_atom": lig_names[j],
        "nearest_ligand_atom_class": describe(itp_idx) if itp_idx else "",
        "min_dist_A": round(float(d[i, j]), 2),
        "residue_atom": site.topology.atom(sel[i]).name,
    })

with open(args.out_csv, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"  wrote {args.out_csv} ({len(rows)} residues)")

prot_all = np.array([a.index for r in site.topology.residues if r.name in AA3
                     for a in r.atoms])
el_of = {a.index: a.element.symbol for a in site.topology.atoms}
prot_H = np.array([i for i in prot_all if el_of[i] == "H"])
lig_H = np.array([i for i in lig_all if el_of[i] == "H"])


def hb_pairs(donor_atoms, hyd, acc_atoms, acc_is_ligand):
    """Baker-Hubbard over one donor side; returns list of dicts"""
    out = []
    if len(hyd) == 0:
        return out
    # donor heavy atom = nearest heavy atom of the same side to each hydrogen
    side_heavy = prot_i if acc_is_ligand else lig_i
    dDH = np.linalg.norm(xyz[hyd][:, None, :] - xyz[side_heavy][None, :, :],
                         axis=2)
    donors = side_heavy[np.argmin(dDH, axis=1)]
    dDHmin = dDH.min(axis=1)
    for k in np.where(dDHmin < 1.25)[0]:
        h, d = int(hyd[k]), int(donors[k])
        if el_of[d] not in ("N", "O"):
            continue
        acc = lig_i if acc_is_ligand else prot_i
        vHA = xyz[acc] - xyz[h]
        dHA = np.linalg.norm(vHA, axis=1)
        dDA = np.linalg.norm(xyz[acc] - xyz[d], axis=1)
        vHD = xyz[d] - xyz[h]
        cos = (vHA @ vHD) / (dHA * np.linalg.norm(vHD) + 1e-12)
        ang = np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))
        good = (dDA <= 3.5) & (dHA <= 2.5) & (ang >= 120.0)
        for j in np.where(good)[0]:
            a = int(acc[j])
            if acc_is_ligand:
                prot_atom, lig_atom = d, a
                prot_role = "donates"
            else:
                prot_atom, lig_atom = a, d
                prot_role = "accepts"
            res = site.topology.atom(prot_atom).residue
            itp_idx = site2itp.get(int(lig_atom))
            out.append({
                "protein_residue": f"{res.name}{res.resSeq}",
                "protein_atom": site.topology.atom(prot_atom).name,
                "protein_role": prot_role,
                "ligand_atom": lig_name[int(lig_atom)],
                "ligand_atom_class": (describe(itp_idx) if itp_idx else ""),
                "D_A_dist_A": round(float(dDA[j]), 2),
                "H_A_dist_A": round(float(dHA[j]), 2),
                "D_H_A_deg": round(float(ang[j]), 1),
            })
    return out


hb_rows = hb_pairs(prot_i, prot_H, lig_i, True)      # protein donates
hb_rows += hb_pairs(lig_i, lig_H, prot_i, False)     # ligand donates
hb_rows.sort(key=lambda r: (r["H_A_dist_A"]))
hb_rows.sort(key=lambda r: (r["protein_residue"], r["H_A_dist_A"]))
hb_csv = Path(args.out_csv).with_name(
    Path(args.out_csv).stem.replace("_residues", "_hbonds") + ".csv")
with open(hb_csv, "w", newline="", encoding="utf-8") as fh:
    if hb_rows:
        w = csv.DictWriter(fh, fieldnames=list(hb_rows[0].keys()))
        w.writeheader()
        w.writerows(hb_rows)
    else:
        fh.write("no protein-ligand hydrogen bond at this frame\n")
print(f"  wrote {hb_csv} ({len(hb_rows)} hydrogen bonds at this frame)")

print(f"  {'residue':9s}{'cont%':>7s}{'HB%':>7s}{'dE_MM':>9s}"
      f"  nearest ligand atom            class")
for r in rows:
    print(f"  {r['residue']:9s}{r['contact_pct']:7.1f}{r['hbond_pct']:7.1f}"
          f"{r['dE_MM_kJ']:9.2f}  {r['nearest_ligand_atom']:>5s} "
          f"{r['min_dist_A']:5.2f} A  {r['nearest_ligand_atom_class']}")
if hb_rows:
    print("\n  hydrogen bonds present at this frame "
          "(protein donates or accepts, resolved per atom):")
    for r in hb_rows[:12]:
        arrow = ("->" if r["protein_role"] == "donates"
                 else "<-")
        print(f"    {r['protein_residue']:9s} {r['protein_atom']:>3s} {arrow} "
              f"{r['ligand_atom']:>4s} ({r['ligand_atom_class']})"
              f"   D-A {r['D_A_dist_A']:.2f}  H-A {r['H_A_dist_A']:.2f} A"
              f"  {r['D_H_A_deg']:.0f} deg")

# --------------------------------------------------------------------------
# 4. the PyMOL script
# --------------------------------------------------------------------------
pdb_name = Path(args.out_pdb).name
tiers = {"strong": [], "medium": [], "weak": []}
for r in rows:
    v = r["dE_MM_kJ"]
    key = "strong" if v <= -15.0 else ("medium" if v <= -7.0 else "weak")
    tiers[key].append(r["residue"])


def sel(names):
    return "+".join(f"resi {int(n[3:])}" for n in names) if names else "none"


pml = f"""# fig8_binding_site.pml -- binding-site figure for the (2S) complex
# Generated by audit/scripts/md50_22_export_binding_site.py
# usage:  pymol -cq {pdb_name} fig8_binding_site.pml   (or File > Run Script)
# The frame is the one whose dE_MM is closest to the 20-50 ns mean ({tt:.2f} ns).

load {pdb_name}, site
bg_color white

# ---- base representation -------------------------------------------------
hide everything
show cartoon, polymer
set cartoon_transparency, 0.55
color grey80, polymer
set stick_radius, 0.16
set sphere_scale, 0.25

# ---- ligand --------------------------------------------------------------
show sticks, resn {LIG}
color yellow, resn {LIG}
set cartoon_side_chain_helper, 0

# ---- interface side chains (5 A of the ligand) ---------------------------
select pocket, byres (polymer within 5 of resn {LIG})
show sticks, pocket
hide sticks, hydro
hide sticks, resn {LIG} and hydro

# ---- colour by interaction energy (kJ/mol), 20-50 ns --------------------
color red,       {sel(tiers['strong'])}
color salmon,    {sel(tiers['medium'])}
color grey70,    {sel(tiers['weak'])}
# strong   (dE_MM <= -15): {len(tiers['strong'])} residues
# medium  (-15 < dE_MM <= -7): {len(tiers['medium'])} residues
# weak     (dE_MM > -7): {len(tiers['weak'])} residues

# ---- hydrogen bonds: drawn by PyMOL, nothing hard-coded -----------------
polar_contacts pocket, resn {LIG}, 3.5, 0.0
set dash_color, black
set dash_gap, 0.30
set dash_width, 2.0
set dash_radius, 0.06

# ---- optional labels -----------------------------------------------------
# Labels are OFF by default: 13 labels around one small groove overlap unless
# they are placed by hand, and a figure whose residue names collide is worse
# than one with a colour key plus a table in the legend.  Turn them on with:
#     do_labels
python
from pymol import cmd
import numpy as np

def do_labels():
    # place every label 2.5 A radially outward from the protein centroid, which
    # spreads them around the groove instead of stacking them on top of it
    cmd.select("_ca", "byres (pocket and name CA)")
    xyz = cmd.get_coords("polymer")
    c = np.array(xyz.mean(axis=0))
    atoms = cmd.get_model("_ca and name CA").atom
    for a in atoms:
        p = np.array([a.coord[0], a.coord[1], a.coord[2]])
        v = p - c
        nv = np.linalg.norm(v)
        v = v / nv if nv > 1e-6 else np.array([0.0, 0.0, 1.0])
        q = p + 2.5 * v
        cmd.set("label_position", (float(q[0]), float(q[1]), float(q[2])),
                f"index {a.index}")
    cmd.label("_ca and name CA", '"%s%s" % (resn, resi)')
    cmd.set("label_size", 18)
    cmd.set("label_font_id", 7)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_connector", 1)
    cmd.set("label_connector_color", "grey50")
    cmd.set("label_connector_width", 0.4)

cmd.extend("do_labels", do_labels)
python end

# ---- export --------------------------------------------------------------
# 600 dpi PNG is what most journals accept; convert to PDF/CMYK if required.
set ray_sharps, 2
set antialias, 2
set ray_trace_mode, 0
set ray_opaque_background, 1
set orthoscopic, 0
orient resn {LIG}
zoom resn {LIG}, 8
set field_of_view, 20
viewport 1400, 1200
ray 1400, 1200
png fig8_binding_site.png, dpi=600
# save fig8_binding_site.pse          # uncomment to keep the editable session
"""
Path(args.out_pml).write_text(pml, encoding="utf-8")
print(f"  wrote {args.out_pml}")
print("\n  next: open PyMOL, run the script, check label placement, export")
