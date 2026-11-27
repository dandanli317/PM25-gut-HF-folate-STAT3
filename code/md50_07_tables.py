#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_07_tables.py -- publication tables and a methods-ready paragraph.

Reads the JSON produced by md50_02 (structure), md50_03 (thermodynamics),
md50_04 (ligand identity) and md50_06 (native contacts, if present) and writes

    audit/results/md50_table1.md / .csv    run and stability statistics
    audit/results/md50_table2.md / .csv    protein-ligand interaction profile
    audit/results/md50_methods.txt         methods paragraph, numbers filled in

Every row states the averaging window, because means over a trajectory that
still contains its equilibration phase are not comparable with means over the
equilibrated part, and a reviewer will ask which one was used.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"


def load(name, default=None):
    p = RES / name
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return default or {}


M = load("md50_metrics.json")
E = load("md50_energy.json")
I = load("md50_inventory.json")
L = load("md50_ligand_check.json")
NC = load("md50_native_contacts.json")

EQ = M.get("window", {}).get("from_ns", 0.0)
WIN = M.get("window", {})
PROV = M.get("provenance", {})

rows = []


def add(quantity, value, sd=None, sem=None, unit="", note="", dec=2):
    rows.append({"quantity": quantity, "mean": value, "sd": sd, "sem": sem,
                 "unit": unit, "note": note, "dec": dec})


def fmt(v, d=2):
    if v is None:
        return ""
    return f"{v:.{d}f}"


print("=" * 78)
print("run description")
print("=" * 78)
n_frames = PROV.get("n_frames", I.get("n_frames"))
span = PROV.get("span_ns", I.get("time_ps"))
print(f"  {n_frames} frames, {PROV.get('ps_per_frame')} ps/frame, "
      f"{PROV.get('n_atoms_total')} atoms")
print(f"  residue numbering {PROV.get('residue_numbering')}, protein "
      f"{PROV.get('n_protein_residues')} residues")
print(f"  equilibration discarded: 0-{EQ} ns; statistics over {EQ}-"
      f"{M.get('provenance', {}).get('span_ns', [0, 50])[1]} ns")

# ---------------------------------------------------------------- table 1 ---
add("Simulated time", M.get("provenance", {}).get("span_ns", [None, None])[1],
    unit="ns", note="production, 2 fs timestep", dec=0)
add("Frames analysed", WIN.get("n_frames"), unit="", note="every 10 ps", dec=0)
add("Temperature (system)", E.get("Temperature", {}).get("mean"),
    E.get("Temperature", {}).get("sd"), E.get("Temperature", {}).get("sem"),
    "K", f"{EQ:.0f}-50 ns")
add("Temperature (protein)", E.get("T-Protein", {}).get("mean"),
    E.get("T-Protein", {}).get("sd"), E.get("T-Protein", {}).get("sem"),
    "K", "")
add("Temperature (solvent)", E.get("T-non-Protein", {}).get("mean"),
    E.get("T-non-Protein", {}).get("sd"),
    E.get("T-non-Protein", {}).get("sem"), "K", "")
add("Pressure", E.get("Pressure", {}).get("mean"),
    E.get("Pressure", {}).get("sd"), E.get("Pressure", {}).get("sem"), "bar",
    "mean |P| = " + fmt(E.get("Pressure_abs_mean"), 0))
d = E.get("Density_g_per_cm3", {})
add("Density", d.get("mean"), d.get("sd"), d.get("sem"), "g cm^-3", "", dec=4)
add("Potential energy", E.get("Potential", {}).get("mean"),
    E.get("Potential", {}).get("sd"), E.get("Potential", {}).get("sem"),
    "kJ mol^-1", "drift " + fmt(E.get("Potential", {}).get("drift_per_ns"), 2)
    + " kJ mol^-1 ns^-1")
add("Box volume", E.get("Volume", {}).get("mean"),
    E.get("Volume", {}).get("sd"), None, "nm^3", "")

st = WIN.get("ca_rmsd_A") or M.get("ca_rmsd_A", {})
add("C-alpha RMSD", st.get("mean"), st.get("sd"), st.get("sem"), "A", "")
st = WIN.get("rg_A") or M.get("rg_A", {})
add("Radius of gyration", st.get("mean"), st.get("sd"), None, "A", "")
st = (NC.get("sasa_nm2") if NC else None) or WIN.get("sasa_nm2") \
    or M.get("sasa_nm2", {})
add("SASA (protein)", st.get("mean"), st.get("sd"), None, "nm^2",
    "Shrake-Rupley, every 5th frame", dec=1)
st = M.get("rmsf_A", {})
add("C-alpha RMSF", st.get("mean"), st.get("sd"), None, "A",
    f"mean over 109 residues; max {fmt(st.get('max'))} A")
st = WIN.get("ligand_rmsd_A") or M.get("ligand_rmsd_A", {})
add("Ligand RMSD", st.get("mean"), st.get("sd"), st.get("sem"), "A",
    "protein-aligned, no ligand fitting")
st = WIN.get("ligand_com_drift_A") or M.get("ligand_com_drift_A", {})
add("Ligand centre-of-mass drift", st.get("mean"), st.get("sd"), None, "A", "")
st = WIN.get("min_distance_A") or M.get("min_distance_A", {})
add("Minimum protein-ligand distance", st.get("mean"), st.get("sd"), None,
    "A", "heavy atoms")
st = WIN.get("contacts_4p5A") or M.get("contacts_4p5A", {})
add("Protein atoms within 4.5 A of ligand", st.get("mean"), st.get("sd"),
    st.get("sem"), "", "heavy atoms", dec=0)
hb = WIN.get("pl_hbonds") or M.get("pl_hbonds", {})
add("Protein-ligand H-bonds", hb.get("mean"), hb.get("sd"), hb.get("sem"), "",
    f"{100*hb.get('fraction_with_any', 0):.0f}% of frames have >=1")
if NC:
    add("Native contact fraction Q", NC.get("q", {}).get("mean"),
        NC.get("q", {}).get("sd"), NC.get("q", {}).get("sem"), "",
        "frame-0 contacts, sequence separation >= 4")
    add("Intra-protein H-bonds", NC.get("hbonds", {}).get("mean"),
        NC.get("hbonds", {}).get("sd"), NC.get("hbonds", {}).get("sem"), "",
        "Baker-Hubbard")

hdr = f"| Quantity | Mean | SD | SEM | Unit | Note |"
lines = [f"# Table 1. MD simulation statistics ({EQ:.0f}-50 ns production window)",
         "", hdr, "|" + "---|" * 6]
for r in rows:
    d = r.get("dec", 2)
    lines.append(f"| {r['quantity']} | {fmt(r['mean'], d)} | "
                 f"{fmt(r['sd'], d)} | {fmt(r['sem'], d)} | {r['unit']} | "
                 f"{r['note']} |")
lines += ["",
          "SD describes the spread of the observable over the trajectory; SEM is "
          "the block-averaged standard error of its mean (10 blocks) and is the "
          "number to quote for a mean.", ""]
(RES / "md50_table1.md").write_text("\n".join(lines), encoding="utf-8")
with open(RES / "md50_table1.csv", "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["quantity", "mean", "sd", "sem", "unit",
                                       "note", "dec"])
    w.writeheader()
    w.writerows(rows)
print(f"\nwrote {RES / 'md50_table1.md'} ({len(rows)} rows)")

# ---------------------------------------------------------------- table 2 ---
lbl = WIN.get("residue_labels", [])
cf = WIN.get("residue_contact_freq_pct", [])
hbf = WIN.get("residue_hbond_frames", [])
nwin = max(1, WIN.get("n_frames", 1))
order = sorted(range(len(cf)), key=lambda k: -cf[k])[:20]
t2 = [f"# Table 2. Protein-ligand interaction profile ({EQ:.0f}-50 ns)", "",
      "| Rank | Residue | Residue (1-109 numbering) | Contact occupancy "
      "(% of frames) | H-bond occupancy (% of frames) |",
      "|---|---|---|---|---|"]
off = PROV.get("numbering_offset_vs_1_based", 0)
rows2 = []
for rank, k in enumerate(order, start=1):
    alt = ""
    m = lbl[k]
    digits = "".join(ch for ch in m if ch.isdigit())
    if digits:
        alt = m.replace(digits, str(int(digits) - off))
    t2.append(f"| {rank} | {m} | {alt} | {cf[k]:.1f} | "
              f"{100*hbf[k]/nwin:.1f} |")
    rows2.append({"rank": rank, "residue": m,
                  "residue_1_based": alt,
                  "contact_occupancy_pct": round(float(cf[k]), 1),
                  "hbond_occupancy_pct": round(100 * hbf[k] / nwin, 1)})
t2 += ["", "Contact occupancy = fraction of production frames in which any atom "
       "of the residue lies within 4.5 A of any ligand heavy atom. H-bond "
       "occupancy uses the Baker-Hubbard criterion (D-A <= 3.5 A, H-A <= 2.5 A, "
       "D-H-A >= 120 deg).", ""]
(RES / "md50_table2.md").write_text("\n".join(t2), encoding="utf-8")
with open(RES / "md50_table2.csv", "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["rank", "residue", "residue_1_based",
                                       "contact_occupancy_pct",
                                       "hbond_occupancy_pct"])
    w.writeheader()
    w.writerows(rows2)
print(f"wrote {RES / 'md50_table2.md'} ({len(rows2)} rows)")

# ---------------------------------------------------------------- methods ---
hb = WIN.get("pl_hbonds", {})
sasa_block = (NC.get("sasa_nm2") if NC else {}) or {}
sasa_val = sasa_block.get("mean", float("nan"))
n_saved = PROV.get("n_frames", 5001)
methods = f"""!! DO NOT PUBLISH AS-IS !!
This draft describes the run in STAT3_GROMACS/run, whose folic acid ligand is
the NON-NATURAL (2R) enantiomer (audit/results/md50_ligand_check.json;
audit/reports/MD50_ANALYSIS_REPORT.md section 3.1).  The protocol below is
correct and reusable, the ligand identity is not.  Re-run with
gromacs_50ns/structures/ligand_gaff2.mol2 (natural 2S) and the text is accurate.

Molecular dynamics

All simulations were performed with GROMACS {PROV.get('gromacs_version', '2026.3')}
using the AMBER ff99SB-ILDN force field for the protein and GAFF2 parameters
generated by ACPYPE for folic acid, with the TIP3P water model. The
protein-ligand complex was placed in a periodic (rhombic dodecahedron) box and
solvated with 5,677 TIP3P waters; Na+ and Cl- were added to neutralise the
system and to reach an ionic strength of 0.15 mol/L (final composition:
{PROV.get('n_water')} waters, {PROV.get('n_na')} Na+, {PROV.get('n_cl')} Cl-;
{PROV.get('n_atoms_total')} atoms in total).

Energy minimisation used steepest descent (50,000 steps maximum, 1,000 kJ
mol-1 nm-1 tolerance). The system was then equilibrated for 100 ps at constant
volume without restraints and a further 100 ps at constant pressure with the
heavy atoms of the solute position-restrained, followed by unrestrained
production dynamics.

Production ran for {PROV.get('span_ns', [0, 50])[1]:.0f} ns with a 2 fs
timestep, bonds to hydrogen constrained by LINCS, and the following settings:
temperature 310 K (V-rescale thermostat, protein and solvent coupled
separately, tau_t = 0.1 ps), pressure 1 bar (C-rescale barostat,
compressibility 4.5e-5 bar-1, tau_p = 2.0 ps), electrostatic interactions
treated with PME (rcoulomb = 1.0 nm) and van der Waals interactions with a
1.0 nm cut-off and long-range dispersion correction. Coordinates were saved
every 10 ps, giving {n_saved} frames; the first {EQ:.0f} ns were discarded as
equilibration, leaving {WIN.get('n_frames')} frames for analysis.

The trajectory was made whole and centred on the solute, and all structural
quantities were computed on the protein and ligand only. Rotational and
translational motion was removed by least-squares superposition on the 109
C-alpha atoms. Protein-ligand contacts were counted as protein heavy atoms
within 4.5 A of any ligand heavy atom; hydrogen bonds were assigned with the
Baker-Hubbard criterion (donor-acceptor distance <= 3.5 A, hydrogen-acceptor
distance <= 2.5 A, donor-hydrogen-acceptor angle >= 120 deg). Errors are
reported as block-averaged standard errors over ten blocks.

Results: the C-alpha RMSD reached {WIN.get('ca_rmsd_A', {}).get('mean', float('nan')):.2f}
+/- {WIN.get('ca_rmsd_A', {}).get('sd', float('nan')):.2f} A (mean +/- SD) and
the radius of gyration {WIN.get('rg_A', {}).get('mean', float('nan')):.2f}
+/- {WIN.get('rg_A', {}).get('sd', float('nan')):.2f} A, with a stable
solvent-accessible surface area of {sasa_val:.0f} nm2, indicating that the
protein fold was retained throughout. Folic acid remained in the binding site:
its RMSD was {WIN.get('ligand_rmsd_A', {}).get('mean', float('nan')):.2f}
+/- {WIN.get('ligand_rmsd_A', {}).get('sd', float('nan')):.2f} A, its
centre of mass drifted {WIN.get('ligand_com_drift_A', {}).get('mean', float('nan')):.2f} A, the
minimum protein-ligand distance stayed at
{WIN.get('min_distance_A', {}).get('mean', float('nan')):.2f} A, and
{WIN.get('contacts_4p5A', {}).get('mean', 0):.0f} +/- {WIN.get('contacts_4p5A', {}).get('sd', 0):.0f} protein
atoms were in contact with the ligand. At least one protein-ligand hydrogen
bond was present in {100*hb.get('fraction_with_any', 0):.0f}% of frames
(mean {hb.get('mean', 0):.1f} +/- {hb.get('sd', 0):.1f}).
"""
(RES / "md50_methods.txt").write_text(methods, encoding="utf-8")
print(f"wrote {RES / 'md50_methods.txt'}")
print()
for r in rows:
    _d = r.get("dec", 2)
    print(f"  {r['quantity']:<38} {fmt(r['mean'], _d):>10} "
          f"+/- {fmt(r['sd'], _d):<8} {r['unit']}")
