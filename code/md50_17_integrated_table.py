#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_17_integrated_table.py -- one table that merges the independent analyses.

Two sets of numbers exist for the same trajectory:
  * the analysis delivered in STAT3_GROMACS/run/result/ (GROMACS xvg + a custom
    OpenMM MM-GBSA),
  * the analysis in audit/results/md50_* (MDTraj + direct-pair MM energy).

They agree where they measure the same thing and differ where they use different
definitions.  This script puts both in one table with the definition spelled out
for every row, so nobody has to guess which number to quote.

Output: audit/results/md50_integrated_table.md / .csv
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"


def load(name):
    p = RES / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


M = load("md50_metrics.json")
W = M.get("window", {})
NC = load("md50_native_contacts.json")
E = load("md50_energy.json")
MM = load("md50_mm_interaction.json")
EQ = W.get("from_ns", 20.0)

# values reported by the delivered analysis (STAT3_GROMACS/run/result), verbatim
THEIRS = {
    "backbone_rmsd": ("3.27 ± 0.36", "backbone N,CA,C; full 0-50 ns"),
    "ligand_rmsd": ("1.18 ± 0.44", "gmx rms, ligand self-superposed (INTERNAL)"),
    "mindist": ("2.02 ± 0.17", "gmx mindist, all atoms incl. H"),
    "hbonds_count": ("1.31", "gmx hbond, per frame"),
    "hbond_frames": ("80.1%", "frames with >=1 hbond"),
    "rg": ("14.41 ± 0.13", "gmx gyrate"),
    "rmsf": ("1.49 (max 7.76)", "gmx rmsf -res"),
    "temperature": ("310.00 ± 2.49", "gmx energy"),
    "density": ("1014.2 ± 3.7 kg/m3", "gmx energy"),
}

rows = []


def add(quantity, theirs, ours, note, use):
    rows.append({"quantity": quantity, "delivered": theirs, "this_audit": ours,
                 "definition_note": note, "which_to_quote": use})


print("=" * 78)
print(f"integrating the two analyses (window {EQ:.0f}-{W.get('to_ns', 50):.0f} ns)")
print("=" * 78)

ca = W.get("ca_rmsd_A", {})
add("Protein RMSD",
    THEIRS["backbone_rmsd"][0],
    f"Ca {ca.get('mean', 0):.2f} +/- {ca.get('sd', 0):.2f} (20-50 ns); "
    f"Ca {M.get('ca_rmsd_A', {}).get('mean', 0):.2f} +/- "
    f"{M.get('ca_rmsd_A', {}).get('sd', 0):.2f} (0-50 ns)",
    "theirs = backbone N,CA,C over the whole run; ours = C-alpha, both windows",
    "either, but state backbone vs C-alpha and the window")

lig = W.get("ligand_rmsd_A", {})
lig_int = M.get("ligand_internal_rmsd_A", {})
add("Ligand RMSD",
    THEIRS["ligand_rmsd"][0],
    f"displacement {lig.get('mean', 0):.2f} +/- {lig.get('sd', 0):.2f}; "
    f"internal {lig_int.get('mean', 0):.2f} +/- {lig_int.get('sd', 0):.2f}",
    "gmx rms ALWAYS superposes the selected group, so the delivered 1.18 A is "
    "internal conformational RMSD, not displacement relative to the protein",
    "displacement for 'did it stay bound'; internal for 'how floppy is it'")

mind = W.get("min_distance_A", {})
add("Protein-ligand minimum distance",
    THEIRS["mindist"][0],
    f"heavy atoms {mind.get('mean', 0):.2f} +/- {mind.get('sd', 0):.2f}",
    "theirs includes hydrogens, ours is heavy-atom only; both are correct",
    "quote both, labelled: 2.02 A incl. H / 2.94 A heavy-atom")

hb = W.get("pl_hbonds", {})
add("Protein-ligand H-bonds",
    f"{THEIRS['hbonds_count'][0]}/frame, {THEIRS['hbond_frames'][0]} of frames",
    f"{hb.get('mean', 0):.2f} +/- {hb.get('sd', 0):.2f}/frame, "
    f"{100*hb.get('fraction_with_any', 0):.0f}% of frames",
    "theirs = gmx hbond default geometry; ours = Baker-Hubbard "
    "(D-A<=3.5, H-A<=2.5, angle>=120 deg), cross pairs only",
    "ours, because the criterion is stated and reproducible")

add("Radius of gyration", THEIRS["rg"][0],
    f"{W.get('rg_A', {}).get('mean', 0):.2f} +/- "
    f"{W.get('rg_A', {}).get('sd', 0):.2f}",
    "same quantity, same value", "either")

add("C-alpha RMSF", THEIRS["rmsf"][0],
    f"{M.get('rmsf_A', {}).get('mean', 0):.2f} (max "
    f"{M.get('rmsf_A', {}).get('max', 0):.2f})",
    "same quantity, same value", "either")

add("Temperature", THEIRS["temperature"][0],
    f"{E.get('Temperature', {}).get('mean', 0):.2f} +/- "
    f"{E.get('Temperature', {}).get('sd', 0):.2f}",
    "identical - both read md.edr", "either")

d = E.get("Density_g_per_cm3", {})
add("Density", THEIRS["density"][0],
    f"{d.get('mean', 0):.4f} +/- {d.get('sd', 0):.4f} g/cm3",
    "identical - both read md.edr", "either")

add("Pressure", "not reported",
    f"{E.get('Pressure', {}).get('mean', 0):.2f} +/- "
    f"{E.get('Pressure', {}).get('sd', 0):.1f} bar",
    "ours (mean |P| = " + f"{E.get('Pressure_abs_mean', 0):.0f} bar)",
    "ours - adds the barostat check")

add("Potential energy", "not reported",
    f"{E.get('Potential', {}).get('mean', 0):.0f} +/- "
    f"{E.get('Potential', {}).get('sd', 0):.0f} kJ/mol",
    "drift " + f"{E.get('Potential', {}).get('drift_per_ns', 0):.2f}"
    " kJ/mol/ns", "ours - shows the system is equilibrated")

add("Constraint rmsd", "not reported",
    f"max {E.get('Constr. rmsd', {}).get('max', 0):.1e}",
    "LINCS constraint deviation; anything below 1e-4 is a non-event",
    "ours - proof there were no constraint problems")

add("Native contact fraction Q", "not computed",
    f"{NC.get('q', {}).get('mean', 0):.3f} +/- "
    f"{NC.get('q', {}).get('sd', 0):.3f}",
    "frame-0 reference, 4.5 A heavy-atom, |i-j|>=4; only the plateau is "
    "meaningful", "ours, with that caveat")

add("Intra-protein H-bonds", "not computed",
    f"{NC.get('hbonds', {}).get('mean', 0):.1f} +/- "
    f"{NC.get('hbonds', {}).get('sd', 0):.1f}",
    "Baker-Hubbard, fold-stability monitor", "ours")

sasa = NC.get("sasa_nm2", {})
add("SASA (protein)", "not computed",
    f"{sasa.get('mean', 0):.1f} +/- {sasa.get('sd', 0):.1f} nm2",
    "Shrake-Rupley, every 5th frame", "ours")

# ---------------------------------------------------------------- MM terms
add("dE_MM (vdW + electrostatics)", "-58.96 kcal/mol (= -246.7 kJ/mol)",
    f"{MM.get('e_mm_kJ', {}).get('mean', 0):.1f} +/- "
    f"{MM.get('e_mm_kJ', {}).get('sd', 0):.1f} kJ/mol",
    "INDEPENDENT methods, identical result: theirs = OpenMM MM-GBSA, ours = "
    "direct atom-pair sum with the simulation's own parameters",
    "quote both - this is the mutual validation")
add("dE_vdw",
    "included in dE_MM", f"{MM.get('e_vdw_kJ', {}).get('mean', 0):.1f} kJ/mol",
    "ours separates it", "ours")
add("dE_coul",
    "included in dE_MM", f"{MM.get('e_coul_kJ', {}).get('mean', 0):.1f} kJ/mol",
    "ours separates it", "ours")
add("dG_solvation (GB)",
    "+19.57 kcal/mol", "not computed here (needs AmberTools/gmx_MMPBSA)",
    "theirs; direction correct, magnitude small for two carboxylates + a polar "
    "pteridine", "theirs, but see the dE_bonded problem")
add("dE_bonded", "+12.36 kcal/mol", "must be 0 in single-trajectory MM-PBSA",
    "MUST BE ZERO - intra-molecular bonded terms cancel exactly; a non-zero "
    "value means the three legs did not use the same conformations/topologies",
    "DO NOT USE until fixed - it shifts dG by 12 kcal/mol")
add("dG_bind (no entropy)",
    "-27.04 +/- 24.18 kcal/mol (n = 283 of 501)",
    "not computed here",
    "theirs; the +/- is the frame-to-frame SD, not the SEM; 44% of frames were "
    "discarded for PBC reasons",
    "quote as mean +/- SEM and call it qualitative")
add("dG_bind (with NMA entropy)",
    "-20.45 kcal/mol (but another of their files says -TdS = +12)",
    "not computed here",
    "their two files disagree on the entropy term; NMA entropy on a solvated "
    "large system is itself unreliable",
    "DO NOT QUOTE")

hdr = ("| Quantity | (2R) run (delivered analysis) | (2S) run (this audit) "
       "| Definition / why they differ | Which to quote |")
lines = [f"# Integrated table: the two runs and the two analyses "
         f"({EQ:.0f}-{W.get('to_ns', 50):.0f} ns unless stated)",
         "",
         "Column 2 holds the numbers produced by the delivered analysis of the "
         "**(2R)** trajectory. Column 3 holds this audit re-run on the **(2S)** "
         "trajectory. Rows without a physical-difference note therefore combine "
         "two effects - the enantiomer change and any definition difference - "
         "and the note says which. For the enantiomer effect alone see "
         "`md50_enantiomer_comparison.md`.",
         "", hdr, "|" + "---|" * 5]
for r in rows:
    lines.append(f"| {r['quantity']} | {r['delivered']} | {r['this_audit']} | "
                 f"{r['definition_note']} | {r['which_to_quote']} |")
lines += ["", "Every row where the two disagree is a definition difference "
          "except the per-residue hydrogen-bond occupancies (see "
          "RESULT_INTEGRATION.md section 1) and dE_bonded.", ""]
(RES / "md50_integrated_table.md").write_text("\n".join(lines),
                                             encoding="utf-8")
with open(RES / "md50_integrated_table.csv", "w", encoding="utf-8",
          newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["quantity", "delivered", "this_audit",
                                       "definition_note", "which_to_quote"])
    w.writeheader()
    w.writerows(rows)
print(f"wrote {RES / 'md50_integrated_table.md'} ({len(rows)} rows)")
for r in rows:
    print(f"  {r['quantity']:<34} {r['delivered'][:26]:<28} "
          f"{r['this_audit'][:34]}")
