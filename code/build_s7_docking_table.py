#!/usr/bin/env python -X utf8
"""build_s7_docking_table.py -- rebuild the authoritative docking table (Supplementary Table S7).

The screen was run against eight target structures and twelve ligands, giving 96
pairs, of which four structures produced poses and four returned no output modes
at all. The shipped `vina_docking_affinity_matrix.tsv` is that 8 x 12 grid.

Two derived tables in the workspace are *not* authoritative and are not used here:
`workspace_split/vina_docking_full_results.tsv` carries a KEAP1 row that does not
exist in the 8 x 12 grid and whose twelve values duplicate the TP53 row for eleven
of twelve ligands, and `audit/corrected/*.corrected.tsv` inherited that row. Every
number in the manuscript and in Figures 4A and S3 is taken from the grid built
here.

Outputs
    audit/corrected/vina_docking_full_results.original96.tsv   (working data)
    manuscript/supplementary/Supplementary_Table_S7_docking_scores.csv   (shipped)
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission" / "datasets" / "vina_docking_affinity_matrix.tsv"
TARGETS = ROOT / "workspace_split" / "PM25_HF_Project_Package_v3" / "02_Datasets" / "Molecular_Docking" / "docking_core_targets.tsv"
STRONG = ROOT / "workspace_split" / "PM25_HF_Project_Package_v3" / "02_Datasets" / "Molecular_Docking" / "vina_docking_strong_binding.tsv"

# internal ligand key -> column heading in the affinity matrix
LIGANDS = [
    ("folate", "Folic Acid"), ("cholic_acid", "Cholic Acid"), ("resveratrol", "Resveratrol"),
    ("indole_3_propionic", "Indole-3-propionic"), ("aspirin", "Aspirin"),
    ("lactic_acid", "Lactic Acid"), ("indole", "Indole"), ("GABA", "GABA"),
    ("butyric_acid", "Butyric Acid"), ("propionic_acid", "Propionic Acid"),
    ("acetic_acid", "Acetic Acid"), ("hydrogen_sulfide", "Hydrogen Sulfide"),
]
FIELDS = ["Receptor", "PDB_ID", "Ligand", "Ligand_Name", "Best_Affinity_kcal_mol",
          "Top5_Modes", "Docking_Status"]


def main() -> None:
    pdb = {r["Target"].strip().upper(): r["PDB_ID"].strip()
           for r in csv.DictReader(TARGETS.open(encoding="utf-8"), delimiter="\t")}
    top5 = {(r["Receptor"].strip().upper(), r["Ligand"].strip().lower()): r["Top5_Modes"].strip()
            for r in csv.DictReader(STRONG.open(encoding="utf-8"), delimiter="\t")}

    rows = list(csv.reader(MATRIX.open(encoding="utf-8"), delimiter="\t"))
    header, body = rows[0], [r for r in rows[1:] if r]
    col = {h.strip(): i for i, h in enumerate(header)}

    out = []
    for r in body:
        receptor = r[0].strip().upper()
        for key, heading in LIGANDS:
            value = r[col[heading]].strip()
            has_pose = value not in ("", "N/A", "NA", "nan")
            out.append({
                "Receptor": receptor,
                "PDB_ID": pdb.get(receptor, ""),
                "Ligand": key,
                "Ligand_Name": heading,
                "Best_Affinity_kcal_mol": f"{float(value):.2f}" if has_pose else "N/A",
                "Top5_Modes": top5.get((receptor, key), ""),
                "Docking_Status": "ok" if has_pose else "FAILED_no_vina_output_modes",
            })

    work = ROOT / "audit" / "corrected" / "vina_docking_full_results.original96.tsv"
    with work.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(out)

    ship = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S7_docking_scores.csv"
    with ship.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(out)

    ok = sum(1 for r in out if r["Docking_Status"] == "ok")
    missing = [r["Receptor"] for r in out if not r["PDB_ID"]]
    print(f"  wrote {len(out)} rows to {work.relative_to(ROOT)} and {ship.relative_to(ROOT)}")
    print(f"  successful {ok}, failed {len(out) - ok}")
    print(f"  receptors {sorted({r['Receptor'] for r in out})}")
    print(f"  missing PDB IDs: {missing or 'none'}")


if __name__ == "__main__":
    main()
