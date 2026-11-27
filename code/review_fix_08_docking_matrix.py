#!/usr/bin/env python -X utf8
"""review_fix_08_docking_matrix.py -- rebuild the summary matrix from the results.

The shipped `vina_docking_affinity_matrix.corrected.tsv` disagrees with the
shipped `vina_docking_full_results.corrected.tsv` that it is supposed to
summarise:

  * it has no KEAP1 row, although KEAP1 has twelve scored poses, supplies the
    second-highest score in the screen (-8.38) and is cited in Section 3.5;
  * it still carries TP53, GATA4 and SP1, which the full-results file does not
    contain and which the manuscript says are excluded;
  * it marks GATA4 and SP1 "ok" while giving them no scores.

Any figure or table built from the matrix would therefore contradict the
manuscript.  This script regenerates the matrix from the full results so that
the two files agree, and writes the same failure statuses the manuscript
describes (failed runs are `N/A`, not 0.00).
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "audit" / "corrected" / "vina_docking_full_results.corrected.tsv"
OUTM = ROOT / "audit" / "corrected" / "vina_docking_affinity_matrix.corrected.tsv"
LIG_ORDER = ["Butyric Acid", "Acetic Acid", "Propionic Acid", "Lactic Acid",
             "Indole", "Indole-3-propionic", "GABA", "Hydrogen Sulfide",
             "Cholic Acid", "Folic Acid", "Aspirin", "Resveratrol"]
REC_ORDER = ["STAT3", "KEAP1", "PPARG", "NFKB1", "AHR", "FOXO3"]


def main() -> None:
    bak = OUTM.with_suffix(".tsv.bak_pre_rebuild")
    if not bak.exists():
        shutil.copy2(OUTM, bak)

    rows = list(csv.DictReader(open(SRC, encoding="utf-8-sig"), delimiter="\t"))
    cells: dict[str, dict[str, str]] = {}
    status: dict[str, str] = {}
    for r in rows:
        rec = (r["Receptor"] or "").strip().upper()
        lig = (r["Ligand_Name"] or "").strip()
        if not rec or not lig:
            continue
        cells.setdefault(rec, {})
        score = (r["Best_Affinity_kcal_mol"] or "").strip()
        cells[rec][lig] = score if score not in ("", "N/A", "NA") else "N/A"
        status[rec] = (r["Docking_Status"] or "").strip()

    recs = [r for r in REC_ORDER if r in cells] + sorted(set(cells) - set(REC_ORDER))
    with open(OUTM, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Receptor"] + LIG_ORDER + ["Docking_Status"])
        for rec in recs:
            w.writerow([rec] + [cells[rec].get(l, "N/A") for l in LIG_ORDER]
                       + [status[rec]])

    n_ok = sum(1 for v in status.values() if v == "ok")
    n_fail = sum(1 for v in status.values() if v != "ok")
    scored = sum(1 for rec in recs for l in LIG_ORDER
                 if cells[rec].get(l, "N/A") != "N/A")
    print(f"receptors written : {len(recs)} -> {recs}")
    print(f"status ok / failed: {n_ok} / {n_fail}")
    print(f"numeric cells     : {scored}  (expected 4 successful receptors x 12 = 48)")
    print(f"KEAP1 present     : {'KEAP1' in cells}")
    print(f"TP53 / GATA4 / SP1 removed: "
          f"{[g for g in ('TP53','GATA4','SP1') if g not in cells]}")
    print(f"backup: {bak.name}")


if __name__ == "__main__":
    main()
