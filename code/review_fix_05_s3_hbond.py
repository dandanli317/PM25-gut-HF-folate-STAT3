#!/usr/bin/env python -X utf8
"""review_fix_05_s3_hbond.py -- regenerate Supplementary Table S3.

The shipped S3 derives its per-residue hydrogen-bond percentage from
`audit/results_2R/md50_metrics.json`, which was produced before the
`seen_res` de-duplication was added to `md50_02_metrics.py`.  That file counts
BONDS per residue rather than FRAMES in which the residue has at least one
bond, so the (2R) column was inflated roughly two-fold:

    sum(hbond_pct_2R)          stale 270.8 pts -> 2.71 residue-level bonds/frame
    Table 3 bond count         1.45 per frame            <-- impossible
    Ala651  stale 96.3%  vs  Table 4 / S3.7  53.9%
    Tyr584  stale 87.0%  vs  Table 4 / S3.7  36.9%

The (2S) file is internally consistent (1.31 <= 1.37) and is kept unchanged.

This script reinstalls a correctly computed 2R metrics file (from
audit/results/md50_metrics_2R_fix.json) and rewrites S3 so that both runs use
one criterion, then asserts that residue-level counts never exceed the
frame-level bond count.
"""
from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
RES2R = ROOT / "audit" / "results_2R"
S3 = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S3_per_residue.csv"
FIX2R = RES / "md50_metrics_2R_fix.json"
CANON2R = RES2R / "md50_metrics.json"


def main() -> None:
    # 1. install the corrected 2R metrics as the canonical one (with a backup)
    bak = CANON2R.with_suffix(".json.bak_pre_hbond_fix")
    if not bak.exists():
        shutil.copy2(CANON2R, bak)
    shutil.copy2(FIX2R, CANON2R)

    met = {"2S": json.loads((RES / "md50_metrics.json").read_text(encoding="utf-8"))["window"],
           "2R": json.loads(CANON2R.read_text(encoding="utf-8"))["window"]}
    mm = {}
    for tag, base in (("2S", RES), ("2R", RES2R)):
        per = json.loads((base / "md50_mm_interaction.json").read_text(encoding="utf-8"))["per_residue"]
        mm[tag] = {r["residue"]: r for r in per}

    labels = met["2S"]["residue_labels"]
    assert labels == met["2R"]["residue_labels"], "residue label order differs"

    rows = []
    for i, lab in enumerate(labels):
        n_s, n_r = met["2S"]["n_frames"], met["2R"]["n_frames"]
        rows.append([
            lab, int(lab[3:]) - 579,
            round(met["2S"]["residue_contact_freq_pct"][i], 1),
            round(100.0 * met["2S"]["residue_hbond_frames"][i] / n_s, 1),
            round(mm["2S"].get(lab, {}).get("E_MM_kJ", 0.0), 2),
            round(mm["2S"].get(lab, {}).get("E_vdw_kJ", 0.0), 2),
            round(mm["2S"].get(lab, {}).get("E_coul_kJ", 0.0), 2),
            round(met["2R"]["residue_contact_freq_pct"][i], 1),
            round(100.0 * met["2R"]["residue_hbond_frames"][i] / n_r, 1),
            round(mm["2R"].get(lab, {}).get("E_MM_kJ", 0.0), 2),
            round(mm["2R"].get(lab, {}).get("E_vdw_kJ", 0.0), 2),
            round(mm["2R"].get(lab, {}).get("E_coul_kJ", 0.0), 2),
        ])

    with open(S3, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["residue", "residue_1_based",
                    "contact_pct_2S", "hbond_pct_2S", "E_MM_2S", "E_vdW_2S", "E_coul_2S",
                    "contact_pct_2R", "hbond_pct_2R", "E_MM_2R", "E_vdW_2R", "E_coul_2R"])
        w.writerows(rows)

    # 2. verify the invariants the table exists to support
    checks = {}
    for tag, col_pct, col_e, n in (("2S", 3, 4, met["2S"]["n_frames"]),
                                   ("2R", 8, 9, met["2R"]["n_frames"])):
        sum_pct = sum(r[col_pct] for r in rows)
        sum_e = sum(r[col_e] for r in rows)
        bonds = met[tag]["pl_hbonds"]["mean"]
        checks[tag] = {
            "hbond_pct_sum": round(sum_pct, 1),
            "residue_level_per_frame": round(sum_pct / 100.0, 2),
            "frame_level_bonds_per_frame": round(bonds, 3),
            "residue_le_bonds": sum_pct / 100.0 <= bonds + 0.05,
            "E_MM_sum": round(sum_e, 2),
        }
    print(json.dumps(checks, indent=1))
    for tag in ("2S", "2R"):
        c = checks[tag]
        assert c["residue_le_bonds"], f"{tag}: residue-level H-bonds exceed bond count"
    assert abs(checks["2S"]["E_MM_sum"] + 259.0) < 0.05, "2S energy sum drifted"
    assert abs(checks["2R"]["E_MM_sum"] + 246.68) < 0.05, "2R energy sum drifted"
    print("\ninvariants hold: residue-level <= frame-level bonds, and the "
          "per-residue dE_MM columns still sum to the reported totals")
    print(f"wrote {S3}")
    print(f"installed corrected 2R metrics; backup {bak.name}")


if __name__ == "__main__":
    main()
