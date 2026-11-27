"""Guard: the two-criteria numbers in the manuscript must match the artefacts.

Figure 9 exists because two definitions of a protein-ligand contact are in
circulation and their tables are not interchangeable. That argument only holds
if every number quoted for it is reproducible, so this script recomputes each
one from audit/results/md50_two_criteria_summary.json (written by
md50_27_two_criteria.py) and from the per-pair CSVs, then requires the exact
rendered value in the manuscript.

It also polices the specific defect that motivated the figure: Table 3 used to
carry a "loose polar contact" row whose value was smaller than the strict
hydrogen-bond row above it, which is impossible for a superset criterion, and
whose provenance could not be reproduced.

Run:  python -X utf8 audit/scripts/editor_14_criteria_consistency.py
"""

from __future__ import annotations

import csv
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
SUM = ROOT / "audit" / "results" / "md50_two_criteria_summary.json"
FIG = ROOT / "manuscript" / "figures"
OUT = ROOT / "audit" / "results" / "criteria_consistency.json"

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL",
                    "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def pairs(tag):
    with open(ROOT / "audit" / "results" / f"md50_two_criteria_{tag}.csv",
              encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def main():
    text = MS.read_text(encoding="utf-8")
    s = json.loads(SUM.read_text(encoding="utf-8"))

    print("=" * 78)
    print("  Criterion-consistency guard: both definitions on the same frames")
    print("=" * 78)
    print()

    # ---- the figure exists ------------------------------------------------
    print("figure artefacts")
    for ext in ("png", "pdf"):
        p = FIG / f"fig7_two_criteria.{ext}"
        check(f"Figure 9 {ext} exists and is non-trivial",
              p.exists() and p.stat().st_size > 20_000,
              f"{p.name}: {p.stat().st_size if p.exists() else 0} bytes")

    # ---- the two criteria were evaluated on identical frames --------------
    print()
    print("same-trajectory requirement")
    same = (s["2S"]["n_frames"] == s["2R"]["n_frames"] == 3001
            and s["2S"]["dt_ps"] == s["2R"]["dt_ps"] == 10.0
            and tuple(s["2S"]["window_ns"]) == tuple(s["2R"]["window_ns"]))
    check("both enantiomers analysed over the same window and sampling",
          same,
          f"window {s['2S']['window_ns']} ns, {s['2S']['n_frames']} frames, "
          f"dt {s['2S']['dt_ps']:.0f} ps for both")
    check("the manuscript states that window",
          "20–50 ns, 3,001 frames" in text,
          "Table 3 title and Methods both give 20–50 ns / 3,001 frames")

    # ---- set relations ----------------------------------------------------
    print()
    print("set relations")
    for tag in ("2S", "2R"):
        d = s[tag]
        check(f"({tag}) every hydrogen bond is inside the contact set",
              d["pairs"]["strict_only"] == 0,
              f"strict-only pairs = {d['pairs']['strict_only']}")
        check(f"({tag}) the contact set is larger than the H-bond set",
              d["pairs"]["loose"] > d["pairs"]["strict"],
              f"{d['pairs']['loose']} contacts vs {d['pairs']['strict']} H-bonds")
        check(f"({tag}) per-frame loose mean exceeds strict mean",
              d["per_frame"]["loose_mean"] > d["per_frame"]["strict_mean"],
              f"{d['per_frame']['loose_mean']:.2f} vs "
              f"{d['per_frame']['strict_mean']:.2f} pairs per frame")

    # ---- numbers quoted in Table 3 ---------------------------------------
    print()
    print("Table 3 rows")
    for tag, label in (("2S", "(2S) natural"), ("2R", "(2R) control")):
        pf = s[tag]["per_frame"]
        loose = (f"{pf['loose_mean']:.2f} ± {pf['loose_sd']:.2f} / "
                 f"{pf['frames_with_loose_pct']}%")
        check(f"{label}: loose row matches the artefact",
              loose in text, f"expected '{loose}'")
    for tag in ("2S", "2R"):
        pf = s[tag]["per_frame"]
        strict = (f"{pf['strict_mean']:.2f} ± {pf['strict_sd']:.2f} / "
                  f"{pf['frames_with_strict_pct']:.0f}%")
        check(f"({tag}) strict row still matches the artefact",
              strict in text, f"expected '{strict}'")

    stale = ["1.03 ± 0.79", "75.3%", "1.31 / 80.1%"]
    found = [x for x in stale if x in text]
    check("the unreproducible loose row is gone from the manuscript",
          not found,
          "no trace of the old row" if not found else f"still present: {found}")

    # ---- numbers quoted in the text --------------------------------------
    print()
    print("numbers quoted in Results 3.7")
    for tag in ("2S", "2R"):
        n_l, n_s = s[tag]["pairs"]["loose"], s[tag]["pairs"]["strict"]
        check(f"({tag}) pair counts quoted as {n_l} and {n_s}",
              f"**{n_l}**" in text and f"**{n_s}**" in text,
              f"{n_l} contacts / {n_s} hydrogen bonds")

    share_lo = 100 * s["2S"]["pairs"]["strict"] / s["2S"]["pairs"]["loose"]
    share_hi = 100 * s["2R"]["pairs"]["strict"] / s["2R"]["pairs"]["loose"]
    rng = f"{share_lo:.0f}–{share_hi:.0f}%"
    check(f"the 'proximity not bond' fraction matches ({rng})",
          rng in text, f"{share_lo:.1f}% and {share_hi:.1f}%")

    # ---- the per-pair examples -------------------------------------------
    print()
    print("per-pair examples")
    examples = [
        ("2S", "ALA682", "O", "O1", 81.3, 87.3, "81.3", "87.3"),
        ("2S", "LYS642", "N", "O6", 0.0, 48.3, "none", "48.3"),
        ("2R", "ALA651", "N", "O3", 3.0, 64.9, "3.0", "64.9"),
    ]
    for tag, res, patom, lig, exp_strict, exp_loose, qs, ql in examples:
        row = next((r for r in pairs(tag)
                    if r["protein_residue"] == res
                    and r["protein_atom"] == patom
                    and r["ligand_atom"] == lig), None)
        ok = (row is not None
              and abs(float(row["strict_pct"]) - exp_strict) < 0.05
              and abs(float(row["loose_pct"]) - exp_loose) < 0.05
              and qs in text and ql in text)
        check(f"({tag}) {res} {patom}···{lig} quoted as {qs} / {ql}",
              ok,
              "reproduces" if ok else
              (f"artefact has {row['strict_pct']} / {row['loose_pct']}"
               if row else "pair not found in the artefact"))

    # ---- figure numbering -------------------------------------------------
    print()
    print("figure numbering")
    check("Figure 7 is the criteria comparison",
          "**Figure 7.** The same trajectories under two definitions" in text,
          "legend present")
    check("Figure 8 is the framework",
          "**Figure 8.** The framework and its evidence hierarchy" in text,
          "legend present")
    check("the evidence-hierarchy table points at the framework as Figure 8",
          "drawn in Figure 8" in text and "drawn in Figure 9" not in text,
          "the framework is Figure 8 and the table cites it")
    check("Results 3.7 cites Figure 7",
          re.search(r"the difference is not cosmetic \(Figure 7\)", text) is not None,
          "the paragraph that needs the figure cites it")

    # ---- Table 4 must agree with the same analysis -----------------------
    # md50_23 writes Table 4 from an independent code path; after the periodic
    # image repair it must land on the same occupancies as md50_27.  Before the
    # repair it reported 79.5 / 46.7 / 34.6 against 81.3 / 50.4 / 36.5.
    print()
    print("Table 4 vs Figure 9 (two implementations, one criterion)")
    for tag, fname in (("2S", "md50_hbond_identity.csv"),
                       ("2R", "md50_hbond_identity2R.csv")):
        path = ROOT / "audit" / "results" / fname
        if not path.exists():
            check(f"({tag}) {fname} present", False, "missing")
            continue
        with path.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        figpairs = pairs(tag)
        top = rows[0]
        same = next((r for r in figpairs
                     if r["protein_residue"] == top["protein_residue"]
                     and r["protein_atom"] == top["protein_atom"]
                     and r["ligand_atom"] == top["ligand_atom"]), None)
        check(f"({tag}) both code paths agree on the leading hydrogen bond",
              same is not None
              and abs(float(same["strict_pct"]) - float(top["pct_of_window"])) < 0.15,
              f"{top['protein_residue']} {top['protein_atom']}···"
              f"{top['ligand_atom']}: Table 4 {top['pct_of_window']}% vs "
              f"Figure 9 {same['strict_pct'] if same else 'n/a'}%")
        check(f"({tag}) Table 4 total frames match the production window",
              abs(float(top["frames"]) / 3001 * 100 - float(top["pct_of_window"])) < 0.15,
              f"{top['frames']} frames = {top['pct_of_window']}% of 3,001")
        # every row of Table 4 must appear in the manuscript with its percentage
        miss = [r for r in rows[:6]
                if f"**{r['pct_of_window']}**" not in text
                and f" {r['pct_of_window']} " not in text]
        check(f"({tag}) the top Table 4 percentages appear in the manuscript",
              not miss,
              f"{6 - len(miss)}/6 present")

    stale_t4 = ["79.5", "46.7 of frames", "34.6"]
    t4_hits = [x for x in stale_t4 if x in text]
    check("the pre-repair Table 4 percentages are gone from the manuscript",
          not t4_hits,
          "no trace of 79.5 / 34.6" if not t4_hits else f"still present: {t4_hits}")

    nfail = sum(1 for r in results if r["status"] == "FAIL")
    print()
    print("=" * 78)
    print(f"  {len(results) - nfail} PASS, {nfail} FAIL across {len(results)} checks")
    if nfail:
        print("    FAILED: " + ", ".join(r["check"] for r in results
                                        if r["status"] == "FAIL"))
    print("=" * 78)
    OUT.write_text(json.dumps(results, ensure_ascii=False, indent=1),
                   encoding="utf-8")
    print(f"\n  wrote {OUT}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
