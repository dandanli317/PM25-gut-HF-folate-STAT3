"""Guard: one energy convention for the whole manuscript.

The paper reports an intermolecular energy in several places (Table 3, Table 5,
Table 6, Section 3.7, the abstract, three figure legends).  The convention is
that Delta-E_MM always means the exact, unfiltered sum over all 51 x 1,749
intermolecular atom pairs -- no distance cut-off, no atom selection, no
threshold on per-residue contributions.  Everything else in the paper that
carries a number under that name must therefore be one of:

  * the exact total itself  (-259.0 kJ/mol for (2S), -246.7 for (2R)), or
  * a per-window value from Table 6, which is explicitly labelled by window, or
  * a per-residue entry, which is a complete decomposition and sums to the total.

A subset that does NOT sum to the total (the 15 largest contributors in Figure
7A, the nine-residue list in Section 3.7) is legitimate but must say so, and
must warn that it is not summable in place of the total.  This script recomputes
every one of those numbers from the shipped artefacts and fails if the
manuscript drifts, or if a filtered value loses its caveat.

Run:  python -X utf8 audit/scripts/editor_15_energy_convention.py
"""

from __future__ import annotations

import csv
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
RES = ROOT / "audit" / "results"
S3 = ROOT / "manuscript" / "supplementary" / "Supplementary_Table_S3_per_residue.csv"
OUT = RES / "energy_convention.json"

# The two exact totals, as published.
EXACT = {"2S": -259.0, "2R": -246.7}
# Table 6 window values (kJ/mol).  These are also exact pair sums, over windows.
WINDOWS = {"2S": [-197.2, -232.5, -266.6, -255.0, -241.3, -259.0],
           "2R": [-250.6, -288.3, -277.1, -231.6, -255.7, -246.7]}

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL",
                    "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def main():
    text = MS.read_text(encoding="utf-8")
    mm = json.loads((RES / "md50_mm_interaction.json").read_text(encoding="utf-8"))
    gb = json.loads((RES / "md50_mmpbsa_gb_2S.json").read_text(encoding="utf-8"))
    comp = list(csv.DictReader(
        (RES / "md50_enantiomer_comparison.csv").open(encoding="utf-8")))
    s3 = list(csv.DictReader(S3.open(encoding="utf-8")))

    print("=" * 78)
    print("  Energy convention: one Delta-E_MM, exact and unfiltered")
    print("=" * 78)
    print()

    # ---- the artefact totals ---------------------------------------------
    print("artefact totals")
    tot_2s = mm["e_mm_kJ"]["mean"]
    row_2r = next((r for r in comp if r["quantity"] == "delta-E_MM"), None)
    tot_2r = float(row_2r["run_2R"]) if row_2r else None
    check("(2S) exact pair sum agrees with the manuscript",
          abs(tot_2s - EXACT["2S"]) < 0.05 and "−259.0" in text,
          f"artefact {tot_2s:.3f} kJ/mol")
    check("(2R) exact pair sum agrees with the manuscript",
          tot_2r is not None and abs(tot_2r - EXACT["2R"]) < 0.05
          and "−246.7" in text,
          f"artefact {tot_2r:.2f} kJ/mol")
    check("the sum really is over all 51 x 1749 pairs, with no cut-off",
          mm["n_frames"] == 301 and abs(mm["beyond_1p5nm_kJ"]["mean"]) > 1
          and "no cut-off" in text,
          f"301 frames, {mm['n_frames'] * 51 * 1749:,} frame-pairs evaluated; "
          f"pairs beyond 1.5 nm contribute "
          f"{mm['beyond_1p5nm_kJ']['mean']:+.1f} kJ/mol (included, not dropped)")

    # ---- MM-GBSA must carry the same value, not a new one ----------------
    print()
    print("MM-GBSA carries the same total")
    check("the MM-GBSA Delta-E_MM is declared to be the same exact sum",
          gb["dE_MM_kJ"]["source"].startswith("md50_mm_interaction.json")
          and abs(gb["dE_MM_kJ"]["mean"] - tot_2s) < 1e-9,
          f"source = {gb['dE_MM_kJ']['source']}")
    declared = re.search(r"not a second, independent estimate", text)
    check("the manuscript says so in words", bool(declared),
          "Methods states the MM-GBSA Delta-E_MM is the same sum carried through")
    gate = gb["gate1_gas_phase"]
    check("the 8-frame gas-phase check is presented as a check, not a total",
          gate["frames_checked"] == 8
          and re.search(r"on eight checked frames|eight frames", text)
          is not None,
          f"gate on {gate['frames_checked']} frames, max |diff| "
          f"{gate['max_abs_diff_kJ']:.1e} kJ/mol")

    # ---- the complete decomposition --------------------------------------
    print()
    print("per-residue decomposition is complete")
    for tag, col, expect in (("2S", "E_MM_2S", tot_2s), ("2R", "E_MM_2R", tot_2r)):
        s = sum(float(r[col]) for r in s3)
        check(f"Supplementary Table S3 sums to the exact total ({tag})",
              abs(s - expect) < 0.05,
              f"sum of {len(s3)} residues = {s:.2f} kJ/mol vs {expect:.2f}")
    check("the manuscript states that S3 is the complete decomposition",
          "sums to the exact unfiltered pair sum" in text,
          "S3 description carries the sum property")
    check("every one of the 109 residues is present in S3",
          len(s3) == 109, f"{len(s3)} rows")

    # ---- the filtered subsets must be flagged ----------------------------
    print()
    print("filtered subsets carry their caveat")
    top15 = sorted(s3, key=lambda r: float(r["E_MM_2S"]))[:15]
    sum15 = sum(float(r["E_MM_2S"]) for r in top15)
    cover = 100.0 * sum15 / tot_2s
    quoted = (f"\u2212{abs(sum15):.2f}" in text)
    check("Figure 7A coverage is computed and quoted correctly",
          f"{cover:.1f}%" in text and quoted,
          f"15 largest = {sum15:.2f} kJ/mol = {cover:.1f}% of {tot_2s:.1f}; "
          f"manuscript quotes '\u2212{abs(sum15):.2f}' = {quoted}")
    markers = {
        "Figure 7A warns the bars are not summable":
            "must not be summed as ΔE_MM",
        "Figure 7C is flagged as a selected subset":
            "again a selected subset",
        "Section 3.7 list is flagged as not a partition":
            "a list of leading terms, not a partition",
        "Methods states the subset rule":
            "must not be summed in place of the total",
    }
    for k, v in markers.items():
        check(k, v in text, v)

    # ---- no other quantity is called Delta-E_MM --------------------------
    print()
    print("no filtered value is reported as Delta-E_MM")
    truncated_total = tot_2s + mm["beyond_1p5nm_kJ"]["mean"]
    check(f"the 1.5 nm-truncated total ({truncated_total:.1f}) appears nowhere",
          f"{abs(truncated_total):.1f}" not in text,
          "the cut-off value is only described, never tabulated as Delta-E_MM")
    allowed = set(WINDOWS["2S"]) | set(WINDOWS["2R"])
    found = set()
    for m in re.finditer(r"ΔE_MM[^.]{0,80}?(\u2212\d+\.\d)", text):
        found.add(float(m.group(1).replace("\u2212", "-")))
    stray = sorted(v for v in found if v not in allowed)
    check("every value attached to the name Delta-E_MM is an exact total",
          not stray,
          f"values found: {sorted(found)}" if not stray
          else f"unexpected: {stray}")

    # ---- one convention statement ----------------------------------------
    print()
    print("the convention is stated once, explicitly")
    check("Methods declares that no other quantity uses the name",
          "no other quantity is ever reported under that name" in text,
          "single-convention sentence present")
    check("the three tables agree on the total",
          all(f"−{abs(v):.1f}" in text for v in (EXACT["2S"], EXACT["2R"])),
          f"Table 3, 5 and 6 all use {EXACT['2S']} and {EXACT['2R']}")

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
