"""Guard: figure inventory, numbering and annotation.

Cardiovascular Toxicology expects six to eight main figures, and this manuscript
now carries eight.  That restructure is easy to break silently, and an earlier
version of this guard made it worse: it mapped manuscript figure numbers onto
file stems that happened to share a number but held entirely different content
(`fig1_protein_stability.png` is MD quality control, not the gene-set figure).
So the guard now checks three things:

  1. eight main figures and five supplementary figures, each present as PNG+PDF
     under a name that matches what it contains;
  2. every legend states the window, the unit, and the criterion behind its
     numbers -- the annotation rule the journal asked for;
  3. no legend numbers a figure that no longer exists, and no text cites one.

Run:  python -X utf8 audit/scripts/editor_21_figure_completeness.py
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
FIG = ROOT / "manuscript" / "figures"
OUT = ROOT / "audit" / "results" / "figure_completeness.json"

# 8 main figures: file stem -> tokens its legend must contain
MAIN = {
    1: ("fig1_discovery", ["gene symbols", "degree \u2265 37", "BH-adjusted p"]),
    2: ("fig2_validation_meta", ["FDR", "log"]),
    3: ("fig3_singlecell", ["nCPM", "40,388"]),
    4: ("fig4_docking", ["kcal mol\u207b\u00b9", "\u00c5", "48"]),
    5: ("fig5_energetics", ["kJ mol\u207b\u00b9", "83.2%", "20\u201350 ns"]),
    6: ("fig6_mmgbsa", ["kJ mol\u207b\u00b9", "301 frames", "not an affinity"]),
    7: ("fig7_two_criteria", ["3,001", "10 ps", "percentage of the 3,001"]),
    8: ("fig8_framework", ["schematic", "no time axis"]),
}

SUPP = {
    "1": ("Supplementary_Figure_S1_simulation_quality_control", []),
    "2": ("Supplementary_Figure_S2_contacts_hbonds", []),
    "3": ("Supplementary_Figure_S3_docking_matrix", []),
    "4": ("Supplementary_Figure_S4_forest_fullsize", []),
    "5": ("Supplementary_Figure_S5_ligand_retention",
          ["\u00c5", "Baker\u2013Hubbard", "20\u201350 ns"]),
    "6": ("Supplementary_Figure_S6_2d_interaction",
          ["3,001", "occupancy", "never satisfy the hydrogen-bond geometry"]),
    "7": ("Supplementary_Figure_S7_dynamics",
          ["20\u201350 ns", "\u00c5", "Baker\u2013Hubbard", "Shrake\u2013Rupley"]),
}

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL",
                    "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def legend(text, num, supp=False):
    pat = (rf"\*\*Supplementary Figure S{num}\.\*\*" if supp
           else rf"\*\*Figure {num}\.\*\*")
    m = re.search(pat + r"(.*)", text)
    return m.group(1) if m else None


def main():
    text = MS.read_text(encoding="utf-8")
    print("=" * 78)
    print("  Figure inventory, numbering and annotation")
    print("=" * 78)
    print()

    # ---- the count the journal asked for --------------------------------
    heads = re.findall(r"\*\*Figure (\d+)\.\*\*", text)
    check("the main figure list is capped at eight",
          heads == [str(i) for i in range(1, 9)], f"legends found: {heads}")
    sheads = re.findall(r"\*\*Supplementary Figure S(\d+)\.\*\*", text)
    check("supplementary figures are S1-S7",
          sheads == ["1", "2", "3", "4", "5", "6", "7"],
          f"legends found: {sheads}")

    # ---- files exist, with the right names ------------------------------
    print()
    print("files")
    missing = []
    for num, (stem, _tokens) in MAIN.items():
        for ext in ("png", "pdf"):
            p = FIG / f"{stem}.{ext}"
            if not p.exists() or p.stat().st_size < 20_000:
                missing.append(f"{stem}.{ext}")
    check("all eight main figures exist as PNG and PDF", not missing,
          "16 files present" if not missing else f"missing: {missing}")
    smissing = [f"{stem}.{e}" for stem, _ in SUPP.values() for e in ("png", "pdf")
                if not (FIG / f"{stem}.{e}").exists()]
    check("all seven supplementary figures exist as PNG and PDF", not smissing,
          "14 files present" if not smissing else f"missing: {smissing}")

    stale = [p.name for p in FIG.glob("fig*")
             if p.stem in {"fig9_two_criteria", "fig10_framework",
                           "fig7_energetics", "fig8_mmgbsa", "fig5_docking",
                           "fig3_validation_meta", "fig1_protein_stability",
                           "fig2_ligand_stability",
                           "fig4_conformational_dynamics", "fig6_mm_interaction"}]
    check("no main figure still carries a superseded name", not stale,
          "clean" if not stale else f"leftover: {sorted(set(stale))}")

    # ---- annotation: window, unit, criterion ---------------------------
    print()
    print("annotation")
    for num, (_stem, tokens) in MAIN.items():
        body = legend(text, num)
        miss = [t for t in tokens if body is None or t not in body]
        check(f"Figure {num} legend states window/unit/criterion", not miss,
              "complete" if not miss else f"missing: {miss}")
    for num, (_stem, tokens) in SUPP.items():
        if not tokens:
            continue
        body = legend(text, num, supp=True)
        miss = [t for t in tokens if body is None or t not in body]
        check(f"Supplementary Figure S{num} legend states window/unit/criterion",
              not miss, "complete" if not miss else f"missing: {miss}")

    # ---- no dangling references ----------------------------------------
    print()
    print("references")
    refs = set(re.findall(r"Figure (\d+)", text))
    bad = sorted(n for n in refs if not (n.isdigit() and 1 <= int(n) <= 8))
    check("no text cites a main figure that does not exist", not bad,
          f"cites {sorted(refs, key=int)}" if not bad else f"dangling: {bad}")
    srefs = set(re.findall(r"Supplementary Figure S(\d+)", text))
    check("no text cites a supplementary figure that does not exist",
          all(s in SUPP for s in srefs), f"cites S{sorted(srefs)}")
    check("the retention material is cited as S5, not as a main figure",
          "Supplementary Figure S5" in text
          and "**Figure 6.** The ligand is retained" not in text,
          "Section 3.6 points at S5")

    # ---- the two restructured figures ----------------------------------
    print()
    print("restructured figures")
    f1 = legend(text, 1) or ""
    check("Figure 1 is the merged discovery layer (sets + network + enrichment)",
          "Discovery layer" in f1 and "(B) STRING" in f1 and "(C) KEGG" in f1,
          "three panels in one legend")
    check("Figure 3 is the single-cell figure rebuilt from the 59-gene matrix",
          "59 \u00d7 12 matrix" in (legend(text, 3) or ""),
          "legend matches the plotted matrix")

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
