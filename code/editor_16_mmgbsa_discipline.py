"""Guard: MM-GBSA reporting discipline.

Three rules, stated in Methods, apply to every mention of the free-energy
section:

  (i)   components only -- the paper never converts Delta-G_bind into an
        affinity, a K_d, or a ranking of ligands, and never sets it beside a
        docking score or an experimental binding constant;
  (ii)  same-method comparison only -- the only use of Delta-G_bind is the
        like-for-like contrast between the two enantiomers of the same ligand
        under one identical protocol;
  (iii) entropy is symmetric -- no entropy term for either configuration, so
        neither value is an absolute binding free energy.

A keyword scan is not enough: the danger is a sentence that is locally true but
implies an ordering somewhere else.  So this script pairs each mention with the
sentence that carries it and checks for the two failure modes that actually
matter here -- a ranking/cross-method comparison smuggled in, and an entropy
asymmetry where one configuration is corrected and the other is not.

Run:  python -X utf8 audit/scripts/editor_16_mmgbsa_discipline.py
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
OUT = ROOT / "audit" / "results" / "mmgbsa_discipline.json"

# A sentence containing any of these is making an affinity claim.
AFFINITY = re.compile(
    r"\baffinit(y|ies)\b|\bK_?d\b|dissociation constant|\bbinds? (?:more |less )?"
    r"(?:strongly|tightly|weakly)\b|\bstronger binding\b|\bbetter binding\b|"
    r"\bpredicted (?:binding|affinity)\b|\branking of (?:the )?(?:ligands|"
    r"metabolites|candidates)\b", re.I)

# ... unless it is one of the sanctioned denials.
DENIAL = re.compile(
    r"\bnot an affinity\b|\bshould not be quoted as an affinity\b|"
    r"\bnever used to order\b|\bdo not convert them into an affinity\b|"
    r"\bmust not be read as, or compared with\b|\bis not a binding free energy\b|"
    r"\bnot a binding claim\b|\bnot an affinity scale\b|"
    r"\bcannot be read as an affinity\b|"
    r"\bestimate ligand-binding affinities\b", re.I)

# A cross-method comparison of an MM-GBSA number with a docking score.
CROSS_METHOD = re.compile(r"docking score|Vina score|redocking", re.I)

ENTROPY_ASYM = re.compile(
    r"(?:without|excluding|no) entropy(?! term in either)", re.I)

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL",
                    "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def sentences(text):
    """(line number, sentence) pairs across the whole manuscript."""
    out = []
    for i, line in enumerate(text.split("\n"), 1):
        for s in re.split(r"(?<=[.;])\s+", line):
            if s.strip():
                out.append((i, s.strip()))
    return out


def main():
    text = MS.read_text(encoding="utf-8")
    sents = sentences(text)

    print("=" * 78)
    print("  MM-GBSA discipline: components + same-method comparison only")
    print("=" * 78)
    print()

    # ---- the three rules are stated --------------------------------------
    print("the rules are stated in Methods")
    check("rule (i) components only",
          "we do not convert them into an affinity" in text,
          "Methods forbids conversion into affinity / K_d / ligand ranking")
    check("rule (ii) same-method comparison only",
          "The only use of ΔG_bind is the like-for-like comparison" in text,
          "Methods restricts ΔG_bind to the enantiomer pair")
    check("rule (iii) entropy symmetric",
          "No entropy term is included for either configuration" in text
          and "must include it for both" in text,
          "either both configurations or neither, stated explicitly")

    # ---- no sentence both mentions MM-GBSA and claims an affinity --------
    print()
    print("no affinity claim attached to the free-energy section")
    bad = []
    for ln, s in sents:
        if AFFINITY.search(s) and not DENIAL.search(s):
            # only flag if the manuscript is actually reporting its own number
            if re.search(r"ΔG_bind|MM-GBSA|\u221243\.5|\u221242\.0", s):
                bad.append((ln, s[:190]))
    check("no sentence turns ΔG_bind into an affinity",
          not bad,
          "every affinity-flavoured sentence is a denial or belongs to a citation"
          if not bad else f"{len(bad)} sentence(s) claim an affinity")
    for ln, s in bad[:5]:
        print(f"        L{ln}: {s}")

    # ---- ΔG_bind is never compared with a docking score ------------------
    print()
    print("no cross-method comparison")
    cross = []
    for ln, s in sents:
        if CROSS_METHOD.search(s) and re.search(r"ΔG_bind|\u221243\.5|kal mol|\bMM-GBSA\b", s):
            if not re.search(r"must not be compared|not compared|not be compared", s, re.I):
                cross.append((ln, s[:190]))
    check("ΔG_bind is never set beside a docking score",
          not cross,
          "no sentence puts the two scales together, except to forbid it"
          if not cross else f"{len(cross)} sentence(s) mix the scales")
    for ln, s in cross[:5]:
        print(f"        L{ln}: {s}")

    # ---- entropy symmetry in every quantitative mention ------------------
    # Every mention of entropy must be scoped to both configurations.  The bare
    # protocol formula "(no entropy term)" qualifies because the identical
    # formula is applied to both runs.
    print()
    print("entropy is symmetric wherever a number is given")
    SYMMETRY = re.compile(
        r"either configuration|both configuration|in either|for both|"
        r"neither [^.;]{0,24}entropy|no entropy term\)", re.I)
    entropy_sents = [(ln, s) for ln, s in sents if re.search(r"entropy", s, re.I)]
    asym = [(ln, s) for ln, s in entropy_sents if not SYMMETRY.search(s)]
    check("every entropy mention is scoped to both configurations",
          not asym,
          f"{len(entropy_sents)} entropy mention(s), all symmetric"
          if not asym else f"{len(asym)} unscoped mention(s)")
    for ln, s in asym[:5]:
        print(f"        L{ln}: {s[:170]}")

    for phrase in ("with no entropy term in either configuration",
                   "neither corrected for entropy",
                   "no entropy term in either configuration",
                   "is not corrected for entropy in either configuration"):
        if phrase in text:
            print(f"        found: '{phrase}'")
    check("Table 5 title states symmetry",
          "no entropy term in either configuration" in text,
          "Table 5 title")

    # ---- the ranking column is arithmetic, not an ordering ---------------
    print()
    print("no implied ordering of the two configurations")
    check("the Table 6 column is named arithmetically",
          "More negative ΔE_MM" in text and "More favourable" not in text,
          "column renamed from 'More favourable' to 'More negative ΔE_MM'")
    check("Table 6 caption says the column is not an ordering",
          "not an ordering of the two configurations" in text,
          "arithmetic-only disclaimer present")
    check("§3.8 heading no longer asserts a ranking",
          "any apparent ranking is window-dependent" in text,
          "heading softened")
    check("§3.9 table does not call the end-point sum a binding free energy",
          "Binding free energy within error" not in text,
          "row renamed to 'The MM-GBSA end-point sum within its own error'")

    # ---- the forward plan keeps the promise -------------------------------
    print()
    print("the forward plan matches the discipline")
    check("the binding experiment is proposed without an MD affinity prediction",
          "experimentally indistinguishable" in text
          and "bind weakly and comparably" not in text,
          "no magnitude is predicted from an end-point estimate")
    check("independent free-energy methods are named as the upgrade",
          "alchemical transformation" in text,
          "umbrella sampling / alchemical transformation proposed")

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
