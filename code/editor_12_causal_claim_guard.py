"""Guard: the manuscript must never claim human causal evidence.

The paper's five-step chain stops before two-sample Mendelian randomization, so
every causal word in the text has to sit inside a negating or limiting frame.
A bare keyword ban would fire on legitimate uses ("non-causal panel",
"gutMGene (human causal)" which is the database's own label, and the heading
"Causal layer" that names the missing step), so each occurrence is classified by
its sentence:

  NEGATED    the sentence denies, limits or defers the causal claim   -> allowed
  ATTRIBUTED the word is the name of an external resource / a heading -> allowed if listed
  ASSERTED   anything else                                            -> FAIL

It also requires the explicit limitation sentence and the absence of MR results
numbers, so this file fails loudly if someone later adds a block of MR output
without the surrounding caveats.

Run:  python -X utf8 audit/scripts/editor_12_causal_claim_guard.py
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
OUT = ROOT / "audit" / "results" / "causal_claim_guard.json"

# Words that would assert causality if they were not inside a negating frame.
# Hyphenated compounds ("data-driven", "hypothesis-driven") describe a method, not
# a causal claim, so a hyphen immediately before the word disqualifies the match.
CAUSAL = re.compile(
    r"\bcausal\b|\bcausally\b|\bcausality\b|\bcausation\b|\bcausative\b|"
    r"\bcauses?\b|(?<!-)\bcaused\b|"
    r"(?<!-)\bdrives?\b|(?<!-)\bdriven\b|\bleads? to\b|\bled to\b|"
    r"\bmediates?\b|\bmediating\b|\bdemonstrates? causality\b|"
    r"\bMendelian\b", re.I)

# Frames that make a causal word legitimate.
NEGATORS = re.compile(
    r"\bnon-causal\b|\bnot\b|\bno\b|\bnone\b|\bcannot\b|\bcan not\b|\bcould not\b|"
    r"\bwould be\b|\bawaiting\b|\bhypothes|"
    r"\bAny causal\b|\bnot performed\b|\bis the natural next step\b|"
    r"\bonly design\b|\bwas not\b|\bwere not\b|"
    r"\bmust be tested\b|\buninterpretable\b|\bremains\b", re.I)

# Named resources whose label contains a causal word ("gutMGene v2.0 (human causal)").
ATTRIBUTED_OK = re.compile(
    r"gutMGene v2\.0 \(human causal\)|gutMGene v2\.0 human causal", re.I)

# Headings / list labels that merely name the missing step.
LABEL_OK = re.compile(r"\*\*Causal layer\.\*\*|\*\*Causal inference", re.I)

# Things that would betray an actual unrun MR analysis.
MR_RESULT = re.compile(
    r"Inverse[- ]variance weighted|IVW estimate|MR-Egger intercept\s*=|"
    r"weighted median estimate|instrumental variable estimate", re.I)

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL", "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def sentences(line):
    return [s for s in re.split(r"(?<=[.;])\s+", line) if s.strip()]


def negative_column_rows(lines):
    """Line numbers of table rows that sit under a 'does not support' header.

    The evidence-hierarchy table puts the denial in the column header and a bare
    phrase ("Any causal ... claim") in the cell, so the cell itself carries no
    negator.  Those rows are in a negating frame by construction.
    """
    rows = set()
    i = 0
    while i < len(lines):
        if lines[i].strip().startswith("|"):
            start = i
            while i < len(lines) and lines[i].strip().startswith("|"):
                i += 1
            header = lines[start]
            if re.search(r"does not support|cannot support|not support", header, re.I):
                rows.update(range(start, i))
        else:
            i += 1
    return rows


def main():
    text = MS.read_text(encoding="utf-8")
    lines = text.split("\n")

    print("=" * 78)
    print("  Causal-claim guard: the chain carries no human causal evidence")
    print("=" * 78)
    print()

    # ---- 1. the explicit limitation must exist ---------------------------
    print("declaration")
    declared = "contains no human causal evidence" in text
    check("Limitations states the chain has no human causal evidence", declared,
          "sentence present" if declared else "the explicit statement is missing")

    abstract_declared = ("no causal claim is made anywhere in it" in text)
    check("abstract carries the same statement", abstract_declared,
          "abstract conclusion denies causality" if abstract_declared
          else "abstract does not state the absence")

    own_results = "Two-sample Mendelian randomization" in text
    not_performed = bool(re.search(r"(has not been performed here|No two-sample "
                                   r"Mendelian randomization was performed)", text))
    check("MR is named as a design and explicitly not performed",
          own_results and not_performed,
          "named in the forward plan and marked as not performed"
          if (own_results and not_performed) else "MR mention is missing or ambiguous")

    reason = bool(re.search(r"GCST90727316", text)) and bool(
        re.search(r"ancestry-mismatched|ancestry matched", text, re.I))
    check("the omission is explained, not just declared",
          reason,
          "the concrete data constraint is named (GCST90727316 + ancestry mismatch)"
          if reason else "no reason given for the omission")

    # The limitation makes specific retrievable claims about the folate GWAS
    # landscape.  Each one is pinned to an accession and a sample size, so that an
    # edit which quietly drops one of them is caught here rather than by a reviewer.
    folate_claims = [
        ("GCST90277443", "21,708"),   # largest European folate GWAS, no summary stats
        ("GCST90012742", "5,998"),    # European, summary stats, too small
        ("GCST90012733", "4,409"),    # European RBC folate, summary stats, too small
        ("GCST90727316", "19,380"),   # South Asian, summary stats
        ("GCST90448609", "38,000"),   # South Asian, summary stats
    ]
    missing = [f"{a} ({n})" for a, n in folate_claims
               if a not in text or n not in text]
    check("every folate-GWAS claim in the limitation is pinned to an accession and an n",
          not missing,
          f"{len(folate_claims)}/{len(folate_claims)} accession+n pairs present"
          if not missing else "missing: " + ", ".join(missing))

    no_sumstats = re.search(r"GCST90277443\)\s+releases no summary statistics", text)
    check("the largest European study is correctly described as releasing no summary statistics",
          bool(no_sumstats),
          "GCST90277443 -> no summary statistics (checked 2026-11-17)"
          if no_sumstats else "the wording no longer states the summary-statistics status")

    # ---- 2. every causal word is framed --------------------------------
    print()
    print("causal vocabulary")
    neg_col = negative_column_rows(lines)
    asserted = []
    allowed = 0
    for i, line in enumerate(lines, 1):
        if not CAUSAL.search(line):
            continue
        if i - 1 in neg_col:
            allowed += 1          # inside a "does not support" column
            continue
        for sent in sentences(line):
            if not CAUSAL.search(sent):
                continue
            if ATTRIBUTED_OK.search(sent) or LABEL_OK.search(sent):
                allowed += 1
                continue
            if NEGATORS.search(sent):
                allowed += 1
                continue
            asserted.append((i, sent.strip()[:190]))
    check("no causal word is used to assert causality",
          not asserted,
          f"{allowed} occurrence(s) inside a negating/attributed frame, 0 asserted"
          if not asserted else f"{len(asserted)} asserted use(s)")
    for i, s in asserted[:6]:
        print(f"        L{i}: {s}")

    # ---- 3. no MR result numbers can appear without a real analysis -----
    print()
    print("no phantom MR results")
    mr_hits = [(i, ln[:160]) for i, ln in enumerate(lines, 1) if MR_RESULT.search(ln)]
    check("no MR estimate reported", not mr_hits,
          "no IVW/Egger/weighted-median estimate appears in the text"
          if not mr_hits else f"{len(mr_hits)} MR estimate(s) found")
    for i, s in mr_hits[:4]:
        print(f"        L{i}: {s}")

    # ---- 4. the title must not promise causality ------------------------
    print()
    print("title")
    title = lines[0].lstrip("# ").strip()
    check("title makes no causal promise",
          not CAUSAL.search(title),
          f"title = {title[:110]}")

    nfail = sum(1 for r in results if r["status"] == "FAIL")
    print()
    print("=" * 78)
    print(f"  {len(results) - nfail} PASS, {nfail} FAIL across {len(results)} checks")
    if nfail:
        print("    FAILED: " + ", ".join(r["check"] for r in results if r["status"] == "FAIL"))
    print("=" * 78)
    OUT.write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\n  wrote {OUT}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
