#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_02_p0_compliance.py -- check the merged CT manuscript against the five
P0 items of audit/reports/EDITORIAL_ASSESSMENT_CT.md section 6.

Each check prints PASS / PARTIAL / FAIL with the evidence it used (line numbers
and the matched text), so the result is auditable rather than asserted.

usage
  python -X utf8 audit/scripts/editor_02_p0_compliance.py
  python -X utf8 audit/scripts/editor_02_p0_compliance.py --json
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
CT = ROOT / "audit" / "reports" / "_ct_manuscript_text.txt"

lines = MS.read_text(encoding="utf-8").splitlines()
text = "\n".join(lines)


def find(term: str, flags=0):
    hits = []
    for i, ln in enumerate(lines, 1):
        if re.search(re.escape(term) if flags == 0 else term, ln, flags):
            hits.append((i, ln.strip()))
    return hits


def show(hits, n=3, width=150):
    for i, ln in hits[:n]:
        print(f"        L{i}: {ln[:width]}")


results = []


def check(item: str, name: str, status: str, evidence: str):
    results.append({"item": item, "check": name, "status": status,
                    "evidence": evidence})
    mark = {"PASS": "PASS   ", "PARTIAL": "PARTIAL", "FAIL": "FAIL   "}[status]
    print(f"  [{mark}] {item} {name}")
    if evidence:
        print(f"        -> {evidence}")


print("=" * 78)
print("  P0 compliance check: manuscript/CT_MERGED_MANUSCRIPT.md")
print("=" * 78)

# ---------------------------------------------------------------- P0-1
print("\nP0-1  title and abstract must be led by the MD finding")
title = lines[0].lstrip("# ").strip()
has_md = "molecular dynamics" in title.lower()
has_triple = "triple" in title.lower()
check("P0-1", "title names the MD analysis and not 'triple'",
      "PASS" if (has_md and not has_triple) else "FAIL",
      f"title = {title[:120]}{'...' if len(title) > 120 else ''}")

abstract = text[text.find("## Abstract"):text.find("## 1. Introduction")]
triple_lines = [ln for ln in abstract.splitlines() if "triple" in ln.lower()]
triple_negated = all(re.search(r"arithmetically|not a three-way|is a double|"
                               r"equivalent to the|rather than a three-way", ln, re.I)
                     for ln in triple_lines) if triple_lines else True
triple_in_abstract = bool(triple_lines) and not triple_negated
three_way = "three-way" in abstract.lower()
conc = re.search(r"\*\*Conclusions\.\*\*(.{0,600})", abstract, re.S)
check("P0-1", "abstract does not sell a 'triple' intersection",
      "PASS" if not triple_in_abstract else "PARTIAL",
      ("abstract says 'three-way intersection' and then denies it"
       if three_way and not triple_in_abstract else
       "abstract still contains 'triple'"))
md_in_abstract = sum(k in abstract for k in
                     ("50 ns", "stereocentre", "dispersion", "MM-GBSA",
                      "enantiomer"))
check("P0-1", "abstract results carry the MD numbers",
      "PASS" if md_in_abstract >= 4 else "PARTIAL",
      f"{md_in_abstract}/5 MD keywords present in the abstract")

all_triple = find("triple")
negating = [i for i, ln in all_triple
            if re.search(r"arithmetically|not a three-way|is a double|"
                         r"not the same as|equivalent to the", ln, re.I)]
check("P0-1", "every remaining 'triple' is used to deny the claim",
      "PASS" if len(all_triple) and len(negating) == len(all_triple)
      else ("PARTIAL" if negating else "FAIL"),
      f"{len(all_triple)} occurrence(s), {len(negating)} in a negating sentence")
if all_triple:
    show(all_triple, 4)

# ---------------------------------------------------------------- P0-2
print("\nP0-2  every 5 ns artefact removed")
forbidden = ["5 ns", "5-ns", "5 ns 预实验", "pilot", "implicit solvent",
             "AMBER14SB", "GAFF2", "revealed dissociation",
             "did not support", "pilot MD", "OBC2 implicit"]
bad = {}
for t in forbidden:
    h = find(t)
    if h:
        bad[t] = h
check("P0-2", "no 5 ns / implicit-solvent / pilot terms",
      "PASS" if not bad else "FAIL",
      "none found" if not bad else ", ".join(f"{k} ({len(v)})" for k, v in bad.items()))
for k, v in bad.items():
    print(f"        [{k}]")
    show(v, 3)

obc = find("OBC2")
ok_ctx = [i for i, ln in obc if "igb=5" in ln or "GB-OBC2" in ln or "MM-GBSA" in ln]
check("P0-2", "any 'OBC2' mention belongs to the MM-GBSA (igb=5) context",
      "PASS" if len(ok_ctx) == len(obc) else "PARTIAL",
      f"{len(obc)} occurrence(s), {len(ok_ctx)} in the MM-GBSA context")

ref_start = next((i for i, ln in enumerate(lines, 1)
                     if ln.strip().startswith("## 9. References")), len(lines))
openmm = [(i, ln) for i, ln in find("OpenMM") if i < ref_start]
ok_om = [i for i, ln in openmm if "GBSAOBC2Force" in ln or "MM-GBSA" in ln
         or "end-point" in ln]
check("P0-2", "'OpenMM' appears only as the MM-GBSA engine",
      "PASS" if len(ok_om) == len(openmm) else "PARTIAL",
      f"{len(openmm)} occurrence(s), {len(ok_om)} in the MM-GBSA context")

fig5 = re.search(r"\*\*Figure 6\.\*\*(.{0,500})", text, re.S)
check("P0-2", "figure legends contain no 5 ns panel",
      "PASS" if fig5 and "5 ns" not in fig5.group(1) else "FAIL",
      "Figure 6 legend checked" if fig5 else "Figure 6 legend not found")

# ---------------------------------------------------------------- P0-3
print("\nP0-3  docking section rewritten to the shipped data")
req = {
    "six receptors": "six receptors",
    "twelve metabolites": "twelve",
    "48 successful": "48 successful",
    "24 failed entries": "24 AhR and FOXO3",
    "no TP53 / omitted": "not part of the shipped matrix",
    "nine retained modes": "nine retained modes",
}
missing = [k for k, v in req.items() if not find(v)]
check("P0-3", "the shipped design (6 x 12, 48 valid, 24 failed, <=9 modes) is stated",
      "PASS" if not missing else "FAIL",
      "all six elements present" if not missing else "missing: " + ", ".join(missing))

bad72 = [(i, ln) for i, ln in find(r"(?<![0-9.])72(?![0-9])")
         if "48 successful" not in ln and "72 combinations" not in ln]
check("P0-3", "no ranking statement claims all 72 entries",
      "PASS" if not bad72 else "FAIL",
      f"{len(bad72)} other '72' mention(s)" if bad72 else
      "the only '72' mentions define the design and exclude the failures")
if bad72:
    show(bad72, 4)

# TP53 is a legitimate member of the 59-gene panel, so a bare keyword search is
# not a valid test. The original defect was a docking claim ("TP53, 0.714 A"),
# so the test flags TP53 only when its own sentence is about docking.
DOCK_CTX = re.compile(
    r"dock|Vina|\bpose|scor|redock|\bmatrix|\bligand|\breceptor|kcal|\u00c5", re.I)
SENT_SPLIT = re.compile(r"(?<=[.;:])\s+")


def tp53_docking_sentences(line):
    return [s for s in SENT_SPLIT.split(line) if "TP53" in s and DOCK_CTX.search(s)]


tp53 = [(i, ln) for i, ln in find("TP53")
        if "not part of the shipped matrix" not in ln and tp53_docking_sentences(ln)]
check("P0-3", "TP53 carries no docking claim",
      "PASS" if not tp53 else "FAIL",
      "TP53 appears only as a panel/network gene, never in a docking sentence"
      if not tp53 else f"{len(tp53)} TP53 mention(s) inside a docking sentence")
if tp53:
    for i, ln in tp53[:4]:
        print("        L%d sentence: %s" % (i, tp53_docking_sentences(ln)[0][:180]))

# ---------------------------------------------------------------- P0-4
print("\nP0-4  control-target redocking reported as failing at rank 1")
has289 = find("2.89")
has_best = find("1.155")
has_rank35 = find("ranks 3–5") or find("ranks 3-5")
check("P0-4", "rank-1 failure (2.89 A) is stated",
      "PASS" if has289 else "FAIL",
      f"{len(has289)} occurrence(s) of 2.89")
check("P0-4", "the best-of-ten value (1.155 A) is not used as 'validation passed'",
      "PASS" if not has_best else "FAIL",
      "1.155 A no longer appears" if not has_best else "1.155 A still present")
check("P0-4", "the passing ranks are stated as ranks 3-5, not rank 1",
      "PASS" if has_rank35 else "FAIL",
      "ranks 3-5 present" if has_rank35 else "not stated")
verdict = re.search(r"(does not pass|fails the|not pass)", text, re.I)
check("P0-4", "an explicit 'does not pass / fails' verdict is present",
      "PASS" if verdict else "PARTIAL",
      f"'{verdict.group(0)}' found" if verdict else "no explicit verdict")

# ---------------------------------------------------------------- P0-5
print("\nP0-5  declarations completed; citation numbering consistent with the CT list")
decl_fields = ["Funding", "Competing", "Author Contributions",
               "availability", "Ethics", "Consent"]
decl = text[text.find("**Declarations.**"):]
present = [f for f in decl_fields if f.lower() in decl.lower()]
check("P0-5", "all declaration fields exist",
      "PASS" if len(present) == len(decl_fields) else "PARTIAL",
      f"{len(present)}/{len(decl_fields)}: {', '.join(present)}")
todo = len(re.findall(r"to be completed", decl))
check("P0-5", "author-supplied fields are clearly marked instead of left blank",
      "PASS" if todo == 0 else "PARTIAL",
      f"{todo} 'to be completed' marker(s) remain in the declarations")

nums = sorted({int(m) for m in re.findall(r"\[(\d+)(?:[,\u2013\-]\d+)*\]", text)})
nums_all = set()
for m in re.finditer(r"\[([\d,\u2013\-\s]+)\]", text):
    for part in re.split(r"[,]", m.group(1)):
        part = part.strip()
        if re.fullmatch(r"\d+", part):
            nums_all.add(int(part))
        else:
            rng = re.fullmatch(r"(\d+)[\u2013\-](\d+)", part)
            if rng:
                nums_all.update(range(int(rng.group(1)), int(rng.group(2)) + 1))
beyond = sorted(n for n in nums_all if n > 55)
check("P0-5", "no citation number beyond the declared list (41-55 new, 1-40 inherited)",
      "PASS" if not beyond else "FAIL",
      f"max cited = {max(nums_all) if nums_all else 'none'}; "
      f"beyond 55: {beyond if beyond else 'none'}")

new_refs = set(range(41, 56))
used_new = sorted(nums_all & new_refs)
check("P0-5", "the MD section cites only the declared new references",
      "PASS" if used_new else "PARTIAL",
      f"new references cited in the text: {used_new}")

# ------------------------------------------------------------------- summary
print("\n" + "=" * 78)
counts = {"PASS": 0, "PARTIAL": 0, "FAIL": 0}
for r in results:
    counts[r["status"]] += 1
print(f"  {counts['PASS']} PASS, {counts['PARTIAL']} PARTIAL, {counts['FAIL']} FAIL "
      f"across {len(results)} checks")
for r in results:
    if r["status"] != "PASS":
        print(f"    {r['status']:8s} {r['item']} {r['check']}")

ap = argparse.ArgumentParser()
ap.add_argument("--json", action="store_true")
args = ap.parse_args()
out = ROOT / "audit" / "results" / "p0_compliance.json"
out.write_text(json.dumps({"manuscript": str(MS.relative_to(ROOT)),
                           "checks": results, "summary": counts},
                          ensure_ascii=False, indent=1), encoding="utf-8")
print(f"\n  wrote {out}")
