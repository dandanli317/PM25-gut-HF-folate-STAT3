#!/usr/bin/env python -X utf8
"""review_fix_10_references.py -- restore references 1-39, add the citations that
were missing, and renumber everything in citation order.

Background
----------
The merged manuscript printed only references 41-54 and said that 1-40 were
"retained in full" in an earlier submission.  The earlier *Cardiovascular
Toxicology* draft (workspace_split/ct_manuscript_extracted.md) does carry that
list, but only as 1-39, and of those the merged text cited just 18.

Two problems therefore had to be fixed together:

  1. several resources and methods named in the text carried no citation at all
     (CTD, gutMGene v2.0, the Human Protein Atlas cardiac snRNA-seq, the LVAD
     literature behind GSE21610, the PM2.5 endothelial / NLRP3 papers);
  2. the numbering had 22 gaps, because uncited inherited entries were left in
     place.

This script adds the missing citations at the places where the text names the
resource, drops the entries that remain uncited, and renumbers contiguously in
order of first appearance (Vancouver style, which the journal uses).

Output: manuscript/CT_MERGED_MANUSCRIPT_v2.md (rewritten), plus
audit/results/reference_renumber_report.json describing every change.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"
OLD_REFS = ROOT / "audit" / "results" / "refs_1_39.json"
REPORT = ROOT / "audit" / "results" / "reference_renumber_report.json"
MARK = "## 9. References"

# Insertions: (old, new, why).  Each is anchored on text that names the cited
# resource or method, so nothing is cited for a claim it does not support.
INSERTIONS = [
    ("on the day of exposure [1,2].",
     "on the day of exposure [1\u20134].",
     "extend [1,2] to the two air-pollution/cardiovascular reviews [3,4]"),
    ("direct myocardial injury [6,7],",
     "direct myocardial injury [6\u20138],",
     "add the second diesel-exhaust study [8] to the translocation mechanism"),
    ("metabolic output [9\u201312].",
     "metabolic output [9\u201313].",
     "add the air-pollution / infant gut metabolome study [13]"),
    ("population-level data link low folate to cardiovascular risk and to PM2.5 "
     "susceptibility [28\u201332].",
     "population-level data link low folate to cardiovascular risk and to PM2.5 "
     "susceptibility [28\u201332,36].",
     "add folate and B12 deficiency in chronic heart failure [36]"),
    ("(CTD; accessed 2026-06-15)",
     "(CTD; accessed 2026-06-15) [20]",
     "CTD was named but never cited"),
    ("taken from gutMGene v2.0, retaining",
     "taken from gutMGene v2.0 [21], retaining",
     "gutMGene v2.0 was named but never cited"),
    ("provided mechanical-unloading context;",
     "provided mechanical-unloading context [34,35,39];",
     "cite the LVAD / mechanical-support literature behind GSE21610"),
    ("cardiac single-nucleus data (40,388 nuclei, 12 cell types).",
     "cardiac single-nucleus data (40,388 nuclei, 12 cell types) [22].",
     "the HPA cardiac snRNA-seq source (GSE183852) was never cited"),
    ("gut\u2013heart axis [17\u201319].",
     "gut\u2013heart axis [14\u201319].",
     "add the gut-metabolite / CVD literature [14\u201316]"),
    ("consistent with a large literature on PM2.5 cardiotoxicity and the "
     "gut\u2013heart axis [14\u201319].",
     "consistent with a large literature on PM2.5 cardiotoxicity and the "
     "gut\u2013heart axis [14\u201319,33].",
     "add the anti-inflammatory (IL-1\u03b2) outcome trial [33]"),
    ("HFpEF-type microvascular paradigms [19]",
     "HFpEF-type microvascular paradigms [19,23]",
     "add the HFpEF microvascular endothelial paper [23]"),
    ("together with PPAR\u03b3**, whereas",
     "together with PPAR\u03b3** [24,25,27,38], whereas",
     "cite the PM2.5 endothelial NF-\u03baB, PM2.5 NLRP3, NLRP3-in-MI and "
     "LPS\u2013TLR4 papers where the inflammasome axis is named"),
]


def compress(nums: list[int]) -> str:
    nums = sorted(set(nums))
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(str(nums[i]) if j == i else
                   (f"{nums[i]},{nums[j]}" if j == i + 1 else
                    f"{nums[i]}\u2013{nums[j]}"))
        i = j + 1
    return ",".join(out)


def parse_marker(inner: str) -> list[int]:
    nums = []
    for part in inner.split(","):
        part = part.strip()
        rng = re.split(r"[\u2013\-]", part)
        if len(rng) == 2 and rng[0].strip().isdigit() and rng[1].strip().isdigit():
            nums += list(range(int(rng[0]), int(rng[1]) + 1))
        elif part.isdigit():
            nums.append(int(part))
    return nums


def main() -> None:
    text = MS.read_text(encoding="utf-8")
    body, refs_block = text.split(MARK, 1)

    applied = []
    for old, new, why in INSERTIONS:
        if old not in body:
            raise SystemExit(f"anchor not found: {old[:70]!r}")
        body = body.replace(old, new, 1)
        applied.append({"change": f"{old.strip()[:70]} -> {new.strip()[:70]}",
                        "why": why})

    # old reference texts: 1-39 inherited, 41-54 from the current list
    old_refs = {int(k): v for k, v in
                json.loads(OLD_REFS.read_text(encoding="utf-8")).items()}
    for m in re.finditer(r"^(\d+)\.\s+(.*?)(?=\n\d+\.\s|\n*$)",
                         refs_block.strip(), re.S | re.M):
        old_refs[int(m.group(1))] = re.sub(r"\s+", " ", m.group(2)).strip()

    # citation order
    order = []
    for m in re.finditer(r"\[(\d+(?:\s*[,\u2013\-]\s*\d+)*)\]", body):
        for n in parse_marker(m.group(1)):
            if n not in order:
                order.append(n)

    mapping = {old: i + 1 for i, old in enumerate(order)}
    dropped = sorted(set(old_refs) - set(order))
    unknown = [n for n in order if n not in old_refs]
    if unknown:
        raise SystemExit(f"cited but no reference text: {unknown}")

    def renumber(m: re.Match) -> str:
        nums = parse_marker(m.group(1))
        return "[" + compress([mapping[n] for n in nums]) + "]"

    body = re.sub(r"\[(\d+(?:\s*[,\u2013\-]\s*\d+)*)\]", renumber, body)

    lines = ["", "*References are numbered in order of first citation.*", ""]
    for old in order:
        lines.append(f"{mapping[old]}. {old_refs[old]}")
        lines.append("")
    new_block = "\n".join(lines)

    MS.write_text(body + MARK + "\n" + new_block, encoding="utf-8")

    REPORT.write_text(json.dumps({
        "n_references": len(order),
        "dropped_uncited": dropped,
        "mapping_old_to_new": {str(k): v for k, v in mapping.items()},
        "insertions": applied,
    }, indent=1, ensure_ascii=False), encoding="utf-8")

    print(f"references in final list: {len(order)}")
    print(f"dropped as uncited      : {dropped}")
    print(f"insertions applied      : {len(applied)}")
    print("\nold -> new (changed only):")
    for old in order:
        if mapping[old] != old:
            print(f"   [{old:2d}] -> [{mapping[old]:2d}]  {old_refs[old][:60]}")
    print(f"\nwrote {MS}")
    print(f"wrote {REPORT}")


if __name__ == "__main__":
    main()
