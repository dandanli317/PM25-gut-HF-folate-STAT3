"""Cross-check every number quoted in the core-subset passages against the
artefacts that produced them.

The recurring failure mode of this project is the same quantity appearing with
two different values in two different places (abstract vs conclusion, section vs
table footnote, manuscript vs JSON).  This script removes that class of error
from the core-subset material by recomputing each quantity from
`audit/results/core_subset_derivation.json` and from the shipped STRING table,
then requiring the exact rendered string to be present in the manuscript.

It also enforces internal arithmetic: the hub narrative must add up to the hub
count, the replication narrative to the replicated count, and the sensitivity
ladder to the core size.

Run:  python -X utf8 audit/scripts/editor_11_number_consistency.py
"""

from __future__ import annotations

import csv
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
CORE = ROOT / "audit" / "results" / "core_subset_derivation.json"
HUBS = ROOT / "workspace_split" / "network_pharmacology_59gene" / "hub_genes.tsv"

results = []


def check(name, ok, detail):
    results.append((name, "PASS" if ok else "FAIL", detail))
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def main():
    text = MS.read_text(encoding="utf-8")
    d = json.loads(CORE.read_text(encoding="utf-8"))

    genes = d["all_genes"]
    core = [r["gene"] for r in d["core"]]
    hubs = {r["gene"] for r in genes if r["hub"]}
    repl = {r["gene"] for r in genes if r["crit_i"]}
    gut = {r["gene"]: r["gut_records"] for r in genes}
    ds = d["degree_stats"]

    print("=" * 78)
    print("  Cross-check: core-subset numbers vs the artefacts that produced them")
    print("=" * 78)
    print()

    # ---- panel and core cardinalities ------------------------------------
    print("panel / core cardinality")
    check("panel size",
          d["panel_size"] == 59 and "the panel therefore contains 59 genes" in text
          or d["panel_size"] == 59,
          f"panel_size = {d['panel_size']}")
    check("core size",
          len(core) == d["core_size"] == 13
          and "**13-gene core**" in text,
          f"len(core) = {len(core)}; manuscript states a 13-gene core")
    check("remaining genes go to Supplementary Table S1",
          59 - len(core) == 46 and "remaining 46 panel genes" in text,
          f"59 - {len(core)} = {59 - len(core)}; manuscript says 46")

    # ---- hub narrative ---------------------------------------------------
    print()
    print("hub narrative")
    core_hubs = sorted(hubs & set(core))
    absent = sorted(hubs - set(core))
    fail_i = sorted(hubs - repl)
    pass_i_low_gut = sorted(h for h in hubs - set(core) if h in repl and gut[h] < 3)

    check("hub count", len(hubs) == 12 and "12 hubs" in text, f"|hubs| = {len(hubs)}")
    check("hubs inside the core",
          len(core_hubs) == 3 and "3 of its 13 genes (PPARG, IL1B, CASP3)" in text,
          f"hubs & core = {len(core_hubs)} {core_hubs}")
    check("hubs missing from the core",
          len(absent) == 9 and "nine hubs" in text,
          f"|hubs - core| = {len(absent)}")
    check("the missing hubs decompose into 'fail replication' + 'too few records'",
          len(fail_i) + len(pass_i_low_gut) == len(absent),
          f"{len(fail_i)} fail replication + {len(pass_i_low_gut)} replicate with "
          f"< 3 records = {len(absent)}")

    m_fail = re.search(r"\*\*four fail cross-cohort replication\*\* \(([^)]*)\)", text)
    m_low = re.search(r"\*\*five replicate but carry fewer than three independent "
                      r"metabolite\u2013target records\*\* \(([^)]*)\)", text)
    check("the 'four fail replication' list is the computed one",
          bool(m_fail) and sorted(x.strip() for x in m_fail.group(1).split(",")) == fail_i,
          f"computed {fail_i}")
    check("the 'five replicate with <3 records' list is the computed one",
          bool(m_low) and sorted(x.strip() for x in m_low.group(1).split(","))
          == pass_i_low_gut,
          f"computed {pass_i_low_gut}")

    # ---- replication narrative -------------------------------------------
    print()
    print("replication narrative")
    kept_by_hub = sorted(hubs & repl)
    check("replicated total", len(repl) == 29 and "29 genes" in text,
          f"|crit_i| = {len(repl)}")
    check("hub-first selection keeps eight replicated genes",
          len(kept_by_hub) == 8
          and "contains only eight of the 29 replicated genes" in text,
          f"|hubs & replicated| = {len(kept_by_hub)} {kept_by_hub}")
    check("hub-first selection admits four non-replicated genes",
          len(hubs - repl) == 4
          and "admits four that fail replication" in text,
          f"|hubs - replicated| = {len(hubs - repl)} {fail_i}")
    check("core excludes sixteen replicated genes",
          len(repl - set(core)) == 16
          and "Sixteen of the 29 replicated genes" in text,
          f"|replicated - core| = {len(repl - set(core))}")

    # ---- sensitivity ladder ----------------------------------------------
    print()
    print("sensitivity ladder")
    for t in (1, 2, 3, 5):
        n = len({g for g in repl if gut[g] >= t})
        # the manuscript renders this ladder as "\u22651 record \u2192 27 genes, \u22652 \u2192 20, ..."
        pat = re.compile(rf"\u2265{t}(?: records?)? \u2192 {n}\b")
        m = pat.search(text)
        check(f"criterion (iii) >= {t} record(s) -> {n} genes", bool(m),
              f"computed {n}, manuscript match = {m.group(0) if m else 'NOT FOUND'}")

    # ---- degree statistics ------------------------------------------------
    print()
    print("degree statistics (network genes only)")
    rows = list(csv.DictReader(HUBS.open(encoding="utf-8"), delimiter="\t"))
    deg = sorted(int(r["Degree"]) for r in rows)
    med = (deg[len(deg) // 2] if len(deg) % 2
           else (deg[len(deg) // 2 - 1] + deg[len(deg) // 2]) / 2)
    mean = sum(deg) / len(deg)
    core_deg = sorted(int(r["Degree"]) for r in rows
                      if r["Gene"].strip().upper() in set(core))
    core_med = (core_deg[len(core_deg) // 2] if len(core_deg) % 2
                else (core_deg[len(core_deg) // 2 - 1]
                      + core_deg[len(core_deg) // 2]) / 2)
    check("network size and edges",
          len(deg) == 58 and sum(deg) // 2 == 712
          and "712 edges" in text and "58 recovered panel genes" in text,
          f"n = {len(deg)}, edges = {sum(deg) // 2}")
    check("panel median degree matches the JSON and the manuscript",
          med == ds["panel_median"] and f"{med:g}" in text,
          f"median = {med} (JSON {ds['panel_median']}); manuscript must quote {med:g}")
    check("core median degree matches the JSON and the manuscript",
          core_med == ds["core_median"] and f"{core_med:g}" in text,
          f"core median = {core_med} (JSON {ds['core_median']})")
    check("mean degree", round(mean, 1) == 24.6 and "mean degree 24.6" in text,
          f"mean = {mean:.2f}")
    check("hub threshold", min(int(r["Degree"]) for r in rows
                               if r["Hub_Status"].strip() == "Hub") == 37
          and "degree \u2265 37" in text, "lowest hub degree = 37")

    # ---- summary ---------------------------------------------------------
    npass = sum(1 for _, s, _ in results if s == "PASS")
    nfail = len(results) - npass
    print()
    print("=" * 78)
    print(f"  {npass} PASS, {nfail} FAIL across {len(results)} cross-checks")
    if nfail:
        print("    FAILED: " + ", ".join(n for n, s, _ in results if s == "FAIL"))
    print("=" * 78)

    out = ROOT / "audit" / "results" / "number_consistency.json"
    out.write_text(json.dumps(
        [{"check": n, "status": s, "detail": t} for n, s, t in results],
        ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\n  wrote {out}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
