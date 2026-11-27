#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_04_probe_verify.py
========================
Authoritative probe->gene verification for both submission variants.

The project contains TWO different GPL570 probe assignments for the same 59
genes, used by two different manuscripts that draw opposite conclusions from
GSE76701:
  * TAP   : GPL570_PROBE_MAP in scripts/limma/run_limma_analysis.py
            -> GSE76701_59gene_validation.json
  * CT    : datasets/GSE76701_59gene_validation.tsv

Every probe is checked against the official GPL570 annotation, and the genes
where the two variants disagree are listed explicitly.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
REF = ROOT / "audit" / "ref"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

findings: list[dict] = []


def note(tag, status, msg):
    findings.append({"tag": tag, "status": status, "msg": msg})
    icon = {"PASS": " ok ", "FAIL": " !! ", "WARN": " ~  ", "INFO": " i  "}[status]
    print(f"{icon}[{tag}] {msg}")


# ---------------------------------------------------------------------------
# authoritative annotation: probe -> set(symbols)
# ---------------------------------------------------------------------------
probe2sym: dict[str, set[str]] = {}
with (REF / "GPL570_probes.tsv").open(encoding="utf-8") as fh:
    next(fh, None)
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            probe2sym.setdefault(p[0], set()).add(p[1].upper())
sym2probe: dict[str, set[str]] = {}
for pr, syms in probe2sym.items():
    for s in syms:
        sym2probe.setdefault(s, set()).add(pr)
print(f"GPL570 annotation: {len(probe2sym):,} probes, {len(sym2probe):,} symbols\n")

# ---------------------------------------------------------------------------
# variant A: TAP hard-coded map (parsed from the script)
# ---------------------------------------------------------------------------
import re
src = (WS / "Cardiovascular_Toxicology_submission/scripts/limma/run_limma_analysis.py"
       ).read_text(encoding="utf-8", errors="replace")
blk = re.search(r"GPL570_PROBE_MAP\s*=\s*\{(.*?)\n\}", src, re.S).group(1)
tap_map = dict(re.findall(r'"([^"]+)"\s*:\s*"([^"]+)"', blk))

# variant B: CT results table
ct_map: dict[str, str] = {}
with (WS / "Cardiovascular_Toxicology_submission/datasets/GSE76701_59gene_validation.tsv"
      ).open(encoding="utf-8") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        ct_map[row["Gene"]] = row["Probe"]

print("=" * 104)
print("A. TAP hard-coded probe map vs official GPL570 annotation")
print("=" * 104)
tap_bad = []
print(f"{'gene':9}{'probe':>14}{'annotation':>16}   verdict")
for g in sorted(set(tap_map) | set(ct_map)):
    pr = tap_map.get(g)
    if pr is None:
        continue
    syms = probe2sym.get(pr)
    if syms is None:
        v = "PROBE NOT ON GPL570"
        tap_bad.append((g, pr, "absent"))
    elif g.upper() in syms:
        v = "ok"
    else:
        v = f"*** WRONG: probe is {'/'.join(sorted(syms))} ***"
        tap_bad.append((g, pr, "/".join(sorted(syms))))
    if v != "ok":
        print(f"{g:9}{pr:>14}{('/'.join(sorted(syms)) if syms else '-'):>16}   {v}")
note("tap.map", "PASS" if not tap_bad else "FAIL",
     f"TAP hard-coded map: {len(tap_map) - len(tap_bad)}/{len(tap_map)} probes correctly "
     f"annotate their gene; {len(tap_bad)} wrong/absent")
for g, pr, got in tap_bad:
    note("tap.wrong", "FAIL", f"TAP {g}: probe {pr} annotates '{got}' on GPL570")

print("\n" + "=" * 104)
print("B. CT results-table probe map vs official GPL570 annotation")
print("=" * 104)
ct_bad = []
print(f"{'gene':9}{'probe':>14}{'annotation':>16}   verdict")
for g, pr in sorted(ct_map.items()):
    syms = probe2sym.get(pr)
    if syms is None:
        v = "PROBE NOT ON GPL570"
        ct_bad.append((g, pr, "absent"))
    elif g.upper() in syms:
        v = "ok"
    else:
        v = f"*** WRONG: probe is {'/'.join(sorted(syms))} ***"
        ct_bad.append((g, pr, "/".join(sorted(syms))))
    if v != "ok":
        print(f"{g:9}{pr:>14}{('/'.join(sorted(syms)) if syms else '-'):>16}   {v}")
note("ct.map", "PASS" if not ct_bad else "FAIL",
     f"CT results table: {len(ct_map) - len(ct_bad)}/{len(ct_map)} probes correctly "
     f"annotate their gene; {len(ct_bad)} wrong/absent")
for g, pr, got in ct_bad:
    note("ct.wrong", "FAIL", f"CT {g}: probe {pr} annotates '{got}' on GPL570")

# ---------------------------------------------------------------------------
# where do the two variants disagree?
# ---------------------------------------------------------------------------
print("\n" + "=" * 104)
print("C. Genes where the two submissions used DIFFERENT probes for the same dataset")
print("=" * 104)
disagree = [(g, tap_map[g], ct_map[g]) for g in sorted(set(tap_map) & set(ct_map))
            if tap_map[g] != ct_map[g]]
print(f"{'gene':9}{'TAP probe':>15}{'TAP annotates':>16}{'CT probe':>15}{'CT annotates':>16}")
for g, tp, cp in disagree:
    ta = "/".join(sorted(probe2sym.get(tp, {"-"})))
    ca = "/".join(sorted(probe2sym.get(cp, {"-"})))
    print(f"{g:9}{tp:>15}{ta:>16}{cp:>15}{ca:>16}")
note("disagree", "WARN",
     f"{len(disagree)}/{len(set(tap_map) & set(ct_map))} genes use different GPL570 probes "
     f"in the two submissions")
for g, tp, cp in disagree:
    note("disagree.detail", "WARN", f"{g}: TAP={tp}  CT={cp}")

# ---------------------------------------------------------------------------
# are the CT probes valid alternatives for the same gene?
# ---------------------------------------------------------------------------
print("\n" + "=" * 104)
print("D. Are both probes legitimate for the gene?")
print("=" * 104)
both_ok, one_bad = [], []
for g, tp, cp in disagree:
    t_ok = g.upper() in probe2sym.get(tp, set())
    c_ok = g.upper() in probe2sym.get(cp, set())
    if t_ok and c_ok:
        both_ok.append(g)
    else:
        one_bad.append((g, t_ok, c_ok))
print(f"  both probes valid for the gene : {len(both_ok)} -> {both_ok}")
print(f"  at least one probe invalid     : {len(one_bad)} -> {one_bad}")
note("alt_probes", "INFO",
     f"{len(both_ok)} disagreements are between two legitimately-annotated probes for the "
     f"same gene; the choice among them is undocumented and changes the reported p-values")

(OUT / "probe_verify.json").write_text(json.dumps({
    "tap_map": tap_map, "ct_map": ct_map,
    "tap_wrong": tap_bad, "ct_wrong": ct_bad,
    "disagreements": [{"gene": g, "tap": t, "ct": c,
                       "tap_valid": g.upper() in probe2sym.get(t, set()),
                       "ct_valid": g.upper() in probe2sym.get(c, set())}
                      for g, t, c in disagree],
    "both_valid": both_ok, "findings": findings}, ensure_ascii=False, indent=1),
    encoding="utf-8")
print(f"\nwrote {OUT / 'probe_verify.json'}")
