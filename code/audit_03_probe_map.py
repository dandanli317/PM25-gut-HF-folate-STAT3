#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_03_probe_map.py
=====================
Verify the hard-coded GPL570_PROBE_MAP in
  scripts/limma/run_limma_analysis.py
against the authoritative GPL570 platform annotation, and against the probes
actually present in the shipped GSE76701 series matrix.

A wrong probe->gene assignment silently replaces a gene with a different gene's
expression, so every gene must be checked.
"""
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

SCRIPT = WS / "Cardiovascular_Toxicology_submission/scripts/limma/run_limma_analysis.py"
MATRIX = WS / "geo_data/GSE76701_matrix.txt.gz"
GPL = None
for cand in (WS / "Cardiovascular_Toxicology_submission/raw_data",
             WS / "PM25_HF_Project_Package_v3/02_Datasets"):
    pass

findings: list[dict] = []


def note(tag, status, msg):
    findings.append({"tag": tag, "status": status, "msg": msg})
    icon = {"PASS": " ok ", "FAIL": " !! ", "WARN": " ~  ", "INFO": " i  "}[status]
    print(f"{icon}[{tag}] {msg}")


# ---------------------------------------------------------------------------
# 1. Extract the hard-coded map from the script source
# ---------------------------------------------------------------------------
src = SCRIPT.read_text(encoding="utf-8", errors="replace")
m = re.search(r"GPL570_PROBE_MAP\s*=\s*\{(.*?)\n\}", src, re.S)
hard: dict[str, str] = {}
for gm, pm in re.findall(r'"([^"]+)"\s*:\s*"([^"]+)"', m.group(1)):
    hard[gm] = pm
print(f"hard-coded GPL570_PROBE_MAP: {len(hard)} entries")
for g, p in list(hard.items())[:6]:
    print(f"    {g:9} -> {p}")

panel = re.search(r"GENE_PANEL\s*=\s*\[(.*?)\]", src, re.S).group(1)
panel_genes = re.findall(r'"([^"]+)"', panel)
note("panel.size", "INFO", f"GENE_PANEL in script = {len(panel_genes)} genes")
note("panel.foxp3", "WARN",
     f"panel includes HDAC7 = {'HDAC7' in panel_genes} but HDAC7 is NOT in the "
     f"v2 triple intersection (audit_01)")

# ---------------------------------------------------------------------------
# 2. Which probes actually exist in the shipped GSE76701 matrix?
# ---------------------------------------------------------------------------
present: set[str] = set()
with gzip.open(MATRIX, "rt", encoding="utf-8", errors="replace") as fh:
    in_tab = False
    for line in fh:
        if line.startswith("!series_matrix_table_begin"):
            in_tab = True
            continue
        if line.startswith("!series_matrix_table_end"):
            break
        if in_tab:
            present.add(line.split("\t")[0].strip().strip('"'))
print(f"\nprobes in GSE76701 matrix: {len(present):,}")

missing_in_matrix = [g for g, p in hard.items() if p not in present]
note("map.matrix", "FAIL" if missing_in_matrix else "PASS",
     f"{len(missing_in_matrix)} hard-coded probes are ABSENT from the GSE76701 matrix: "
     f"{[(g, hard[g]) for g in missing_in_matrix]}")

# ---------------------------------------------------------------------------
# 3. Authoritative check: probe -> gene symbol from the platform annotation
# ---------------------------------------------------------------------------
# Load the GPL570 annotation shipped with the project if present, else skip.
annot_candidates = list(WS.rglob("GPL570*.json")) + list(WS.rglob("GPL570*.tsv")) + \
                   list(WS.rglob("*probe_mapping*.json"))
print(f"\nplatform annotation files found in workspace: "
      f"{[str(p.relative_to(WS)) for p in annot_candidates]}")

annot: dict[str, str] = {}
for p in annot_candidates:
    try:
        if p.suffix == ".json":
            blob = json.loads(p.read_text(encoding="utf-8"))
            if isinstance(blob, dict):
                for k, v in blob.items():
                    if isinstance(v, str):
                        annot.setdefault(k, v)
                    elif isinstance(v, dict) and "symbol" in v:
                        annot.setdefault(k, v["symbol"])
        else:
            for line in p.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
                parts = line.split("\t")
                if len(parts) >= 2:
                    annot.setdefault(parts[0], parts[1])
    except Exception:
        pass
print(f"recovered {len(annot):,} probe->symbol annotations from the workspace")

if not annot:
    note("annot", "WARN",
         "no GPL570 annotation shipped in the workspace; falling back to the "
         "authoritative annotation downloaded during the audit")
    # use the table built in the previous audit round if it still exists
    for cand in (ROOT / "data" / "geo" / "GPL570_probes.tsv",):
        if cand.exists():
            for line in cand.read_text(encoding="utf-8").splitlines()[1:]:
                parts = line.split("\t")
                if len(parts) >= 2:
                    annot.setdefault(parts[0], parts[1])
            print(f"  loaded {len(annot):,} from {cand}")

# ---------------------------------------------------------------------------
# 4. Compare every hard-coded assignment
# ---------------------------------------------------------------------------
print("\n" + "=" * 96)
print("hard-coded probe map vs authoritative GPL570 annotation")
print("=" * 96)
print(f"{'gene':9}{'hard-coded probe':>18}{'annotation says':>18}   verdict")
wrong, ok, unknown = [], 0, []
for gene, probe in sorted(hard.items()):
    official = annot.get(probe)
    if official is None:
        unknown.append((gene, probe))
        mark = "no annotation available"
    elif official.upper() == gene.upper():
        ok += 1
        mark = "ok"
    else:
        wrong.append({"gene": gene, "probe": probe, "annotation": official})
        mark = f"*** MISMATCH: probe is {official} ***"
    print(f"{gene:9}{probe:>18}{str(official):>18}   {mark}")

note("map.correct", "PASS" if not wrong else "FAIL",
     f"{ok}/{len(hard)} hard-coded assignments match the official annotation; "
     f"{len(wrong)} mismatch")
for w in wrong:
    note("map.wrong", "FAIL",
         f"{w['gene']}: hard-coded probe {w['probe']} actually annotates "
         f"{w['annotation']} on GPL570")
if unknown:
    note("map.unknown", "WARN", f"{len(unknown)} probes had no annotation: {unknown}")

# ---------------------------------------------------------------------------
# 5. Is there a probe that DOES cover the mismatched genes?
# ---------------------------------------------------------------------------
if annot and wrong:
    print("\n" + "=" * 96)
    print("probes on GPL570 that actually carry the mismatched genes")
    print("=" * 96)
    rev: dict[str, list[str]] = {}
    for pr, sym in annot.items():
        rev.setdefault(sym.upper(), []).append(pr)
    for w in wrong:
        cands = [p for p in rev.get(w["gene"], []) if p in present]
        print(f"  {w['gene']:9} hard-coded={w['probe']:>13}  "
              f"correct probes present in matrix: {cands or 'NONE'}")
        w["correct_probes_present"] = cands

(OUT / "probe_map.json").write_text(
    json.dumps({"hard_coded": hard, "panel": panel_genes,
                "missing_from_matrix": missing_in_matrix,
                "mismatches": wrong, "n_ok": ok, "n_unknown": unknown,
                "findings": findings}, ensure_ascii=False, indent=1),
    encoding="utf-8")
print(f"\nwrote {OUT / 'probe_map.json'}")
