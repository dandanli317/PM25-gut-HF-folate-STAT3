#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_01_provenance.py
======================
Rebuild the entire gene-set provenance chain from the primary source files that
now ship with the project, and check every published claim about set sizes and
set membership.

Chain under test
----------------
  PM2.5 (CTD)  n=18,865   -> PM25_exposure_target_genes.txt
  gutMGene v2  n=214      -> gutMGene_v2_human_causal_genes.txt
  HF consensus n=853      -> HF_DEGs_gene_list.txt
  triple intersection n=59 -> gutMGene_v2_triple_genes.txt / triple_detail.tsv

Outputs -> audit/results/provenance.json
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
DS = WS / "Cardiovascular_Toxicology_submission" / "datasets"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)


def resolve(*candidates: str) -> Path:
    """First existing path among the candidates (layout changed between drops)."""
    for c in candidates:
        p = WS / c
        if p.exists():
            return p
    raise FileNotFoundError(f"none of {candidates} found under {WS}")

findings: list[dict] = []


def note(tag: str, status: str, msg: str) -> None:
    findings.append({"tag": tag, "status": status, "msg": msg})
    icon = {"PASS": " ok ", "FAIL": " !! ", "WARN": " ~  ", "INFO": " i  "}[status]
    print(f"{icon}[{tag}] {msg}")


def read_lines(p: Path) -> list[str]:
    return [l.strip() for l in p.read_text(encoding="utf-8", errors="replace").splitlines()
            if l.strip() and not l.startswith("#")]


# ---------------------------------------------------------------------------
print("=== 1. Load the four primary gene lists ===")
F_PM25 = resolve("PM25_exposure_target_genes.txt",
                 "Cardiovascular_Toxicology_submission/datasets/PM25_exposure_target_genes.txt")
F_GUT = resolve("gutMGene_v2_human_causal_genes.txt",
                "Cardiovascular_Toxicology_submission/datasets/gutMGene_v2_gene_list.txt")
F_HF = resolve("HF_DEGs_gene_list.txt",
               "Cardiovascular_Toxicology_submission/datasets/HF_DEGs_gene_list.txt",
               "PM25_HF_Project_Package_v3/02_Datasets/HF_DEGs/HF_DEGs_gene_list.txt")
F_TRIPLE = resolve("gutMGene_v2_triple_genes.txt",
                   "PM25_HF_Project_Package_v3/02_Datasets/gutMGene_v2_raw/gutMGene_v2_triple_genes.txt")
for name, p in (("PM2.5", F_PM25), ("gutMGene", F_GUT), ("HF", F_HF), ("panel", F_TRIPLE)):
    print(f"  {name:9} <- {p.relative_to(ROOT)}")
pm25 = read_lines(F_PM25)
gut = read_lines(F_GUT)
hf = read_lines(F_HF)
triple = read_lines(F_TRIPLE)
print(f"  PM2.5 (CTD)        : {len(pm25):,} symbols")
print(f"  gutMGene v2        : {len(gut):,} symbols")
print(f"  HF consensus       : {len(hf):,} symbols")
print(f"  reported triple    : {len(triple):,} symbols")

claimed = {"pm25": 18865, "gut": 214, "hf": 853, "triple": 59}
for key, lst, claim in (("pm25", pm25, claimed["pm25"]), ("gut", gut, claimed["gut"]),
                        ("hf", hf, claimed["hf"]), ("triple", triple, claimed["triple"])):
    got = len(set(lst))
    note(f"size.{key}", "PASS" if got == claim else "FAIL",
         f"{key}: file has {got:,} unique symbols, manuscript claims {claim:,}")

PM, GU, HF_, TR = set(pm25), set(gut), set(hf), set(triple)

# ---------------------------------------------------------------------------
print("\n=== 2. Is the reported 59-gene panel actually the triple intersection? ===")
recomputed = PM & GU & HF_
print(f"  |PM2.5 鈭?gutMGene 鈭?HF| = {len(recomputed):,}")
note("triple.size", "PASS" if recomputed == TR else "FAIL",
     f"recomputed intersection = {len(recomputed)}, reported panel = {len(TR)}")

missing_from_panel = sorted(recomputed - TR)
extra_in_panel = sorted(TR - recomputed)
if missing_from_panel:
    note("triple.missing", "FAIL",
         f"{len(missing_from_panel)} genes are in the true intersection but NOT in the "
         f"published 59-gene panel: {', '.join(missing_from_panel)}")
if extra_in_panel:
    note("triple.extra", "FAIL",
         f"{len(extra_in_panel)} published panel genes are NOT in the intersection: "
         f"{', '.join(extra_in_panel)}")
if not missing_from_panel and not extra_in_panel:
    note("triple.exact", "PASS", "published panel is exactly the recomputed intersection")

# the detail tsv claims Yes/Yes/Yes for each row
with resolve("gutMGene_v2_triple_detail.tsv", "PM25_HF_Project_Package_v3/02_Datasets/gutMGene_v2_raw/gutMGene_v2_triple_detail.tsv").open(encoding="utf-8") as fh:
    rd = list(csv.DictReader(fh, delimiter="\t"))
bad = [r["Gene"] for r in rd
       if not (r["In_PM25"] == r["In_gutMGene_v2"] == r["In_HF"] == "Yes")]
note("triple.detail", "PASS" if not bad else "FAIL",
     f"triple_detail.tsv: {len(rd)} rows, {len(bad)} rows not Yes/Yes/Yes"
     + (f" -> {bad}" if bad else ""))

# verify each claimed membership independently
not_pm = sorted(g for g in TR if g not in PM)
not_gu = sorted(g for g in TR if g not in GU)
not_hf = sorted(g for g in TR if g not in HF_)
note("membership", "PASS" if not (not_pm or not_gu or not_hf) else "FAIL",
     f"panel membership: not-in-PM2.5={not_pm or 'none'}, not-in-gutMGene={not_gu or 'none'}, "
     f"not-in-HF={not_hf or 'none'}")

# ---------------------------------------------------------------------------
print("\n=== 3. Overlap structure (for the enrichment claim) ===")
print(f"  |PM2.5|={len(PM):,}  |gut|={len(GU):,}  |HF|={len(HF_):,}")
print(f"  |PM鈭ゞut|={len(PM & GU):,}  |PM鈭〩F|={len(PM & HF_):,}  |gut鈭〩F|={len(GU & HF_):,}")
print(f"  |PM鈭ゞut鈭〩F|={len(recomputed):,}")
note("overlap.gut_hf", "INFO",
     f"gutMGene 鈭?HF consensus = {len(GU & HF_)} genes; this is the two-set quantity "
     f"behind the published 6.55x / p=5.77e-32")

# union background
union = PM | GU | HF_
note("union", "INFO", f"union of the three sets = {len(union):,} symbols "
                      f"(manuscript Methods mention backgrounds of 18,934 and 20,000)")

# ---------------------------------------------------------------------------
print("\n=== 4. Table 1's 18-gene panel vs the true intersection ===")
t1_genes = ["TNF", "IL6", "IL1B", "NFKB1", "RELA", "VCAM1", "ICAM1", "SELE", "TLR4",
            "CD14", "HIF1A", "LDHA", "HDAC9", "NOS2", "NOS3", "ACE", "IL10", "FOXP3"]
in_triple = [g for g in t1_genes if g in TR]
not_in_triple = [g for g in t1_genes if g not in TR]
note("table1.count", "FAIL",
     f"Table 1 lists {len(t1_genes)} genes but the panel has {len(TR)}")
note("table1.membership", "FAIL",
     f"{len(not_in_triple)}/{len(t1_genes)} Table 1 genes are NOT in the 59-gene panel: "
     f"{', '.join(not_in_triple)}")
for g in not_in_triple:
    why = []
    if g not in PM:
        why.append("not PM2.5")
    if g not in GU:
        why.append("NOT in gutMGene v2")
    if g not in HF_:
        why.append("not HF")
    print(f"      {g:8} -> {', '.join(why) if why else 'in all three but excluded from panel'}")

# ---------------------------------------------------------------------------
print("\n=== 5. HF DEG source description ===")
info = resolve("HF_GEO_dataset_info.txt", "PM25_HF_Project_Package_v3/02_Datasets/HF_DEGs/HF_GEO_dataset_info.txt")
if info and info.exists():
    print(info.read_text(encoding="utf-8", errors="replace"))
up = read_lines(resolve("HF_DEGs_upregulated.txt", "PM25_HF_Project_Package_v3/02_Datasets/HF_DEGs/HF_DEGs_upregulated.txt"))
dn = read_lines(resolve("HF_DEGs_downregulated.txt", "PM25_HF_Project_Package_v3/02_Datasets/HF_DEGs/HF_DEGs_downregulated.txt"))
print(f"  upregulated file   : {len(up)} symbols")
print(f"  downregulated file : {len(dn)} symbols")
print(f"  up+down unique     : {len(set(up) | set(dn))}")
print(f"  panel genes in HF list: {sorted(set(TR) & HF_)}")

payload = {
    "sizes": {"pm25_file": len(PM), "gut_file": len(GU), "hf_file": len(HF_),
              "panel_file": len(TR), "recomputed_triple": len(recomputed),
              "union": len(union)},
    "panel_missing_from_intersection": missing_from_panel,
    "panel_extra_vs_intersection": extra_in_panel,
    "table1_not_in_panel": not_in_triple,
    "hf_up": len(up), "hf_down": len(dn), "hf_up_down_union": len(set(up) | set(dn)),
    "findings": findings,
}
(OUT / "provenance.json").write_text(json.dumps(payload, ensure_ascii=False, indent=1),
                                     encoding="utf-8")
print(f"\nwrote {OUT / 'provenance.json'}")
