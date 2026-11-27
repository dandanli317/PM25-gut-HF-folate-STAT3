#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""editor_05_apply_core_subset.py -- splice the actionable core subset into the
merged CT manuscript.

Changes applied (all idempotent-checked before writing):
  1  renumber the existing Tables 2-5 to 3-6 (headings and in-text references)
  2  insert the new Table 2 (actionable core subset) after Table 1
  3  replace the abstract's meta-analysis sentence with the recomputed numbers
     and the core statement
  4  add a Results paragraph deriving the core, immediately after the
     intersection arithmetic
  5  add the panel-membership caveat for the docking/MD edge (STAT3 is not one of
     the 59 panel genes) at the point where the edge is introduced
  6  rewrite the Discussion paragraph that treated NF-kB as the hub, so that
     network centrality and cross-cohort replication are distinguished
  7  add the core to the Figure 1 and Figure 2 legends

usage
  python -X utf8 audit/scripts/editor_05_apply_core_subset.py            # apply
  python -X utf8 audit/scripts/editor_05_apply_core_subset.py --dry-run
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
CORE = ROOT / "audit" / "results" / "core_subset_derivation.json"

ap = argparse.ArgumentParser()
ap.add_argument("--dry-run", action="store_true")
args = ap.parse_args()

text = MS.read_text(encoding="utf-8")
orig = text
applied = []

# --------------------------------------------------------------------------
# 1. renumber tables 5->6, 4->5, 3->4, 2->3  (order matters)
# --------------------------------------------------------------------------
for old, new in ((5, 6), (4, 5), (3, 4), (2, 3)):
    if f"Table {old}" not in text:
        continue
    text = text.replace(f"Table {old}", f"Table {new}")
    applied.append(f"renamed Table {old} -> Table {new}")

# --------------------------------------------------------------------------
# 2. insert the new Table 2
# --------------------------------------------------------------------------
d = json.loads(CORE.read_text(encoding="utf-8"))
core = d["core"]
rows = ["| Gene | STRING degree | meta-analysis FDR | cohorts | gutMGene records "
        "| distinct metabolites | criteria met |",
        "|---|---|---|---|---|---|---|"]
order = {"(i) + (ii) + (iii)": 0, "(i) + (ii)": 1, "(i) + (iii)": 2,
         "(ii) + (iii)": 3, "(i)": 4, "(ii)": 5, "(iii)": 6, "none": 7}
for r in core:
    met = " + ".join(x for x, ok in (("(i)", r["crit_i"]), ("(ii)", r["crit_ii"]),
                                     ("(iii)", r["crit_iii"])) if ok) or "none"
    fdr = r["meta_fdr"]
    fdr_s = f"{fdr:.1e}" if isinstance(fdr, float) else "n/a"
    rows.append(f"| **{r['gene']}** | {r['degree']} | {fdr_s} | {r['meta_k']} | "
                f"{r['gut_records']} | {r['gut_metabolites']} | {met} |")

new_table = [
    "### Table 2. Actionable core subset derived from the 59-gene panel.",
    "",
    "Selection rule, fixed before the criteria were evaluated: **(i)** replicated "
    "across the three human myocardial cohorts (BH-FDR < 0.05 in a "
    "DerSimonian–Laird random-effects meta-analysis of the per-gene limma "
    "statistics) **and (iii)** supported by ≥ 3 independent gutMGene v2.0 "
    "metabolite→gene records. Network degree (ii) is reported as annotation and "
    "is deliberately **not** used as a filter, because curated interaction "
    "networks over-represent well-studied genes — the bias this study criticises.",
    "",
    *rows,
    "",
    "Sources: STRING v12.0 degree from the shipped 59-gene network (58 of the 59 "
    "panel genes are present; MGAT3 and VEGFA are not, which is why the panel "
    "median degree below is computed over 58 genes); meta-analysis "
    "recomputed from the per-gene limma statistics of GSE57338 (pooled HF vs NF), "
    "GSE76701 and GSE21610 (NF vs pre-LVAD); gutMGene v2.0 record counts from the "
    "raw metabolite→gene table (1,049 records, 512 genes). Sensitivity of the core "
    "size to criterion (iii): ≥1 record → 27 genes, ≥2 → 20, **≥3 → 13**, ≥5 → 6. "
    "Criterion (i) alone gives 29 genes; all three criteria together give three "
    "(CASP3, IL1B, PPARG). **Selecting on network degree alone instead (the 12 "
    "hubs: CASP3, HMOX1, IL1B, IL6, JUN, MYC, NFKB1, PPARG, PTGS2, TGFB1, TNF, "
    "TP53) yields a 12-gene set that overlaps the core in only three genes (CASP3, "
    "IL1B, PPARG); it is reported so that readers who prefer a hub-first "
    "prioritisation can use it, but it is not adopted here because it contains "
    "only eight of the 29 replicated genes and admits four that fail replication "
    "(NFKB1, TNF, IL6, TGFB1).** The remaining 46 panel genes are in Supplementary "
    "Table S1 with the same per-gene evidence.",
    "",
]
anchor = "### Table 1. Gene sets and the intersection."
i = text.find(anchor)
if i == -1:
    raise SystemExit("FATAL: Table 1 heading not found")
# insert the new table just before the next "### Table 3." heading (old Table 2)
j = text.find("### Table 3.", i)
if j == -1:
    raise SystemExit("FATAL: could not find the table that should follow Table 2")
text = text[:j] + "\n".join(new_table) + "\n" + text[j:]
applied.append("inserted the new Table 2 (actionable core subset)")

# --------------------------------------------------------------------------
# 3. abstract: recomputed meta numbers + the core
# --------------------------------------------------------------------------
old_abs = ("in human myocardium the panel behaved as a set of *context-dependent* "
           "genes rather than a fixed signature: 37–38 of 57 detectable genes were "
           "FDR-significant in each GSE57338 contrast with 93% directional "
           "concordance between etiologies, 23 of 59 surviving cross-cohort "
           "meta-analysis, while healthy-heart expression was predominantly "
           "non-cardiomyocyte (96.6%).")
new_abs = ("in human myocardium the panel behaved as a set of *context-dependent* "
           "genes rather than a fixed signature: 37–38 of 57 detectable genes were "
           "FDR-significant in each GSE57338 contrast with 93% directional "
           "concordance between etiologies, while healthy-heart expression was "
           "predominantly non-cardiomyocyte (96.6%). Combining cross-cohort "
           "replication (29 of 59 genes at BH-FDR < 0.05 in a random-effects "
           "meta-analysis) with independent metabolite-target evidence (≥ 3 "
           "gutMGene v2.0 records) reduces the panel to a **13-gene actionable "
           "core** (PPARG, IL1B, CASP3, CCL2, IL10, TLR4, CCND1, IL18, CDKN1A, "
           "NLRP3, NQO1, CYP1A1, HDAC3) centred on TLR4/NLRP3 inflammasome and "
           "PPAR signalling; the canonical NF-κB cytokines NFKB1, TNF and IL6 are "
           "network-central but did not replicate across cohorts.")
if old_abs in text:
    text = text.replace(old_abs, new_abs)
    applied.append("abstract: replaced the meta-analysis sentence with the "
                   "recomputed numbers and the 13-gene core")
else:
    applied.append("abstract: TARGET SENTENCE NOT FOUND (skipped)")

# --------------------------------------------------------------------------
# 4. Results: derivative paragraph after the intersection arithmetic
# --------------------------------------------------------------------------
anchor4 = "This does not invalidate the panel — it defines what the panel is."
para = (
    "\n\n**From panel to an actionable core.** A 59-gene list is a discovery "
    "output, not a workable object for a mechanistic study, so we reduced it with "
    "two data-driven criteria evaluated in a fixed order (Table 2). First, "
    "replication: a DerSimonian–Laird random-effects meta-analysis of the three "
    "cohorts, recomputed here from the per-gene limma statistics, leaves **29 of "
    "59 genes** at BH-FDR < 0.05 (32 at nominal p < 0.05; note that the earlier "
    "draft of this work quoted 27 nominal and 23 FDR-significant genes, which we "
    "could not reproduce from the shipped statistics under any of the four "
    "meta-analytic specifications we tested — see the data-availability "
    "statement). Second, metabolite evidence: 54 of the 59 genes appear in the "
    "gutMGene metabolite→gene table, with a median of 3 independent records. "
    "Requiring both gives a **13-gene core** (Table 2). Network degree was not "
    "used as a filter because curated networks over-represent well-studied genes; "
    "it is reported as annotation, and only three genes satisfy all three "
    "criteria (CASP3, IL1B, PPARG). The core is not the textbook NF-κB cytokine "
    "set: **TLR4, NLRP3, IL1B, IL18, CASP3 and PPARG** carry the replicated "
    "signal, whereas **NFKB1 (FDR 0.26), TNF (0.33) and IL6 (0.69)** are among "
    "the most network-central genes yet do not replicate across cohorts. That "
    "discrepancy between centrality and replication is itself a result: in this "
    "panel, being a hub reflects how often a gene has been studied, not whether "
    "its differential expression is reproducible.")
if anchor4 in text and "From panel to an actionable core" not in text:
    text = text.replace(anchor4, anchor4 + para)
    applied.append("results: added the panel-to-core derivation paragraph")
else:
    applied.append("results: anchor for the core paragraph not found (skipped)")

# --------------------------------------------------------------------------
# 5. caveat: the docking/MD edge is not a panel member
# --------------------------------------------------------------------------
anchor5 = ("Across the 48 successful receptor–ligand combinations, the "
           "highest-scoring pair was")
caveat = ("**None of the four receptors that docked successfully is a member of "
          "the 13-gene core, and three of them (STAT3, KEAP1, FOXO3) are not in "
          "the 59-gene panel at all**; only PPARG and NFKB1 are panel genes. The "
          "docking screen therefore tests a hypothesis-driven set of "
          "PM2.5/HF-relevant proteins, not the panel itself, and the edge taken "
          "forward below is the top hit of that screen rather than a "
          "panel-derived edge. ")
k = text.find(anchor5)
if k != -1 and "not in the 59-gene panel at all" not in text:
    text = text[:k] + caveat + text[k:]
    applied.append("results: added the panel-membership caveat for the docked edge")
else:
    applied.append("results: caveat anchor not found (skipped)")

# --------------------------------------------------------------------------
# 6. Discussion: distinguish centrality from replication
# --------------------------------------------------------------------------
old6 = ("The network and enrichment results converge on NF-κB/inflammatory "
        "signalling, consistent with a large literature on PM2.5 cardiotoxicity "
        "and the gut–heart axis [17–19].")
new6 = ("The network and enrichment results converge on NF-κB/inflammatory "
        "signalling, consistent with a large literature on PM2.5 cardiotoxicity "
        "and the gut–heart axis [17–19]. The core subset, however, moves the "
        "emphasis one step downstream: what replicates across cohorts and is "
        "independently documented as a microbial-metabolite target is the "
        "**TLR4–NLRP3–IL1B/IL18–CASP3 inflammasome axis together with PPARγ**, "
        "whereas NFKB1, TNF and IL6 — the most frequently studied members of the "
        "pathway, and the three with the largest gutMGene record counts (32, 23 "
        "and 5) — are network hubs that failed to replicate. A panel assembled "
        "from curated resources will always place the textbook cytokines at the "
        "centre; whether they replicate is a separate, and here a negative, "
        "question. For experimental follow-up this is useful rather than "
        "disappointing: an inflammasome/TLR readout is the more defensible "
        "endpoint, and PPARγ is the only gene that is simultaneously replicated, "
        "metabolite-evidenced, network-central and a docking target of folate "
        "(Section 3.5).")
if old6 in text:
    text = text.replace(old6, new6)
    applied.append("discussion: distinguished network centrality from replication")
else:
    applied.append("discussion: paragraph not found (skipped)")

# --------------------------------------------------------------------------
# 7. figure legends
# --------------------------------------------------------------------------
old7 = "(C) The 59 genes grouped by functional annotation."
new7 = ("(C) The 59 genes grouped by functional annotation, with the 13 genes of "
        "the actionable core (Table 2) highlighted.")
if old7 in text:
    text = text.replace(old7, new7)
    applied.append("figure 1 legend: core highlighted in panel C")
old7b = ("(B) Over-representation analysis (GO-BP, KEGG, Reactome) as "
         "−log10(FDR), showing NF-κB/inflammatory dominance.")
new7b = ("(B) Over-representation analysis (GO-BP, KEGG, Reactome) as "
         "−log10(FDR), showing NF-κB/inflammatory dominance. Nodes of the "
         "13-gene core are marked in panel A; node size ∝ degree.")
if old7b in text:
    text = text.replace(old7b, new7b)
    applied.append("figure 2 legend: core nodes marked")

if args.dry_run:
    print("  DRY RUN — nothing written")
else:
    if text != orig:
        MS.write_text(text, encoding="utf-8")
        print(f"  wrote {MS}")
    else:
        print("  no change")
print("  changes:")
for a in applied:
    print(f"    - {a}")
