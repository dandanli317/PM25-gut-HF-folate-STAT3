#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""meta_shared.py -- one implementation of the cross-cohort meta-analysis.

Figure 3 and the core-subset derivation must not disagree, so the
DerSimonian-Laird computation lives here and every consumer imports it.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "workspace_split" / "Cardiovascular_Toxicology_submission" / "datasets"
WS = ROOT / "workspace_split"

COHORT_FILES = {
    "GSE57338": ("GSE57338_59gene_validation.json", "pooled HF vs NF", "n=313"),
    "GSE76701": ("GSE76701_59gene_validation.json", "failing vs non-failing", "n=8"),
    "GSE21610": ("GSE21610_59gene_LVAD_validation.json", "NF vs pre-LVAD", "n=68"),
}


def load_panel() -> list[str]:
    return [x.strip().upper() for x in
            (WS / "gutMGene_v2_triple_genes.txt").read_text(encoding="utf-8").splitlines()
            if x.strip()]


def load_cohorts() -> dict[str, dict[str, dict]]:
    out = {}
    for name, (fn, contrast, note) in COHORT_FILES.items():
        d = json.loads((DATA / fn).read_text(encoding="utf-8"))
        out[name] = {g.upper(): r for g, r in d["results"].items()}
        out[name]["__contrast__"] = contrast
        out[name]["__note__"] = note
    return out


def load_stratified() -> dict[str, dict[str, dict]]:
    d = json.loads((DATA / "GSE57338_stratified_DE_results.json").read_text(encoding="utf-8"))
    return {k: v["results"] for k, v in d.items()}


def bh(pvals: list[float]) -> list[float]:
    n, o, out, prev = len(pvals), np.argsort(pvals), np.ones(len(pvals)), 1.0
    for r in range(n - 1, -1, -1):
        i = o[r]
        prev = min(prev, pvals[i] * n / (r + 1))
        out[i] = prev
    return out.tolist()


def se_of(rec: dict) -> float | None:
    lfc, t = rec.get("log2FC"), rec.get("t_statistic")
    if lfc in (None, 0) or t in (None, 0):
        return None
    s = abs(float(lfc) / float(t))
    return s if np.isfinite(s) and s > 0 else None


def compute(panel: list[str] | None = None) -> dict[str, dict]:
    """{gene: {theta, se, p, fdr, I2, k, cohorts: {name: (b, se)}}}"""
    panel = panel or load_panel()
    coh = load_cohorts()
    rec: dict[str, dict] = {}
    for g in panel:
        est, se, names = [], [], []
        for name in COHORT_FILES:
            r = coh[name].get(g)
            s = se_of(r) if r else None
            if s is None:
                continue
            est.append(float(r["log2FC"])); se.append(s); names.append(name)
        if len(est) < 2:
            continue
        est, se = np.array(est), np.array(se)
        w = 1 / se ** 2
        tf = float((w * est).sum() / w.sum())
        Q = float((w * (est - tf) ** 2).sum())
        k = len(est)
        # DerSimonian-Laird variance: tau2 = (Q - (k-1)) / C, where
        # C = sum(w) - sum(w**2)/sum(w).  Dividing by sum(w) instead of C
        # understates tau2 by a factor of sum(w)/C (often 10-30x when the
        # cohorts have very unequal weights) and makes the random-effects
        # model behave almost like a fixed-effect model, which inflates
        # significance.  Do not substitute w.sum() here.
        c_term = float(w.sum() - (w ** 2).sum() / w.sum())
        tau2 = max(0.0, (Q - (k - 1)) / c_term) if c_term > 0 else 0.0
        wr = 1 / (se ** 2 + tau2)
        tr = float((wr * est).sum() / wr.sum())
        sr = float(math.sqrt(1 / wr.sum()))
        rec[g] = {"theta": tr, "se": sr, "p": float(2 * stats.norm.sf(abs(tr / sr))),
                  "Q": Q, "I2": max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0,
                  "k": k, "theta_fixed": tf,
                  "cohorts": {n: (float(coh[n][g]["log2FC"]), se_of(coh[n][g]))
                              for n in names}}
    ks = sorted(rec, key=lambda g: rec[g]["p"])
    for g, q in zip(ks, bh([rec[g]["p"] for g in ks])):
        rec[g]["fdr"] = q
    return rec


def load_core() -> set[str]:
    p = ROOT / "audit" / "results" / "core_subset_derivation.json"
    if p.exists():
        d = json.loads(p.read_text(encoding="utf-8"))
        return {r["gene"] for r in d["core"]}
    return set()


def load_hubs() -> set[str]:
    hubs = set()
    with open(WS / "network_pharmacology_59gene" / "hub_genes.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Hub_Status"].strip() == "Hub":
                hubs.add(r["Gene"].strip().upper())
    return hubs
