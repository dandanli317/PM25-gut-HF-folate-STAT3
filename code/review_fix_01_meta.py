#!/usr/bin/env python -X utf8
"""review_fix_01_meta.py -- corrected DerSimonian-Laird recomputation.

Fixes the tau^2 denominator (C = sum(w) - sum(w^2)/sum(w) instead of sum(w)),
then re-derives every downstream quantity that depends on it:

  * nominal / BH-FDR significant counts
  * the 13-gene core under criterion (i) + (iii)
  * per-gene weights and the GSE57338 share of the meta-analytic weight
  * leave-one-cohort-out replication and core membership
  * the GSE21610 BH-FDR column (checked against its own p-values)

Writes audit/results/review_fix_meta.json and a readable summary.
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
OUT = ROOT / "audit" / "results" / "review_fix_meta.json"

COHORTS = {
    "GSE57338": ("GSE57338_59gene_validation.json", "pooled HF vs NF", "n=313"),
    "GSE76701": ("GSE76701_59gene_validation.json", "failing vs non-failing", "n=8"),
    "GSE21610": ("GSE21610_59gene_LVAD_validation.json", "NF vs pre-LVAD", "n=68"),
}


def load_panel() -> list[str]:
    p = WS / "gutMGene_v2_triple_genes.txt"
    return [x.strip().upper() for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]


def load_cohorts() -> dict[str, dict[str, dict]]:
    out = {}
    for name, (fn, contrast, note) in COHORTS.items():
        d = json.loads((DATA / fn).read_text(encoding="utf-8"))
        out[name] = {g.upper(): r for g, r in d["results"].items()}
        out[name]["__contrast__"] = contrast
        out[name]["__note__"] = note
    return out


def load_gut_pmids() -> dict[str, set]:
    """Distinct source publications (PMID) per gene = the shipped 'records' column."""
    out: dict[str, set] = {}
    with open(WS / "gutMGene_v2_metabolite_gene.csv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            g = (r.get("Gene") or "").strip().upper()
            pm = (r.get("PMID") or "").strip()
            if g and pm:
                out.setdefault(g, set()).add(pm)
    return out


def se_of(rec: dict) -> float | None:
    lfc, t = rec.get("log2FC"), rec.get("t_statistic")
    if lfc in (None, 0) or t in (None, 0):
        return None
    s = abs(float(lfc) / float(t))
    return s if np.isfinite(s) and s > 0 else None


def bh(pvals: list[float]) -> list[float]:
    n, o, out, prev = len(pvals), np.argsort(pvals), np.ones(len(pvals)), 1.0
    for r in range(n - 1, -1, -1):
        i = o[r]
        prev = min(prev, pvals[i] * n / (r + 1))
        out[i] = prev
    return out.tolist()


def meta(panel, cohorts, names, tau_mode="dl"):
    """tau_mode: 'dl' = correct DerSimonian-Laird, 'shipped' = sum(w) denominator,
    'fixed' = no heterogeneity."""
    rec = {}
    for g in panel:
        est, se, used = [], [], []
        for name in names:
            r = cohorts[name].get(g)
            s = se_of(r) if r else None
            if s is None:
                continue
            est.append(float(r["log2FC"])); se.append(s); used.append(name)
        if len(est) < 2:
            continue
        est, se = np.array(est), np.array(se)
        w = 1 / se ** 2
        tf = float((w * est).sum() / w.sum())
        Q = float((w * (est - tf) ** 2).sum())
        k = len(est)
        if tau_mode == "fixed":
            tau2 = 0.0
        elif tau_mode == "shipped":
            tau2 = max(0.0, (Q - (k - 1)) / w.sum())
        else:
            c_term = float(w.sum() - (w ** 2).sum() / w.sum())
            tau2 = max(0.0, (Q - (k - 1)) / c_term) if c_term > 0 else 0.0
        wr = 1 / (se ** 2 + tau2)
        tr = float((wr * est).sum() / wr.sum())
        sr = float(math.sqrt(1 / wr.sum()))
        rec[g] = {
            "theta": tr, "se": sr, "tau2": tau2, "Q": Q, "k": k,
            "I2": max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0,
            "cohorts": used,
            "p": float(2 * stats.norm.sf(abs(tr / sr))),
            "shares": {n: float(1 / (se[i] ** 2 + tau2) / wr.sum())
                       for i, n in enumerate(used)},
        }
    for g, q in zip(sorted(rec, key=lambda x: rec[x]["p"]),
                    bh([rec[g]["p"] for g in sorted(rec, key=lambda x: rec[x]["p"])])):
        rec[g]["fdr"] = q
    return rec


def summarise(rec):
    return {
        "genes": len(rec),
        "nominal_p05": sum(1 for g in rec if rec[g]["p"] < 0.05),
        "bh_fdr05": sum(1 for g in rec if rec[g]["fdr"] < 0.05),
        "sig": sorted(g for g in rec if rec[g]["fdr"] < 0.05),
    }


def core(rec, pmids, min_pmids=3):
    keep = []
    for g in rec:
        crit_i = rec[g]["fdr"] < 0.05
        n_pm = len(pmids.get(g, ()))
        crit_iii = n_pm >= min_pmids
        if crit_i and crit_iii:
            keep.append({"gene": g, "fdr": rec[g]["fdr"], "pmids": n_pm})
    return sorted(keep, key=lambda r: r["fdr"])


def main():
    panel = load_panel()
    cohorts = load_cohorts()
    pmids = load_gut_pmids()
    names = list(COHORTS)

    shipped = meta(panel, cohorts, names, "shipped")
    correct = meta(panel, cohorts, names, "dl")
    fixed = meta(panel, cohorts, names, "fixed")

    sh, co, fx = summarise(shipped), summarise(correct), summarise(fixed)

    core_shipped = core(shipped, pmids)
    core_correct = core(correct, pmids)
    lost_core = [r["gene"] for r in core_shipped
                 if r["gene"] not in {x["gene"] for x in core_correct}]

    # weight share of each cohort (random-effects weights)
    share = {}
    for n in names:
        vals = [correct[g]["shares"].get(n) for g in correct if n in correct[g]["shares"]]
        if vals:
            share[n] = {"median": float(np.median(vals)), "min": float(min(vals)),
                        "max": float(max(vals)), "n_genes": len(vals)}

    # leave-one-cohort-out
    loo = {}
    for drop in names:
        sub = [n for n in names if n != drop]
        r = meta(panel, cohorts, sub, "dl")
        s = summarise(r)
        c = core(r, pmids)
        loo[f"drop_{drop}"] = {
            "genes": s["genes"], "nominal_p05": s["nominal_p05"],
            "bh_fdr05": s["bh_fdr05"], "core_size": len(c),
            "core": [x["gene"] for x in c],
            "kept_vs_full_core": sorted({x["gene"] for x in c}
                                        & {x["gene"] for x in core_correct}),
        }

    # GSE21610 FDR column audit
    p21610 = {g.upper(): cohorts["GSE21610"][g]["p_value"] for g in cohorts["GSE21610"]
              if not g.startswith("__") and "p_value" in cohorts["GSE21610"][g]}
    genes21610 = sorted(p21610, key=lambda g: p21610[g])
    adj21610 = bh([p21610[g] for g in genes21610])
    g21610 = dict(zip(genes21610, adj21610))
    shipped21610 = {g.upper(): cohorts["GSE21610"][g].get("bh_fdr")
                    for g in cohorts["GSE21610"] if not g.startswith("__")}
    audit21610 = {
        "n_genes": len(p21610),
        "min_raw_p": float(min(p21610.values())),
        "min_raw_p_gene": min(p21610, key=lambda g: p21610[g]),
        "recomputed_min_bh": float(min(g21610.values())),
        "recomputed_bh05": sorted(g for g in g21610 if g21610[g] < 0.05),
        "n_recomputed_bh05": sum(1 for g in g21610 if g21610[g] < 0.05),
        "shipped_bh_distinct": sorted({round(float(v), 6) for v in shipped21610.values()
                                       if isinstance(v, (int, float))}),
        "shipped_bh05_count": sum(1 for v in shipped21610.values()
                                  if isinstance(v, (int, float)) and v < 0.05),
    }

    result = {
        "panel_size": len(panel),
        "models": {
            "shipped_sum_w": {**sh, "core_size": len(core_shipped),
                              "core": [r["gene"] for r in core_shipped]},
            "correct_dl_C": {**co, "core_size": len(core_correct),
                             "core": [r["gene"] for r in core_correct]},
            "fixed_effect": {**fx, "core_size": len(core(fixed, pmids)),
                             "core": [r["gene"] for r in core(fixed, pmids)]},
        },
        "genes_lost_when_corrected": sorted(set(sh["sig"]) - set(co["sig"])),
        "genes_gained_when_corrected": sorted(set(co["sig"]) - set(sh["sig"])),
        "core_lost_when_corrected": lost_core,
        "cohort_weight_share_random_effects": share,
        "leave_one_cohort_out": loo,
        "gse21610_fdr_audit": audit21610,
        "per_gene": {g: {"theta": correct[g]["theta"], "se": correct[g]["se"],
                         "p": correct[g]["p"], "fdr": correct[g]["fdr"],
                         "tau2": correct[g]["tau2"], "Q": correct[g]["Q"],
                         "k": correct[g]["k"], "I2": correct[g]["I2"],
                         "pmids": len(pmids.get(g, ())),
                         "shares": correct[g]["shares"]}
                     for g in correct},
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=1, ensure_ascii=False), encoding="utf-8")

    print(f"panel = {len(panel)}")
    print(f"{'model':16s} {'nominal':>8s} {'FDR':>5s} {'core':>5s}")
    for tag, s, c in (("shipped sum(w)", sh, core_shipped),
                      ("correct DL (C)", co, core_correct),
                      ("fixed effect", fx, core(fixed, pmids))):
        print(f"{tag:16s} {s['nominal_p05']:8d} {s['bh_fdr05']:5d} {len(c):5d}")
    print("\nlost when corrected:", ", ".join(result["genes_lost_when_corrected"]))
    print("core lost        :", ", ".join(lost_core))
    print("correct core     :", ", ".join(r["gene"] for r in core_correct))
    print("\nweight share (random effects):")
    for n, v in share.items():
        print(f"  {n:9s} median {v['median']*100:5.1f}%  "
              f"range {v['min']*100:.1f}-{v['max']*100:.1f}%  (n={v['n_genes']})")
    print("\nleave-one-cohort-out (correct DL):")
    for k, v in loo.items():
        print(f"  {k:16s} genes={v['genes']:2d} nom={v['nominal_p05']:2d} "
              f"fdr={v['bh_fdr05']:2d} core={v['core_size']:2d}  {v['core']}")
    a = audit21610
    print(f"\nGSE21610: min raw p = {a['min_raw_p']:.3e} ({a['min_raw_p_gene']})")
    print(f"  recomputed min BH = {a['recomputed_min_bh']:.3e}, "
          f"BH<0.05 = {a['n_recomputed_bh05']} genes {a['recomputed_bh05']}")
    print(f"  shipped BH<0.05 count = {a['shipped_bh05_count']}, "
          f"distinct shipped values = {a['shipped_bh_distinct'][:4]} ...")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
