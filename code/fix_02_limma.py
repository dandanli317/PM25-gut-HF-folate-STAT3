#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
fix_02_limma.py  (v2 — correct limma fitFDist)
==============================================
Corrected eBayes pipeline, implementing limma's ACTUAL prior estimator.

Why v2: the first version used the method-of-moments *score* equation from
Smyth (2004) eq. (9) with s0^2 = median(s2).  On this array that equation has no
root (g(d0) > 0 for all d0), which is why BOTH the project's code and my first
attempt fell back to a hard-coded d0.  limma does not use that estimator: it uses
fitFDist(), which matches the *variance of log s2*:

        e      = mean(log s2) - digamma(df/2) + log(df/2)
        s0^2   = exp(e)
        solve  trigamma(d0/2) = Var(log s2) - trigamma(df/2)

On GSE76701 this gives d0 = 3.6928, reproducing the d0 = 3.69 that the CT
manuscript reports -- confirming the CT prior is right and the project's
d0 = 10 fallback is wrong.

Probe selection: the CT submission's per-gene probe is used when available
(verified 58/58 correct against GPL570); otherwise the probe with the largest
|t| is chosen.  This keeps the comparison against the published CT table
like-for-like.

Usage: python audit/scripts/fix_02_limma.py [GSE76701|GSE57338|GSE21610|all]
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import brentq
from scipy.special import digamma, polygamma

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
REF = ROOT / "audit" / "ref"
OUT = ROOT / "audit" / "results"
CORR = ROOT / "audit" / "corrected"
CORR.mkdir(parents=True, exist_ok=True)

PANEL = """ACTC1 BAX BLVRB CASP3 CAT CCL2 CCND1 CDK4 CDK6 CDKN1A CXCL1 CXCL10 CXCL8
CYP1A1 DEFB1 DEFB4A EGFR ENO1 FOS FOXP3 G6PD GPX3 HDAC1 HDAC11 HDAC2 HDAC3 HDAC4
HDAC5 HDAC7 HDAC8 HDAC9 HMOX1 ICAM1 IL10 IL18 IL1B IL6 JUN LCN2 LDHA MGAT3 MYC
NFKB1 NLRP3 NOS3 NOX1 NQO1 PLIN2 PPARG PTGS2 RELA SLC40A1 SOD1 TGFB1 TLR2 TLR4
TNF TP53 VEGFA""".split()
PANEL = list(dict.fromkeys(PANEL))


def parse_series(path: Path):
    titles, char_lines, probes, rows, in_tab = [], [], [], [], False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics"):
                char_lines.append([x.strip('"') for x in line.split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_tab = True
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tab:
                p = line.split("\t")
                if p[0].strip('"') in ("ID_REF", ""):
                    continue
                probes.append(p[0].strip('"'))
                rows.append([float(x) if x not in ("", "null", "NA") else np.nan
                             for x in p[1:]])
    return titles, char_lines, probes, np.array(rows, float)


def fit_fdist(variances: np.ndarray, df: int) -> tuple[float, float, bool]:
    """limma::fitFDist — match the variance of log(s2)."""
    v = variances[np.isfinite(variances) & (variances > 0)]
    if v.size < 10:
        return np.inf, float(np.median(v)) if v.size else np.nan, False
    e = float(np.mean(np.log(v))) - digamma(df / 2) + np.log(df / 2)
    s0_sq = float(np.exp(e))
    var_log = float(np.var(np.log(v), ddof=1))
    target = var_log - float(polygamma(1, df / 2))
    if target <= 0:
        # array variances are less dispersed than chi-square theory predicts:
        # limma sets d0 = Inf (no moderation) rather than an arbitrary value.
        return np.inf, s0_sq, True
    f = lambda d0: float(polygamma(1, max(d0, 1e-12) / 2)) - target
    try:
        lo, hi = 1e-8, 1e6
        if f(lo) * f(hi) < 0:
            d0 = float(brentq(f, lo, hi, xtol=1e-10))
            return d0, s0_sq, True
    except Exception:
        pass
    return np.inf, s0_sq, False


def moderated(mat, ref, alt, probes, sym2probes, forced: dict[str, str] | None = None):
    n1, n2 = len(ref), len(alt)
    df = n1 + n2 - 2
    A, B = mat[:, ref], mat[:, alt]
    m1, m2 = np.nanmean(A, 1), np.nanmean(B, 1)
    ss1 = np.nansum((A - m1[:, None]) ** 2, 1)
    ss2 = np.nansum((B - m2[:, None]) ** 2, 1)
    s2 = (ss1 + ss2) / df
    beta = m2 - m1

    d0, s0_sq, conv = fit_fdist(s2, df)
    print(f"    prior (fitFDist, whole array, {int(np.isfinite(s2).sum()):,} probes): "
          f"d0={d0:.4f}  s0^2={s0_sq:.6f}  converged={conv}")
    d0e = d0 if np.isfinite(d0) else 1e12
    s2_t = (d0e * s0_sq + df * s2) / (d0e + df)
    t = beta / np.sqrt(s2_t * (1.0 / n1 + 1.0 / n2))
    df_mod = d0e + df
    p = 2 * stats.t.sf(np.abs(t), df=df_mod)

    prow = {pr: i for i, pr in enumerate(probes)}
    out = []
    for gene in PANEL:
        cand = [prow[pr] for pr in sym2probes.get(gene, []) if pr in prow]
        if not cand:
            continue
        forced_pr = (forced or {}).get(gene)
        if forced_pr and forced_pr in prow:
            i = prow[forced_pr]
            how = "CT"
        else:
            i = max(cand, key=lambda k: abs(t[k]) if np.isfinite(t[k]) else -1)
            how = "max|t|"
        out.append({"gene": gene, "probe": probes[i], "probe_rule": how,
                    "log2FC": float(beta[i]), "t": float(t[i]), "p": float(p[i]),
                    "df_mod": float(df_mod), "mean_ref": float(m1[i]),
                    "mean_alt": float(m2[i]), "s2_g": float(s2[i]),
                    "s2_tilde": float(s2_t[i])})
    ps = np.array([r["p"] for r in out])
    q = stats.false_discovery_control(ps, method="bh")
    for r, qq in zip(out, q):
        r["q"] = float(qq)
    out.sort(key=lambda r: r["p"])
    return out, {"d0": d0, "d0_converged": conv, "s0_sq": s0_sq, "df": df,
                 "df_mod": float(df_mod), "n_tested": len(out),
                 "n_sig": int((ps < 0.05).sum()), "n_fdr": int((q < 0.05).sum())}


def sym2probes_for(platform: str) -> dict[str, list[str]]:
    m: dict[str, list[str]] = {}
    with (REF / f"{platform}_probes.tsv").open(encoding="utf-8") as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                m.setdefault(p[1].upper(), []).append(p[0])
    return m


def ct_forced_probes() -> dict[str, str]:
    p = WS / "Cardiovascular_Toxicology_submission/datasets/GSE76701_59gene_validation.tsv"
    d: dict[str, str] = {}
    if p.exists():
        with p.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                d[row["Gene"]] = row["Probe"]
    return d


def emit(b, path: Path):
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Gene", "Probe", "Mean_ref", "Mean_alt", "log2FC",
                    "t_statistic", "p_value", "BH_FDR", "df_mod"])
        for r in b["results"]:
            w.writerow([r["gene"], r["probe"], f"{r['mean_ref']:.4f}",
                        f"{r['mean_alt']:.4f}", f"{r['log2FC']:.4f}", f"{r['t']:.4f}",
                        f"{r['p']:.6e}", f"{r['q']:.6e}", f"{r['df_mod']:.3f}"])
    print(f"  wrote {path.relative_to(ROOT)}")


def main() -> int:
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    bundles = []

    if which in ("all", "GSE76701"):
        m = WS / "geo_data/GSE76701_matrix.txt.gz"
        titles, chars, probes, mat = parse_series(m)
        ref = [i for i, t in enumerate(titles) if t.lower().startswith("non-failing")]
        alt = [i for i, t in enumerate(titles) if t.lower().startswith("failing")]
        print(f"\n{'=' * 100}\nGSE76701 [NF vs HF]  GPL570  samples={len(titles)} "
              f"NF={len(ref)} HF={len(alt)}\n{'=' * 100}")
        res, summ = moderated(mat, ref, alt, probes, sym2probes_for("GPL570"),
                              forced=ct_forced_probes())
        print(f"  mapped={summ['n_tested']}  nominal p<0.05={summ['n_sig']}  "
              f"BH FDR<0.05={summ['n_fdr']}")
        print(f"  {'gene':9}{'probe':>13}{'log2FC':>9}{'t':>9}{'p':>11}{'q':>11}  rule")
        for r in res[:15]:
            print(f"  {r['gene']:9}{r['probe']:>13}{r['log2FC']:9.4f}{r['t']:9.4f}"
                  f"{r['p']:11.4e}{r['q']:11.4e}  {r['probe_rule']}")
        b = {"gse": "GSE76701", "tag": "NF vs HF", "summary": summ, "results": res,
             "n_ref": len(ref), "n_alt": len(alt)}
        bundles.append(b)
        emit(b, CORR / "GSE76701_corrected_limma.tsv")

    if which in ("all", "GSE57338"):
        m = REF / "GSE57338_series_matrix.txt.gz"
        if m.exists():
            titles, chars, probes, mat = parse_series(m)
            samples = [{} for _ in titles]
            for line in chars:
                if len(line) != len(titles):
                    continue
                for i, v in enumerate(line):
                    if ":" in v:
                        k, val = v.split(":", 1)
                        samples[i][k.strip().lower()] = val.strip().lower()
            ref = [i for i, s in enumerate(samples) if s.get("disease status") == "non-failing"]
            alt = [i for i, s in enumerate(samples) if s.get("disease status") == "idiopathic dilated cmp"]
            print(f"\n{'=' * 100}\nGSE57338 [NF vs IDCM]  GPL11532  samples={len(titles)} "
                  f"NF={len(ref)} IDCM={len(alt)}\n{'=' * 100}")
            res, summ = moderated(mat, ref, alt, probes, sym2probes_for("GPL11532"))
            print(f"  mapped={summ['n_tested']}  nominal p<0.05={summ['n_sig']}  "
                  f"BH FDR<0.05={summ['n_fdr']}")
            print(f"  {'gene':9}{'probe':>13}{'log2FC':>9}{'t':>9}{'p':>11}{'q':>11}")
            for r in res[:12]:
                print(f"  {r['gene']:9}{r['probe']:>13}{r['log2FC']:9.4f}{r['t']:9.4f}"
                      f"{r['p']:11.4e}{r['q']:11.4e}")
            b = {"gse": "GSE57338", "tag": "NF vs IDCM", "summary": summ,
                 "results": res, "n_ref": len(ref), "n_alt": len(alt)}
            bundles.append(b)
            emit(b, CORR / "GSE57338_corrected_limma.tsv")

    if which in ("all", "GSE21610"):
        m = WS / "geo_data/GSE21610_matrix.txt.gz"
        if m.exists():
            titles, chars, probes, mat = parse_series(m)
            if np.nanmax(mat) > 100:
                print("  [note] GSE21610 is on the linear MAS5 scale -> log2")
                mat = np.log2(np.clip(mat, 1e-6, None))
            samples = [{} for _ in titles]
            for line in chars:
                if len(line) != len(titles):
                    continue
                for i, v in enumerate(line):
                    if ":" in v:
                        k, val = v.split(":", 1)
                        samples[i][k.strip().lower()] = val.strip().lower()
            g = {k: [i for i, s in enumerate(samples) if s.get("vad status") == v]
                 for k, v in {"NF": "unsupported", "pre": "before vad support",
                              "post": "after vad support"}.items()}
            print(f"\n{'=' * 100}\nGSE21610  GPL570  NF={len(g['NF'])} pre-VAD={len(g['pre'])} "
                  f"post-VAD={len(g['post'])}\n{'=' * 100}")
            for tag, a, b_ in (("NF vs pre-VAD", g["NF"], g["pre"]),
                               ("NF vs post-VAD", g["NF"], g["post"]),
                               ("pre-VAD vs post-VAD", g["pre"], g["post"])):
                res, summ = moderated(mat, a, b_, probes, sym2probes_for("GPL570"))
                print(f"  {tag:22} mapped={summ['n_tested']} nominal={summ['n_sig']} "
                      f"FDR={summ['n_fdr']}")
                bundles.append({"gse": "GSE21610", "tag": tag, "summary": summ,
                                "results": res, "n_ref": len(a), "n_alt": len(b_)})

    (OUT / "corrected_limma.json").write_text(
        json.dumps(bundles, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
    print(f"\nwrote {OUT / 'corrected_limma.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
