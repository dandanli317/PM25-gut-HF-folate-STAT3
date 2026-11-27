#!/usr/bin/env python -X utf8
"""review_fix_14_pubmed.py -- second-source (PubMed) cross-check of the reference list.

The Crossref pass in review_fix_12 established that no reference has a wrong
author, volume or page, but it was a single source. This script re-checks every
entry against PubMed E-utilities and writes a per-reference comparison of the
two sources.

PubMed query strategy (found by probing, see the module docstring history):
a phrase search in ``[Title]`` returns nothing for long titles and ranks recent
irrelevant papers first, so the reliable form is

    <surname>[Author] AND <journal>[Journal] AND <year>[DP]

which returns the correct record among a handful of candidates; the best
candidate is then chosen by title similarity, exactly as in the Crossref pass.

Outputs audit/results/reference_verification_pubmed.json and prints a table of
the references for which the two sources disagree.
"""
from __future__ import annotations

import importlib.util
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"
CROSSREF = ROOT / "audit" / "results" / "reference_verification.json"
OUT = ROOT / "audit" / "results" / "reference_verification_pubmed.json"
UA = {"User-Agent": "dsh-ref-verify/1.0 (mailto:corresponding@example.org)"}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

spec = importlib.util.spec_from_file_location(
    "rv", Path(__file__).with_name("review_fix_12_verify_refs.py"))
rv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rv)


def get(url: str, tries: int = 3) -> dict:
    req = urllib.request.Request(url, headers=UA)
    for i in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.load(r)
        except Exception:
            time.sleep(1.5 * (i + 1))
    return {}


def esearch(term: str, retmax: int = 10) -> list[str]:
    q = urllib.parse.quote(term)
    d = get(f"{EUTILS}esearch.fcgi?db=pubmed&retmode=json&retmax={retmax}&term={q}")
    return d.get("esearchresult", {}).get("idlist", [])


def esummary(ids: list[str]) -> list[dict]:
    if not ids:
        return []
    d = get(f"{EUTILS}esummary.fcgi?db=pubmed&retmode=json&id={','.join(ids)}")
    res = d.get("result", {})
    return [res[i] for i in ids if i in res]


def pm_year(rec: dict) -> str | None:
    m = re.search(r"(?:19|20)\d{2}", rec.get("pubdate") or "")
    return m.group(0) if m else None


def pm_title(rec: dict) -> str:
    return re.sub(r"<[^>]+>", "", rec.get("title") or "").rstrip(".")


def pm_first_surname(rec: dict) -> str:
    au = rec.get("authors") or []
    if not au:
        return ""
    return (au[0].get("name") or "").split(" ")[0]


def find(p: dict) -> list[dict]:
    """Collect candidates from every query variant, then score them together.

    Stopping at the first query that returns anything was the wrong choice: the
    author/journal/year query can return a handful of other papers by the same
    first author and the correct record then never enters the pool.
    """
    sur, jr, yr = p["first_surname"], p["journal"] or "", p["year"] or ""
    words = " ".join(re.findall(r"[A-Za-z0-9.]+", p["title"])[:7])
    terms = []
    if sur and jr and yr:
        terms.append(f"{sur}[Author] AND {jr}[Journal] AND {yr}[DP]")
    if sur and yr:
        terms.append(f"{sur}[Author] AND {yr}[DP]")
    if jr and yr and words:
        terms.append(f"{words}[Title] AND {jr}[Journal] AND {yr}[DP]")
    if words:
        terms.append(f"{words}[Title]")

    seen, out = set(), []
    for t in terms:
        ids = [i for i in esearch(t) if i not in seen]
        seen.update(ids)
        out += esummary(ids)
        time.sleep(0.35)
    return out


def compare(p: dict, rec: dict) -> dict:
    import difflib
    ct = pm_title(rec)
    sim = difflib.SequenceMatcher(None, rv.norm(p["title"]), rv.norm(ct)).ratio()
    sur = pm_first_surname(rec)
    year = pm_year(rec)
    doi = ""
    for a in rec.get("articleids") or []:
        if a.get("idtype") == "doi":
            doi = a.get("value")
    d = {"pmid": rec.get("uid"), "pm_title": ct, "pm_journal": rec.get("source"),
         "pm_year": year, "pm_volume": rec.get("volume"),
         "pm_issue": rec.get("issue"), "pm_pages": rec.get("pages"),
         "pm_doi": doi, "pm_first_surname": sur,
         "title_similarity": round(sim, 3)}
    author_ok = (not p["first_surname"] or not sur
                 or rv.norm(p["first_surname"]) == rv.norm(sur)
                 or rv.norm(sur).startswith(rv.norm(p["first_surname"])))
    year_ok = (not p["year"] or not year or p["year"] == year)
    issues, sev = [], "OK"
    d["identity_confirmed"] = bool(sim >= 0.90 and author_ok and year_ok)
    if not d["identity_confirmed"]:
        issues.append(f"no confident PubMed match (title sim {sim:.2f})")
        d["issues"], d["severity"] = issues, "NOMATCH"
        return d
    if not author_ok:
        issues.append(f"first author: '{p['first_surname']}' vs '{sur}'")
        sev = "CRITICAL"
    if not year_ok:
        issues.append(f"year: {p['year']} vs {year}")
        sev = "CRITICAL" if sev == "OK" else sev
    if p["volume"] and d["pm_volume"] and str(p["volume"]) != str(d["pm_volume"]):
        issues.append(f"volume: {p['volume']} vs {d['pm_volume']}")
        if sev == "OK":
            sev = "CRITICAL"
    if p["pages"] and d["pm_pages"]:
        a = re.findall(r"\d+", p["pages"])
        b = re.findall(r"\d+", str(d["pm_pages"]))
        if a and b:
            drift = abs(int(a[0]) - int(b[0]))
            if drift >= 5:
                issues.append(f"first page: {a[0]} vs {b[0]}")
                if sev == "OK":
                    sev = "CRITICAL"
            elif drift > 0:
                issues.append(f"first page drift {drift}: {a[0]} vs {b[0]}")
                if sev == "OK":
                    sev = "WARNING"
    if sim < 0.985 and sim >= 0.90:
        issues.append(f"title text differs: '{p['title'][:60]}' vs '{ct[:60]}'")
        if sev == "OK":
            sev = "WARNING"
    d["issues"], d["severity"] = issues, sev
    return d


def main() -> None:
    refs = rv.extract_references()
    results = []
    for n, txt in refs:
        p = rv.parse_entry(txt)
        cands = find(p)
        best = max(cands, key=lambda r: rv.score(
            {**p, "title": p["title"]},
            {"title": [pm_title(r)], "subtitle": [],
             "author": [{"family": pm_first_surname(r)}],
             "issued": {"date-parts": [[pm_year(r)]]},
             "container-title": [r.get("source") or ""],
             "volume": r.get("volume")})) if cands else None
        c = compare(p, best) if best else {"severity": "NOMATCH",
                                           "issues": ["PubMed returned nothing"]}
        results.append({"n": n, "parsed": p, **c})
        print(f"[{n:2d}] {c['severity']:8s} sim={c.get('title_similarity', 0):.2f} "
              f"pmid={c.get('pmid', '-')}  {'; '.join(c['issues'])[:95]}")
        time.sleep(0.4)

    OUT.write_text(json.dumps(results, indent=1, ensure_ascii=False), encoding="utf-8")
    tally = {}
    for r in results:
        tally[r["severity"]] = tally.get(r["severity"], 0) + 1
    print("\nPubMed tally:", tally)

    cr = {r["n"]: r for r in json.loads(CROSSREF.read_text(encoding="utf-8"))}
    print("\nreferences where PubMed and Crossref disagree on severity:")
    for r in results:
        a, b = cr.get(r["n"], {}).get("severity"), r["severity"]
        both_ok = a in ("OK", "INFO") and b in ("OK", "INFO")
        if not both_ok:
            print(f"  [{r['n']:2d}] crossref={a:8s} pubmed={b:8s} "
                  f"| {r['parsed']['journal']} {r['parsed']['year']}")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
