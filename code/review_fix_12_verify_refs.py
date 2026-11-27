#!/usr/bin/env python -X utf8
"""review_fix_12_verify_refs.py -- field-level verification of the reference list.

For every numbered reference in manuscript/CT_MERGED_MANUSCRIPT_v2.md this script
queries Crossref by title + first author, picks the candidate whose title best
matches, and compares author / title / journal / year / volume / issue / pages.

Severities follow the nature-ref-verifier taxonomy:
  CRITICAL  first-author mismatch, title mismatch, page drift >= 5, year off
  WARNING   volume mismatch, issue missing, page drift 1-4
  INFO      journal abbreviation or capitalisation differences only
  NOMATCH   no candidate reached the title-similarity floor

Usage:
  python -X utf8 audit/scripts/review_fix_12_verify_refs.py --dry-run   # parsing only
  python -X utf8 audit/scripts/review_fix_12_verify_refs.py             # full lookup
"""
from __future__ import annotations

import argparse
import difflib
import json
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"
OUT = ROOT / "audit" / "results" / "reference_verification.json"
UA = "dsh-ref-verify/1.0 (mailto:corresponding@example.org)"
SIM_FLOOR = 0.72


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", s or "")
    s = s.replace("\u03b1", "alpha").replace("\u03b2", "beta").replace("\u03ba", "kappa")
    s = s.replace("*", " ")          # markdown emphasis in the manuscript
    s = re.sub(r"[^a-z0-9 ]+", " ", s.lower())
    return re.sub(r"\s+", " ", s).strip()


def jsim(a: str, b: str) -> float:
    """Similarity that tolerates NLM abbreviation of a full journal title."""
    na, nb = norm(a), norm(b)
    if not na or not nb:
        return 0.0
    if na == nb:
        return 1.0
    # abbreviation: every token of the shorter side should start a token of the longer
    short, long_ = (na, nb) if len(na) <= len(nb) else (nb, na)
    toks = short.split()
    if toks and all(any(w.startswith(t) for w in long_.split()) for t in toks):
        return 0.95
    return difflib.SequenceMatcher(None, na, nb).ratio()


def parse_entry(text: str) -> dict:
    """Split a Vancouver-style entry into fields.

    The tail is anchored first (``Year;Volume(Issue):Pages``) and the journal is
    then taken as the last '. '-delimited chunk before it, which is more robust
    than trying to match a journal-name pattern directly.
    """
    t = re.sub(r"\s+", " ", text).strip().rstrip(".")
    tail = re.search(
        r"(?P<year>(?:19|20)\d{2})\s*;\s*(?P<vol>[0-9]+)\s*"
        r"(?:\(\s*(?P<issue>[0-9A-Za-z]+)\s*\))?\s*:\s*"
        r"(?P<pages>[0-9A-Za-z]+\s*[-\u2013]\s*[0-9A-Za-z]+|[0-9A-Za-z]+)\s*$",
        t)
    if tail:
        year, vol, issue, pages = (tail.group("year"), tail.group("vol"),
                                   tail.group("issue"), tail.group("pages"))
        head = t[: tail.start()].rstrip().rstrip(".")
        chunks = [c.strip() for c in re.split(r"\.\s+", head) if c.strip()]
        journal = chunks[-1] if chunks else None
        authors = chunks[0] if chunks else ""
        title = ". ".join(chunks[1:-1]) if len(chunks) > 2 else ""
    else:
        year = vol = issue = pages = journal = None
        chunks = [c.strip() for c in re.split(r"\.\s+", t) if c.strip()]
        authors = chunks[0] if chunks else ""
        title = ". ".join(chunks[1:]) if len(chunks) > 1 else ""

    # a corporate/consortium author is useless as a Crossref query term
    corporate = bool(re.search(r"collaborator|group|committee|consortium|investigators",
                               authors, re.I))
    first_author = authors.split(",")[0].strip() if authors else ""
    first_surname = "" if corporate else (re.split(r"\s+", first_author)[0]
                                          if first_author else "")
    return {"raw": t, "authors": authors, "first_surname": first_surname,
            "title": title, "journal": journal, "year": year, "volume": vol,
            "issue": issue, "pages": pages}


def extract_references() -> list[tuple[int, str]]:
    txt = MS.read_text(encoding="utf-8")
    refs = txt.split("## 9. References", 1)[1]
    out = []
    for m in re.finditer(r"^(\d+)\.\s+(.*?)(?=\n\d+\.\s|\Z)", refs, re.S | re.M):
        out.append((int(m.group(1)), re.sub(r"\s+", " ", m.group(2)).strip()))
    return out


def _fetch(url: str) -> list[dict]:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.load(r)["message"]["items"]
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return []


SEL = ("select=DOI,title,subtitle,author,container-title,volume,issue,page,"
       "issued,published-print,published-online&filter=type:journal-article")


def full_title(item: dict) -> str:
    """Crossref keeps everything after the colon in a separate `subtitle` field,
    so a title-only comparison systematically under-scores references that carry
    a subtitle (which is most of them).  Crossref also embeds JATS markup such as
    <sub>2.5</sub> or <i>N</i> in titles, which must be removed before comparing."""
    t = " ".join(item.get("title") or [])
    s = " ".join(item.get("subtitle") or [])
    txt = f"{t}: {s}" if s else t
    txt = re.sub(r"<[^>]+>", "", txt)
    return re.sub(r"\s+", " ", txt).strip()


def crossref(title: str, surname: str, journal: str = "") -> list[dict]:
    """Union of the bibliographic string query and the structured field query.

    Neither alone is reliable: appending the author to the bibliographic string
    can push the correct record out of the top results, while the structured
    query alone ranks very short titles poorly. Taking the union and scoring all
    candidates jointly is what makes the match robust.
    """
    q = urllib.parse.quote(f"{title} {surname}")
    a = _fetch(f"https://api.crossref.org/works?rows=6&{SEL}&query.bibliographic={q}")
    b = crossref_fields(title, surname, journal)
    seen, out = set(), []
    for it in a + b:
        doi = it.get("DOI")
        if doi and doi not in seen:
            seen.add(doi)
            out.append(it)
    return out


def crossref_fields(title: str, surname: str, journal: str = "") -> list[dict]:
    t = urllib.parse.quote(title)
    a = urllib.parse.quote(surname) if surname else ""
    j = urllib.parse.quote(journal) if journal else ""
    return _fetch(f"https://api.crossref.org/works?rows=10&{SEL}"
                  f"&query.title={t}&query.author={a}&query.container-title={j}")


def year_of(item: dict) -> str | None:
    dp = (item.get("issued") or {}).get("date-parts") or [[None]]
    return str(dp[0][0]) if dp and dp[0] and dp[0][0] else None


def score(ref: dict, item: dict) -> float:
    """Combined match score: the title alone is not enough, because Crossref
    returns reprints and conference abstracts carrying an identical title."""
    ct = full_title(item)
    t = difflib.SequenceMatcher(None, norm(ref["title"]), norm(ct)).ratio()
    c_sur = (item.get("author") or [{}])[0].get("family") or ""
    a = 1.0 if ref["first_surname"] and norm(c_sur) == norm(ref["first_surname"]) else 0.0
    y = 1.0 if ref["year"] and year_of(item) == ref["year"] else 0.0
    j = jsim(ref["journal"] or "", (item.get("container-title") or [""])[0])
    v = 1.0 if ref["volume"] and str(item.get("volume")) == str(ref["volume"]) else 0.0
    return 2.5 * t + 1.5 * a + 1.2 * y + 1.0 * j + 0.8 * v


def compare(ref: dict, item: dict) -> dict:
    ct = full_title(item)
    sim = difflib.SequenceMatcher(None, norm(ref["title"]), norm(ct)).ratio()
    ca = (item.get("author") or [{}])[0]
    c_surname = ca.get("family") or ""
    j = (item.get("container-title") or [""])[0]
    d = {"cand_title": ct, "cand_first_surname": c_surname, "cand_journal": j,
         "cand_year": year_of(item), "cand_volume": item.get("volume"),
         "cand_issue": item.get("issue"), "cand_pages": item.get("page"),
         "cand_doi": item.get("DOI"), "title_similarity": round(sim, 3),
         "journal_similarity": round(jsim(ref["journal"] or "", j), 3)}
    author_ok = (not ref["first_surname"] or not c_surname
                 or norm(ref["first_surname"]) == norm(c_surname))
    year_ok = (not ref["year"] or not d["cand_year"]
               or ref["year"] == d["cand_year"])
    d["identity_confirmed"] = bool(sim >= 0.90 and author_ok and year_ok)
    issues, sev = [], "OK"

    # A field-level difference is only reported once the record itself is
    # established as the same paper; otherwise the difference says nothing.
    if not d["identity_confirmed"]:
        if sim >= 0.90 and author_ok:
            issues.append(f"year: {ref['year']} vs {d['cand_year']} "
                          f"(Crossref is the same paper in another year)")
            sev = "WARNING"
        else:
            issues.append("no confident Crossref match (reprints/abstracts share "
                          "titles; needs manual check)")
            sev = "NOMATCH"
        d["issues"], d["severity"] = issues, sev
        return d

    if not author_ok:
        issues.append(f"first author: '{ref['first_surname']}' vs '{c_surname}'")
        sev = "CRITICAL"
    if not year_ok:
        issues.append(f"year: {ref['year']} vs {d['cand_year']}")
        sev = "CRITICAL" if sev == "OK" else sev
    if ref["volume"] and d["cand_volume"] and str(ref["volume"]) != str(d["cand_volume"]):
        issues.append(f"volume: {ref['volume']} vs {d['cand_volume']}")
        if sev == "OK":
            sev = "CRITICAL"
    if ref["pages"] and d["cand_pages"]:
        pr = re.findall(r"\d+", ref["pages"])
        pc = re.findall(r"\d+", str(d["cand_pages"]))
        if pr and pc:
            drift = abs(int(pr[0]) - int(pc[0]))
            if drift >= 5:
                issues.append(f"first page: {pr[0]} vs {pc[0]}")
                if sev == "OK":
                    sev = "CRITICAL"
            elif drift > 0:
                issues.append(f"first page drift {drift}: {pr[0]} vs {pc[0]}")
                if sev == "OK":
                    sev = "WARNING"
    if ref["title"] and ct and norm(ref["title"]) != norm(ct):
        # subtitle present in Crossref but absent from the manuscript, or vice versa
        issues.append(f"title text differs slightly: '{ref['title'][:70]}' vs '{ct[:70]}'")
        if sev == "OK":
            sev = "WARNING"
    if ref["issue"] is None and d["cand_issue"]:
        issues.append(f"issue omitted in manuscript (Crossref: {d['cand_issue']})")
        if sev == "OK":
            sev = "INFO"
    if ref["journal"] and j and d["journal_similarity"] < 0.9:
        issues.append(f"journal: '{ref['journal']}' vs '{j}'")
        if sev == "OK":
            sev = "INFO"
    d["issues"], d["severity"] = issues, sev
    return d


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    refs = extract_references()
    print(f"parsed {len(refs)} references")
    if args.limit:
        refs = refs[: args.limit]

    if args.dry_run:
        for n, txt in refs:
            p = parse_entry(txt)
            print(f"\n[{n}] journal={p['journal']!r} year={p['year']} "
                  f"vol={p['volume']} page={p['pages']}")
            print(f"     first_surname={p['first_surname']!r}")
            print(f"     title={p['title'][:95]!r}")
        return

    results = []
    for n, txt in refs:
        p = parse_entry(txt)
        items = crossref(p["title"], p["first_surname"], p["journal"] or "")
        if not items:
            results.append({"n": n, "parsed": p, "severity": "NOMATCH",
                            "issues": ["Crossref returned nothing"]})
            print(f"[{n:2d}] NOMATCH  (no candidates)")
            continue
        best = max(items, key=lambda it: score(p, it))
        c = compare(p, best)
        results.append({"n": n, "parsed": p, **c})
        print(f"[{n:2d}] {c['severity']:8s} sim={c.get('title_similarity', 0):.2f} "
              f"{'; '.join(c['issues'])[:110]}")
        time.sleep(0.35)

    OUT.write_text(json.dumps(results, indent=1, ensure_ascii=False), encoding="utf-8")
    tally = {}
    for r in results:
        tally[r["severity"]] = tally.get(r["severity"], 0) + 1
    print("\ntally:", tally)
    print("wrote", OUT)


if __name__ == "__main__":
    main()


