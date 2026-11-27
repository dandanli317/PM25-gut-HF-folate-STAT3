#!/usr/bin/env python -X utf8
"""review_fix_15_author_lists.py -- compare the FULL author list, not just the first.

The first-author check in review_fix_12 let a real error through: reference 51
listed "Zhang Y, Shi B, Zhao J, et al." for a paper whose authors are actually
Zhang C, Teng X, Cao Q, Deng Y, Yang M, Wang L, ... (12 authors).  Only the
surname of the first author happened to match, so nothing fired.

This script resolves each reference to a DOI (from the Crossref pass, falling
back to the PubMed pass), fetches the authoritative record, and compares the
surname sequence of the authors printed in the manuscript (up to "et al.")
against the authoritative list.

Outputs audit/results/reference_author_check.json
"""
from __future__ import annotations

import importlib.util
import json
import re
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT_v2.md"
CR = ROOT / "audit" / "results" / "reference_verification.json"
PM = ROOT / "audit" / "results" / "reference_verification_pubmed.json"
OUT = ROOT / "audit" / "results" / "reference_author_check.json"
UA = {"User-Agent": "dsh-ref-verify/1.0 (mailto:corresponding@example.org)"}

# For these entries the Crossref title search returned the wrong record first
# (a reprint, a later review, or a conference abstract), so the DOI taken from
# the Crossref pass would have pointed at another paper's author list.  These
# are the DOIs confirmed by hand for the reference actually cited.
DOI_OVERRIDE = {
    1: "10.1016/S0140-6736(20)30752-2",
    3: "10.1016/j.jacc.2018.07.099",
    20: "10.1136/heartjnl-2014-306022",
    25: "10.3389/fcvm.2022.912760",
    28: "10.1016/j.softx.2015.06.001",
    46: "10.1016/j.jacc.2013.02.092",
    51: "10.1186/s12967-025-06821-8",
}
# reference 13 is an institutional research report, not indexed anywhere
NO_DOI = {13}

spec = importlib.util.spec_from_file_location(
    "rv", Path(__file__).with_name("review_fix_12_verify_refs.py"))
rv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rv)


def ms_surnames(authors_field: str) -> list[str]:
    """Surnames from 'Zhang Y, Shi B, Zhao J, et al.' -> [Zhang, Shi, Zhao]."""
    out = []
    for part in authors_field.split(","):
        p = part.strip()
        if not p or p.lower().startswith("et al"):
            continue
        # drop trailing initials ("Zhang Y" -> "Zhang", "van der Wal HH" -> "van der Wal")
        toks = p.split()
        while toks and re.fullmatch(r"[A-Z]{1,3}\.?", toks[-1]):
            toks.pop()
        if toks:
            out.append(" ".join(toks))
    return out


def credited(doi: str) -> list[str] | None:
    if not doi:
        return None
    try:
        req = urllib.request.Request(f"https://api.crossref.org/works/{doi}",
                                     headers=UA)
        with urllib.request.urlopen(req, timeout=30) as r:
            m = json.load(r)["message"]
        return [(a.get("family") or "").strip() for a in (m.get("author") or [])]
    except Exception:
        return None


def main() -> None:
    cr = {r["n"]: r for r in json.loads(CR.read_text(encoding="utf-8"))}
    pm = {r["n"]: r for r in json.loads(PM.read_text(encoding="utf-8"))}
    refs = dict(rv.extract_references())

    rows = []
    for n in sorted(refs):
        p = rv.parse_entry(refs[n])
        doi = (DOI_OVERRIDE.get(n)
               or cr.get(n, {}).get("cand_doi")
               or pm.get(n, {}).get("pm_doi") or "")
        if n in NO_DOI:
            doi = ""
        listed = ms_surnames(p["authors"])
        auth = credited(doi)
        row = {"n": n, "doi": doi, "listed": listed,
               "authoritative": auth, "verdict": "SKIP", "note": ""}
        if not auth:
            row["note"] = "no DOI resolved; cannot compare author list"
        elif not listed:
            row["note"] = "corporate or unparsed author field"
            row["verdict"] = "SKIP"
        elif re.search(r"collaborator|group|consortium|committee|investigators",
                       p["authors"], re.I):
            # cited under a collaborative byline (e.g. "GBD 2019 Risk Factors
            # Collaborators"); Crossref lists the individual members instead.
            # Both forms are legitimate, so there is nothing to reconcile.
            row["note"] = ("corporate byline; Crossref lists the individual "
                           "authors instead")
            row["verdict"] = "SKIP"
        else:
            k = len(listed)
            ref_sur = auth[:k]
            bad = []
            for a, b in zip(listed, ref_sur):
                na, nb = rv.norm(a), rv.norm(b)
                if not (na == nb or nb.startswith(na) or na.startswith(nb)):
                    bad.append((a, b))
            row["verdict"] = "MISMATCH" if bad else "OK"
            if bad:
                row["note"] = "; ".join(f"'{a}' vs '{b}'" for a, b in bad)
        rows.append(row)
        print(f"[{n:2d}] {row['verdict']:8s} listed={len(listed):2d} "
              f"auth={len(auth) if auth else 0:2d}  {row['note'][:96]}")
        time.sleep(0.25)

    OUT.write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf-8")
    tally = {}
    for r in rows:
        tally[r["verdict"]] = tally.get(r["verdict"], 0) + 1
    print("\ntally:", tally)
    print("\nMISMATCHES:")
    for r in rows:
        if r["verdict"] == "MISMATCH":
            print(f"  [{r['n']}] manuscript : {r['listed']}")
            print(f"       authoritative: {r['authoritative'][:8]}")
            print(f"       {r['note']}")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
