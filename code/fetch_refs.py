#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
fetch_refs.py — download the authoritative reference data needed to audit the
project's hard-coded probe map and its claims about GSE76701.

  * GPL570 / GPL11532 platform annotation  -> probe -> gene symbol
  * GSE76701 series + sample metadata      -> design, n, and whether HDAC7 exists
"""
from __future__ import annotations

import gzip
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "audit" / "ref"
REF.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 (compatible; PM25HF-audit/1.0)"}


def get(url: str, timeout: int = 600) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def fetch(url: str, dest: Path, min_bytes: int = 1000) -> bool:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        print(f"  cached {dest.name} ({dest.stat().st_size:,} B)")
        return True
    try:
        b = get(url)
        dest.write_bytes(b)
        print(f"  saved  {dest.name} ({len(b):,} B)")
        return True
    except Exception as exc:  # noqa: BLE001
        print(f"  miss   {url} -> {type(exc).__name__}: {exc}")
        return False


def build_map(gpl: str, gz: Path) -> Path:
    out = REF / f"{gpl}_probes.tsv"
    sym_idx, in_tab, kept = None, False, 0
    with gzip.open(gz, "rt", encoding="utf-8", errors="replace") as fh, \
            out.open("w", encoding="utf-8") as w:
        w.write("probe\tsymbol\n")
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tab:
                continue
            parts = line.rstrip("\n").split("\t")
            if sym_idx is None:
                hdr = [p.strip().lower() for p in parts]
                for cand in ("gene symbol", "gene_symbol", "symbol", "gene assignment"):
                    if cand in hdr:
                        sym_idx = hdr.index(cand)
                        break
                if sym_idx is None:
                    print(f"  !! {gpl}: no symbol column, header={hdr[:12]}")
                    return out
                continue
            if len(parts) <= sym_idx:
                continue
            sym = parts[sym_idx].strip()
            if not sym or sym == "---":
                continue
            for s in sym.split(" // ")[0].split(" /// "):
                s = s.strip()
                if s:
                    w.write(f"{parts[0]}\t{s}\n")
                    kept += 1
    print(f"  {gpl}: {kept:,} probe->symbol rows -> {out.name}")
    return out


def main() -> int:
    for gpl in ("GPL570", "GPL11532"):
        print(f"\n=== {gpl} annotation ===")
        gz = REF / f"{gpl}.annot.gz"
        if fetch(f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{gpl[:-3]}nnn/{gpl}/annot/{gpl}.annot.gz", gz):
            build_map(gpl, gz)

    print("\n=== GEO series/sample metadata ===")
    for gse in ("GSE76701", "GSE57338", "GSE21610", "GSE183852", "GSE57345"):
        print(f"\n-- {gse} --")
        fetch(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief",
              REF / f"{gse}_series.txt", 200)
        fetch(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief",
              REF / f"{gse}_samples.txt", 500)
    return 0


if __name__ == "__main__":
    sys.exit(main())
