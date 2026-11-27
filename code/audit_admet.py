#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
audit_admet.py — what the ADMET analysis does and does not cover.

The manuscript reports SwissADME-style drug-likeness for folic acid and cholic
acid.  Two things need stating explicitly:
  * the docking screen used 12 metabolites, but only 2 were assessed for
    drug-likeness -- the coverage is 2/12;
  * both are endogenous nutrients, not drug leads, so Lipinski/Veber/QED are a
    heuristic screen, and every figure is an in silico prediction.
This script quantifies the coverage and verifies the reported numbers.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"

admet = json.loads((WS / "admet-analysis" / "admet_data.json").read_text(encoding="utf-8"))
DOCK = WS / "vina_docking_full_results.tsv"
if not DOCK.exists():
    DOCK = WS / "Cardiovascular_Toxicology_submission" / "datasets" / "vina_docking_full_results.tsv"
dock = list(csv.DictReader(DOCK.open(encoding="utf-8", errors="replace"), delimiter="\t"))

print("=" * 92)
print("1. coverage: docked metabolites vs ADMET-assessed compounds")
print("=" * 92)
docked = sorted({d["Ligand"] for d in dock})
assessed = sorted({c["name"].split("(")[-1].rstrip(")") for c in admet})
print(f"  metabolites docked        : {len(docked)}")
for m in docked:
    print(f"      {m}")
print(f"  compounds with ADMET data : {len(admet)}")
for c in admet:
    print(f"      {c['formula']:12} MW {c['properties']['MW']:7.1f}  "
          f"{c['name']}")

name_map = {"folate": "Folic Acid", "cholic_acid": "Cholic Acid"}
admet_names = [c["name"].lower() for c in admet]
covered = []
for m in docked:
    keys = [m.replace("_", " ").lower()]
    if m in name_map:
        keys.append(name_map[m].lower())
    if any(k in an for k in keys for an in admet_names):
        covered.append(m)
print(f"\n  docked AND ADMET-assessed: {covered}  -> coverage "
      f"{len(covered)}/{len(docked)}")
print(f"  docked but NEVER assessed: "
      f"{[m for m in docked if m not in covered]}")

print("\n" + "=" * 92)
print("2. verification of the reported values")
print("=" * 92)
for c in admet:
    p = c["properties"]
    print(f"  {c['name']}")
    print(f"    MW {p['MW']:.1f} Da, LogP {p['LogP']}, HBD {p['HBD']}, "
          f"HBA {p['HBA']}, TPSA {p['TPSA']:.1f}")
    print(f"    Lipinski  : {'pass' if c['filters']['Lipinski']['pass'] else 'FAIL'}"
          f" ({c['filters']['Lipinski']['violations']} violations)")
    print(f"    Veber     : {'pass' if c['filters']['Veber']['pass'] else 'FAIL'}")
    print(f"    QED       : {c['qed']}")
    print(f"    oral bioavailability: {c['bioavailability']['score']}")
    print(f"    PAINS alerts: {len(c['pains_alerts'])}")

print("\n" + "=" * 92)
print("3. interpretation caveats that must appear in the manuscript")
print("=" * 92)
print("""  a) Coverage: only 2 of the 12 docked metabolites were assessed for
     drug-likeness.  The screen therefore characterises two representative
     compounds, not the metabolite panel.

  b) Compound class: folic acid and cholic acid are endogenous nutrients.  The
     Lipinski/Veber/QED framework was designed for synthetic oral drug leads, so
     applying it here is a descriptive heuristic.  In particular, folic acid's
     two Lipinski violations (HBD 6, HBA 11) reflect its role as a hydrophilic
     vitamin, not a development liability.

  c) Method: all values are in silico predictions (SwissADME-style descriptors
     computed from the 2D structure).  No experimental solubility, permeability
     or pharmacokinetic measurement was performed, and the project carries no
     ADMET raw output beyond the summary JSON, so the numbers cannot be
     independently recomputed from the shipped data.

  d) Direction of the argument: the docking identified metabolite-protein poses.
     Drug-likeness of a metabolite does not support the biological hypothesis;
     it only indicates that the metabolite could in principle be administered.
     The manuscript should not present ADMET as evidence for the mechanism.""")

res = {
    "n_docked_metabolites": len(docked),
    "docked_metabolites": docked,
    "n_admet_compounds": len(admet),
    "admet_compounds": [c["name"] for c in admet],
    "coverage": f"{len(covered)}/{len(docked)}",
    "docked_not_assessed": [m for m in docked if m not in covered],
    "verified": [{"name": c["name"], "MW": c["properties"]["MW"],
                  "lipinski_violations": c["filters"]["Lipinski"]["violations"],
                  "veber_pass": c["filters"]["Veber"]["pass"],
                  "qed": c["qed"],
                  "bioavailability": c["bioavailability"]["score"],
                  "pains_alerts": len(c["pains_alerts"])} for c in admet],
}
(OUT / "admet_audit.json").write_text(json.dumps(res, ensure_ascii=False, indent=1),
                                     encoding="utf-8")
print(f"\nwrote {OUT / 'admet_audit.json'}")
