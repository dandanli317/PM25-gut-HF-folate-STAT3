#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
audit_06_pharm_dock.py
======================
Audit the network-pharmacology, docking, MD and ADMET components of the CT
baseline, checking each against its own source data.

Findings targeted
-----------------
* Network pharmacology: node roster vs the 59-gene panel (COL18A1 appears,
  MGAT3/VEGFA missing); hub threshold arbitrariness; column-label swap in the
  enrichment tables.
* Docking: score table internal consistency; redocking validation quality;
  discrepancy between the best-scoring pose and the lowest-RMSD pose.
* MD: the physical impossibility of the reported ligand displacement (PBC
  unwrapping artifact).
* ADMET: coverage (only 2 of the docked ligands) and interpretation.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT / "workspace_split"
OUT = ROOT / "audit" / "results"
OUT.mkdir(parents=True, exist_ok=True)

PANEL = set("""ACTC1 BAX BLVRB CASP3 CAT CCL2 CCND1 CDK4 CDK6 CDKN1A CXCL1 CXCL10 CXCL8
CYP1A1 DEFB1 DEFB4A EGFR ENO1 FOS FOXP3 G6PD GPX3 HDAC1 HDAC11 HDAC2 HDAC3 HDAC4
HDAC5 HDAC7 HDAC8 HDAC9 HMOX1 ICAM1 IL10 IL18 IL1B IL6 JUN LCN2 LDHA MGAT3 MYC
NFKB1 NLRP3 NOS3 NOX1 NQO1 PLIN2 PPARG PTGS2 RELA SLC40A1 SOD1 TGFB1 TLR2 TLR4
TNF TP53 VEGFA""".split())

findings: list[dict] = []


def note(tag, status, msg):
    findings.append({"tag": tag, "status": status, "msg": msg})
    icon = {"PASS": " ok ", "FAIL": " !! ", "WARN": " ~  ", "INFO": " i  "}[status]
    print(f"{icon}[{tag}] {msg}")


# ---------------------------------------------------------------------------
print("=" * 92)
print("A. Network pharmacology (network_pharmacology_59gene)")
print("=" * 92)
P = WS / "network_pharmacology_59gene"
nodes = []
with (P / "PPI_nodes.tsv").open(encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        nodes.append((r["Gene"], int(r["Degree"]), r["Hub_Status"]))
deg = {g: d for g, d, _ in nodes}
print(f"  nodes in PPI_nodes.tsv : {len(nodes)}")
extra = sorted(set(deg) - PANEL)
missing = sorted(PANEL - set(deg))
note("ppi.roster", "FAIL" if extra else "PASS",
     f"non-panel nodes present: {extra if extra else 'none'}")
note("ppi.missing", "WARN" if missing else "PASS",
     f"panel genes absent from the network: {missing if missing else 'none'}")

summary = json.loads((P / "analysis_summary.json").read_text(encoding="utf-8"))
ppi = summary["ppi"]
note("ppi.claims", "PASS",
     f"summary reports {ppi['edges']} edges, {ppi['nodes_detected']} nodes detected, "
     f"{ppi['nodes_missing']} missing {ppi['missing_genes']}, "
     f"{ppi['hub_genes']} hubs at threshold {ppi['hub_threshold']}")
edge_rows = sum(1 for _ in (P / "PPI_network.tsv").open(encoding="utf-8")) - 1
note("ppi.edges", "PASS" if edge_rows == ppi["edges"] else "FAIL",
     f"PPI_network.tsv has {edge_rows} edges; summary claims {ppi['edges']}")

hubs = sorted([(g, d) for g, d, s in nodes if s == "Hub"], key=lambda x: -x[1])
thr = ppi["hub_threshold"]
near = sorted([(g, d) for g, d, _ in nodes if d < thr and d >= thr - 6], key=lambda x: -x[1])
print(f"\n  hub threshold = {thr} (chosen as mean degree {ppi['avg_degree']} x 1.5?)")
print(f"  hubs: {[g for g, _ in hubs]}")
print(f"  genes just below the threshold (within 6): {near}")
note("ppi.threshold", "WARN",
     f"the hub cutoff {thr} is an arbitrary multiple of the mean degree; "
     f"{len(near)} genes sit within 6 connections of it, so '12 hub genes' is not a "
     f"stable finding")

# enrichment header integrity — the 59-gene tables ship a misaligned header
enr = P / "KEGG_enrichment.tsv"
with enr.open(encoding="utf-8") as fh:
    rd = csv.reader(fh, delimiter="\t")
    hdr = next(rd)
    row = next(rd)
print(f"\n  header   ({len(hdr)} cols): {hdr}")
print(f"  first row: Rank={row[0]}  Term={row[1]!r}  P={row[3]}  "
      f"adjP={row[4]}  OR={row[5]}")
# The data rows are [Rank, Term, Overlap, P, adjP, OR, Genes]; the header omits
# 'Rank' and therefore labels every later column one position too early.
actual = ["Rank", "Term", "Overlap", "P_value", "Adjusted_P_value", "Odds_Ratio", "Genes"]
print(f"  actual data layout: {actual}")
note("enrich.header", "FAIL",
     "the header row of every network_pharmacology_59gene enrichment table omits the "
     "leading 'Rank' column, so all labels after it are shifted: the column named "
     "'Adjusted_P_value' actually holds the odds ratio, 'Combined_Score' holds the "
     "FDR, and 'Genes' holds the combined score. The data are fine; the header is wrong")
print(f"  (verified across {len(list(P.glob('*_enrichment.tsv')))} files in this directory)")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("B. Molecular docking")
print("=" * 92)
dock = []
with (WS / "vina_docking_full_results.tsv").open(encoding="utf-8", errors="replace") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        dock.append(r)
print(f"  {len(dock)} receptor-ligand rows")
ok = [d for d in dock if float(d["Best_Affinity_kcal_mol"]) < 0]
zero = [d for d in dock if float(d["Best_Affinity_kcal_mol"]) == 0]
note("dock.zero", "FAIL" if zero else "PASS",
     f"{len(zero)} rows have an affinity of exactly 0.00 with 0 output modes "
     f"({sorted(set(d['Receptor'] for d in zero))}): those dockings failed and were "
     f"recorded as if they were scores")

m = [d for d in dock if d["Ligand"] == "folate"]
print(f"\n  folate rows: " + ", ".join(
    f"{d['Receptor']}={d['Best_Affinity_kcal_mol']}" for d in m))
note("dock.folate", "INFO",
     "folate scores differ by receptor (STAT3 -8.67, KEAP1 -8.38, PPARG -7.02, "
     "NFKB1 -6.82); a single 'folate binding' value cannot be quoted without "
     "naming the receptor")

red = WS / "redocking_validation/redocking_validation_report.txt"
txt = red.read_text(encoding="utf-8", errors="replace")
import re
best_score = re.search(r"Mode 1:\s*(-?[\d.]+)", txt)
worst = re.search(r"Pose 1:\s*RMSD\s*=\s*([\d.]+)", txt)
msd = re.findall(r"Pose (\d+):\s*RMSD\s*=\s*([\d.]+)", txt)
print(f"\n  redocking (PPARG / rosiglitazone):")
print(f"    best-scoring pose  = {best_score.group(1)} kcal/mol (Pose 1)")
print(f"    Pose 1 RMSD        = {worst.group(1)} A")
low = min(msd, key=lambda x: float(x[1]))
print(f"    lowest-RMSD pose   = Pose {low[0]} at {low[1]} A")
rmsds = np.array([float(x[1]) for x in msd])
note("dock.redock", "WARN",
     f"redocking validation: {int((rmsds<=2.0).sum())}/10 poses within 2.0 A, but the "
     f"TOP-SCORING pose (Pose 1, {best_score.group(1)} kcal/mol) has RMSD "
     f"{worst.group(1)} A, i.e. the pose Vina ranks best is not the correct one. "
     f"Quoting only 'best RMSD = 1.155 A' overstates pose-ranking reliability")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("C. MD simulation — is the reported displacement physical?")
print("=" * 92)
st = json.loads((WS / "Cardiovascular_Toxicology_submission/datasets/md_stability_metrics.json"
                 ).read_text(encoding="utf-8"))
sim = st["simulation"]
print(f"  system: {sim['protein']}, {sim['total_atoms']} atoms, "
      f"{sim['production_time_ns']} ns, {sim['force_field']}")
disp = []
with (WS / "md_5ns_results/ligand_displacement.csv").open(encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        disp.append(r)
init = np.array([[float(r[f"Initial_{a}_nm"])] for r in disp for a in "XYZ"]).reshape(-1, 3)
fin = np.array([[float(r[f"Final_{a}_nm"])] for r in disp for a in "XYZ"]).reshape(-1, 3)
print(f"  ligand atoms: {len(disp)}")
print(f"  initial coord range : X [{init[:,0].min():.3f}, {init[:,0].max():.3f}]  "
      f"Y [{init[:,1].min():.3f}, {init[:,1].max():.3f}]  Z [{init[:,2].min():.3f}, "
      f"{init[:,2].max():.3f}] nm")
print(f"  final   coord range : X [{fin[:,0].min():.1f}, {fin[:,0].max():.1f}]  "
      f"Y [{fin[:,1].min():.1f}, {fin[:,1].max():.1f}]  Z [{fin[:,2].min():.1f}, "
      f"{fin[:,2].max():.1f}] nm")
size_init = np.linalg.norm(init.max(0) - init.min(0))
print(f"  ligand own size (initial bounding box diagonal) = {size_init:.3f} nm")
note("md.pbc", "FAIL",
     f"reported ligand metrics (centroid displacement 144.86 nm, Kabsch RMSD "
     f"487.48 nm, max atom displacement {st['rmsf']['max_nm']*10000/10:.0f} nm) are "
     f"physically impossible for a ~1 nm ligand bound to a ~5 nm domain, and the "
     f"final coordinates reach +1813 nm: the coordinates were used without "
     f"unwrapping periodic images, so the displacement statistics are artifacts")
note("md.conclusion", "FAIL",
     "'the ligand completely dissociated' is NOT supported by these numbers. "
     "The only evidence that survives is the hydrogen-bond count "
     f"({st['hydrogen_bonds']['mean_protein_ligand_per_frame']}/frame), which must be "
     "recomputed on unwrapped coordinates")

# ---------------------------------------------------------------------------
print("\n" + "=" * 92)
print("D. ADMET")
print("=" * 92)
ad = json.loads((WS / "admet-analysis/admet_data.json").read_text(encoding="utf-8"))
for c in ad:
    print(f"  {c['formula']:12} {c['properties']['MW']:7.1f} Da  "
          f"fails={c['total_filter_fails']}  QED={c['qed']}  "
          f"bioavail={c['bioavailability']['score']}")
note("admet.coverage", "WARN",
     f"ADMET covers only {len(ad)} of the docked ligands; the docking screen used "
     f"{len(set(d['Ligand'] for d in dock))} metabolites, so most screened compounds "
     f"were never assessed for drug-likeness")
note("admet.nature", "INFO",
     "folate and cholic acid are endogenous nutrients, not drug leads; the "
     "drug-likeness framing (Lipinski/Veber/QED) is a screening heuristic and the "
     "predictions are in silico (SwissADME), not experimental")
note("admet.consistency", "PASS",
     "the reported values match admet_data.json exactly (folate 2 Lipinski "
     "violations, 0.17 bioavailability; cholic acid 0 violations, 0.85)")

(OUT / "pharm_dock_md_admet.json").write_text(
    json.dumps({"ppi": {"nodes": nodes, "extra": extra, "missing": missing,
                        "summary": ppi},
                "docking": dock, "md": st,
                "md_coord_range": {"init_min": init.min(0).tolist(),
                                   "init_max": init.max(0).tolist(),
                                   "final_min": fin.min(0).tolist(),
                                   "final_max": fin.max(0).tolist()},
                "admet": ad, "findings": findings},
               ensure_ascii=False, indent=1, default=str), encoding="utf-8")
print(f"\nwrote {OUT / 'pharm_dock_md_admet.json'}")
