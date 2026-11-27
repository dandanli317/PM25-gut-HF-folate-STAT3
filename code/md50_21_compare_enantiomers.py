#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""md50_21_compare_enantiomers.py -- (2R) versus (2S) run: table and figure.

This is the controlled comparison the whole exercise exists for: the two runs
use byte-identical topology and protocol, differ only in the configuration of the
glutamate alpha carbon, and were both run for 50 ns.

Outputs
  audit/results/md50_enantiomer_comparison.md / .csv
  audit/figures_md50/fig7_enantiomer_comparison.png / .pdf
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
R2R = ROOT / "audit" / "results_2R"
FIG = ROOT / "audit" / "figures_md50"
FIG.mkdir(parents=True, exist_ok=True)

ANG = "\u00c5"
MINUS = "\u2212"
ENDASH = "\u2013"
GE = "\u2265"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Times"],
    "font.size": 9, "axes.linewidth": 0.8, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "legend.frameon": False, "legend.fontsize": 7.5,
    "savefig.dpi": 300, "savefig.bbox": "tight",
    "figure.facecolor": "white", "axes.unicode_minus": False,
})
C = {"blue": "#0F4C81", "orange": "#E07B39", "green": "#2E7D32",
     "red": "#B71C1C", "grey": "#555555", "purple": "#6A3D9A",
     "teal": "#00796B", "shade": "#EFEFEF"}


def load(base, name):
    p = Path(base) / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


M = {"2R": load(R2R, "md50_metrics.json"), "2S": load(RES, "md50_metrics.json")}
N = {"2R": load(R2R, "md50_native_contacts.json"),
     "2S": load(RES, "md50_native_contacts.json")}
E = {"2R": load(R2R, "md50_energy.json"), "2S": load(RES, "md50_energy.json")}
MM = {"2R": load(R2R, "md50_mm_interaction.json"),
      "2S": load(RES, "md50_mm_interaction.json")}
W = {k: v.get("window", {}) for k, v in M.items()}

EQ = W["2S"].get("from_ns", 20.0)
rows = []


def add(q, a, b, unit="", note=""):
    rows.append({"quantity": q, "run_2R": a, "run_2S": b, "unit": unit,
                 "note": note})


def g(k, field="mean"):
    out = {}
    for tag in ("2R", "2S"):
        d = W[tag].get(k) or M[tag].get(k) or {}
        out[tag] = d.get(field)
    return out


print("=" * 84)
print(f"  {'quantity':<34}{'(2R)':>12}{'(2S)':>12}  unit")
print("=" * 84)
for key, label, unit, fmt in (
        ("ca_rmsd_A", "C-alpha RMSD", "A", "%.2f"),
        ("rg_A", "radius of gyration", "A", "%.2f"),
        ("ligand_rmsd_A", "ligand displacement RMSD", "A", "%.2f"),
        ("ligand_com_drift_A", "ligand COM drift", "A", "%.2f"),
        ("min_distance_A", "minimum P-L distance (heavy)", "A", "%.2f"),
        ("contacts_4p5A", "protein atoms within 4.5 A", "", "%.0f")):
    a, b = g(key)["2R"], g(key)["2S"]
    print(f"  {label:<34}{fmt % a:>12}{fmt % b:>12}  {unit}")
    add(label, round(a, 3), round(b, 3), unit)

def win_stat(tag, field, window_ns):
    """mean/sd of a per-frame series over the analysis window"""
    p = R2R if tag == "2R" else RES
    S = np.load(p / "md50_series.npz")
    t = np.asarray(S["time_ns"], float)
    x = np.asarray(S[field], float)[t >= window_ns]
    return float(x.mean()), float(x.std(ddof=1))


EQ = float(W["2S"].get("from_ns") or 20.0)
ia, sa_ = win_stat("2R", "lig_internal", EQ)
ib, sb_ = win_stat("2S", "lig_internal", EQ)
print(f"  {'ligand internal RMSD':<34}{ia:>12.2f}{ib:>12.2f}  A")
add("ligand internal RMSD", round(ia, 3), round(ib, 3), "A")

for key, label, fmt in (("rmsf_A", "C-alpha RMSF mean", "%.2f"),):
    a = (W["2R"].get(key) or M["2R"].get(key) or {}).get("mean")
    b = (W["2S"].get(key) or M["2S"].get(key) or {}).get("mean")
    print(f"  {label:<34}{fmt % a:>12}{fmt % b:>12}  A")
    add(label, round(a, 3), round(b, 3), "A")

for key, label, fmt in (("Q", "native contact fraction Q", "%.3f"),):
    a = N["2R"].get("q", {}).get("mean")
    b = N["2S"].get("q", {}).get("mean")
    print(f"  {label:<34}{fmt % a:>12}{fmt % b:>12}")
    add(label, round(a, 3), round(b, 3))

ha = W["2R"].get("pl_hbonds", {})
hb = W["2S"].get("pl_hbonds", {})
print(f"  {'P-L H-bonds per frame':<34}{ha.get('mean', 0):>12.2f}"
      f"{hb.get('mean', 0):>12.2f}")
add("protein-ligand H-bonds per frame", round(ha.get("mean", 0), 2),
    round(hb.get("mean", 0), 2))
fa = 100 * ha.get("fraction_with_any", 0)
fb = 100 * hb.get("fraction_with_any", 0)
print(f"  {'frames with ' + GE + '1 H-bond (%)':<34}{fa:>12.0f}{fb:>12.0f}")
add("frames with a protein-ligand H-bond (%)", round(fa, 0), round(fb, 0), "%")

for key, label, fmt, unit in (
        ("Temperature", "temperature", "%.2f", "K"),
        ("Density_g_per_cm3", "density", "%.4f", "g/cm3")):
    a = E["2R"].get(key, {}).get("mean")
    b = E["2S"].get(key, {}).get("mean")
    print(f"  {label:<34}{fmt % a:>12}{fmt % b:>12}  {unit}")
    add(label, round(a, 4), round(b, 4), unit)

a = E["2R"].get("Potential", {}).get("drift_per_ns")
b = E["2S"].get("Potential", {}).get("drift_per_ns")
print(f"  {'potential-energy drift':<34}{a:>12.2f}{b:>12.2f}  kJ/mol/ns")
add("potential-energy drift", round(a, 2), round(b, 2), "kJ/mol/ns")

sa_ = (N["2R"].get("sasa_nm2") or {})
sb_ = (N["2S"].get("sasa_nm2") or {})
print(f"  {'SASA (protein)':<34}{sa_.get('mean', float('nan')):>12.1f}"
      f"{sb_.get('mean', float('nan')):>12.1f}  nm2")
add("SASA (protein)", round(sa_.get("mean", float("nan")), 1),
    round(sb_.get("mean", float("nan")), 1), "nm2",
    f"SD {sa_.get('sd', float('nan')):.1f} / {sb_.get('sd', float('nan')):.1f}")

a = MM["2R"].get("e_mm_kJ", {}).get("mean")
b = MM["2S"].get("e_mm_kJ", {}).get("mean")
sa = MM["2R"].get("e_mm_kJ", {}).get("sd")
sb = MM["2S"].get("e_mm_kJ", {}).get("sd")
print(f"  {'delta-E_MM (kJ/mol)':<34}{a:>12.1f}{b:>12.1f}")
add("delta-E_MM", round(a, 1), round(b, 1), "kJ/mol",
    f"SD {sa:.1f} / {sb:.1f}")

hdr = (f"| Quantity | (2R) run | (2S) run | Unit | Note |")
lines = [f"# (2R) versus (2S) folate in the STAT3 SH2 domain ({EQ:.0f}"
         f"{ENDASH}{W['2S'].get('to_ns', 50):.0f} ns)",
         "",
         "Both runs used byte-identical topology (`folic.itp`, `posre.itp`), "
         "identical mdp files and the same 50 ns protocol; the only difference "
         "is the configuration of the glutamate alpha carbon, which moves 11 of "
         "the ligand's 51 atoms.", "",
         hdr, "|" + "---|" * 5]
for r in rows:
    lines.append(f"| {r['quantity']} | {r['run_2R']} | {r['run_2S']} | "
                 f"{r['unit']} | {r['note']} |")

lines += ["", "## Per-residue decomposition", "",
          "| Residue | dE_MM (2R) | dE_MM (2S) | change |", "|---|---|---|---|"]
pa = {r["residue"]: r["E_MM_kJ"] for r in MM["2R"].get("per_residue", [])}
pb = {r["residue"]: r["E_MM_kJ"] for r in MM["2S"].get("per_residue", [])}
allr = sorted(set(pa) | set(pb), key=lambda k: min(pa.get(k, 0), pb.get(k, 0)))
for k in allr[:16]:
    x, y = pa.get(k), pb.get(k)
    ch = "" if (x is None or y is None) else f"{y - x:+.1f}"
    lines.append(f"| {k} | {'' if x is None else x} | "
                 f"{'' if y is None else y} | {ch} |")

lines += ["", "## Hydrogen-bond hotspots", "",
          "| Run | frames with a P-L H-bond at that residue |", "|---|---|"]
for tag in ("2R", "2S"):
    top = (M[tag].get("pl_hbonds") or {}).get("top_residues", [])[:8]
    lines.append(f"| ({tag}) | " + ", ".join(f"{r} {c}" for r, c in top) + " |")
lines.append("")
(RES / "md50_enantiomer_comparison.md").write_text("\n".join(lines),
                                                   encoding="utf-8")
with open(RES / "md50_enantiomer_comparison.csv", "w", encoding="utf-8",
          newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["quantity", "run_2R", "run_2S", "unit",
                                       "note"])
    w.writeheader()
    w.writerows(rows)
print(f"\nwrote {RES / 'md50_enantiomer_comparison.md'}")

# ------------------------------------------------------------------ figure
fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.2))
cA, cB = C["red"], C["blue"]


def q(d, k):
    return W[d].get(k) or M[d].get(k) or {}


def shade(ax, t):
    ax.axvspan(t[0], EQ, color=C["shade"], zorder=0, lw=0)
    ax.axvline(EQ, color=C["grey"], lw=0.6, ls=(0, (4, 2)), zorder=1)


SA = np.load(R2R / "md50_series.npz")
SB = np.load(RES / "md50_series.npz")

ax = axes[0, 0]
shade(ax, SB["time_ns"])
ax.plot(SA["time_ns"], SA["lig_rmsd"], color=cA, lw=0.5, alpha=0.85,
        label="(2R)")
ax.plot(SB["time_ns"], SB["lig_rmsd"], color=cB, lw=0.5, alpha=0.85,
        label="(2S)")
ax.set_xlim(0, SB["time_ns"][-1])
ax.legend(loc="upper left")
ax.set_xlabel("Time (ns)")
ax.set_ylabel(f"Ligand displacement RMSD ({ANG})")
ax.text(0.015, 0.975, "A", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))

ax = axes[0, 1]
shade(ax, SB["time_ns"])
ax.plot(SA["time_ns"], SA["ncont"], color=cA, lw=0.4, alpha=0.7,
        label="(2R)")
ax.plot(SB["time_ns"], SB["ncont"], color=cB, lw=0.4, alpha=0.7,
        label="(2S)")
ax.set_xlim(0, SB["time_ns"][-1])
ax.legend(loc="lower left")
ax.set_xlabel("Time (ns)")
ax.set_ylabel(f"Protein atoms within 4.5 {ANG}")
ax.text(0.015, 0.975, "B", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))

ax = axes[1, 0]
# per-residue contact occupancy for the shared residue list
la = list(SB.get("res_labels", []))
fa = np.asarray(W["2R"].get("residue_contact_freq_pct", []))
fb = np.asarray(W["2S"].get("residue_contact_freq_pct", []))
if len(fa) == len(fb) and len(fa):
    x = np.arange(len(fa))
    ax.plot(x, fa, color=cA, lw=0.8, label="(2R)")
    ax.plot(x, fb, color=cB, lw=0.8, label="(2S)")
    ax.set_xlim(0, len(fa) - 1)
    ax.set_ylim(0, 105)
    ax.set_xticks(np.arange(0, len(fa), 20))
    ax.legend(loc="lower right")
ax.set_xlabel("Residue index (STAT3 580" + ENDASH + "688)")
ax.set_ylabel("Contact occupancy (%)")
ax.text(0.015, 0.975, "C", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))

ax = axes[1, 1]
lab = [r["residue"] for r in MM["2S"].get("per_residue", [])[:12]]
pa_l = {r["residue"]: r["E_MM_kJ"] for r in MM["2R"].get("per_residue", [])}
pb_l = {r["residue"]: r["E_MM_kJ"] for r in MM["2S"].get("per_residue", [])}
y = np.arange(len(lab))[::-1]
ax.barh(y + 0.19, [pa_l.get(k, 0) for k in lab], height=0.36, color=cA,
        alpha=0.9, label="(2R)")
ax.barh(y - 0.19, [pb_l.get(k, 0) for k in lab], height=0.36, color=cB,
        alpha=0.9, label="(2S)")
ax.set_yticks(y)
ax.set_yticklabels(lab, fontsize=7)
ax.axvline(0, color="k", lw=0.6)
ax.set_xlabel(f"$\\Delta E_{{MM}}$ per residue (kJ mol$^{{-1}}$)")
ax.legend(loc="lower left")
ax.text(0.015, 0.975, "D", transform=ax.transAxes, ha="left", va="top",
        fontsize=10.5, fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=1.2))
fig.tight_layout()
fig.savefig(FIG / "fig7_enantiomer_comparison.png")
fig.savefig(FIG / "fig7_enantiomer_comparison.pdf")
plt.close(fig)
print(f"wrote {FIG / 'fig7_enantiomer_comparison.png'}")
