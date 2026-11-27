#!/usr/bin/env python -X utf8
"""review_fix_03_table4.py -- rebuild Table 4 with per-row donor assignment.

The shipped Table 4 splits rows into two blocks headed "ligand donates" and
"protein donates", but individual rows contradict their block header:

  (2S) block, header "ligand donates"
      Val619 backbone N ... O6   is a PROTEIN-donating bond (2.6%)
  (2R) block, header "protein donates"
      Gly618 backbone N ... N7   is LIGAND-donating (6.5%)
      Glu616 backbone O ... N7   is LIGAND-donating (6.2%)
      Ser611 backbone O ... N7   is LIGAND-donating (5.5%)

Direction is a per-row property, so this script emits one table per run with an
explicit Donor column and never infers direction from a block header.

It also answers the question the block headers were standing in for: is the
polar network actually inverted?  It does so by summing occupancy by donor
class per run, which is the only honest way to test that claim from these
lists.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "audit" / "results"
FILES = {"2S": RES / "md50_hbond_identity.md", "2R": RES / "md50_hbond_identity2R.md"}
OUT = ROOT / "audit" / "results" / "review_fix_table4.md"


def parse(path: Path) -> list[dict]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 11 or not cells[0].isdigit():
            continue
        rows.append({
            "n": int(cells[0]), "protein": cells[1], "atom": cells[2],
            "donor": cells[3], "ligand_atom": cells[4], "cls": cells[5],
            "frames": int(cells[6]), "pct": float(cells[7]),
            "dA": cells[8], "hA": cells[9], "ang": cells[10],
        })
    return rows


def direction_share(rows: list[dict]) -> dict:
    tot = sum(r["pct"] for r in rows)
    lig = sum(r["pct"] for r in rows if r["donor"] == "ligand donates")
    pro = sum(r["pct"] for r in rows if r["donor"] == "protein donates")
    return {"total_pct": tot, "ligand_pct": lig, "protein_pct": pro,
            "ligand_share": (lig / tot if tot else 0.0),
            "protein_share": (pro / tot if tot else 0.0),
            "n_rows": len(rows),
            "n_lig": sum(1 for r in rows if r["donor"] == "ligand donates"),
            "n_pro": sum(1 for r in rows if r["donor"] == "protein donates")}


def main() -> None:
    data = {k: parse(p) for k, p in FILES.items()}
    shares = {k: direction_share(v) for k, v in data.items()}

    lines = []
    for run in ("2S", "2R"):
        rows = sorted(data[run], key=lambda r: -r["pct"])
        head = "natural (2S)" if run == "2S" else "non-natural (2R)"
        lines.append(f"**({run}) {head}**")
        lines.append("")
        lines.append("| Protein atom | Ligand atom | Donor | Class | Frames | % | D–A (Å) | H–A (Å) | D–H–A (°) |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for r in rows:
            donor = "ligand" if r["donor"] == "ligand donates" else "protein"
            lines.append(
                f"| {r['protein']} {r['atom']} | {r['ligand_atom']} | **{donor}** | "
                f"{r['cls']} | {r['frames']} | {r['pct']:.1f} | {r['dA']} | "
                f"{r['hA']} | {r['ang']} |")
        s = shares[run]
        lines.append("")
        lines.append(
            f"Direction composition of this run: {s['n_lig']} ligand-donating pairs "
            f"({s['ligand_pct']:.1f} percentage points of occupancy, "
            f"{100*s['ligand_share']:.1f}%) and {s['n_pro']} protein-donating pairs "
            f"({s['protein_pct']:.1f} points, {100*s['protein_share']:.1f}%).")
        lines.append("")

    verdict = []
    a, b = shares["2S"], shares["2R"]
    if a["ligand_share"] > 0.5 and b["protein_share"] > 0.5:
        verdict.append("The direction inversion IS supported: occupancy-weighted, "
                       "(2S) is ligand-donating and (2R) is protein-donating.")
    elif a["ligand_share"] > 0.5 and b["ligand_share"] > 0.5:
        verdict.append("The direction inversion is NOT supported: both runs are "
                       "predominantly ligand-donating. The dominant pair changes, "
                       "the direction does not.")
    else:
        verdict.append("The direction inversion is only PARTIALLY supported; see shares.")

    OUT.write_text("\n".join(lines + ["---", ""] + verdict) + "\n", encoding="utf-8")

    print("rows parsed:", {k: len(v) for k, v in data.items()})
    for run in ("2S", "2R"):
        s = shares[run]
        print(f"\n({run}) {s['n_rows']} pairs listed; {s['n_lig']} ligand-donating "
              f"({s['ligand_pct']:.1f} pts), {s['n_pro']} protein-donating "
              f"({s['protein_pct']:.1f} pts)")
        print(f"     occupancy share: ligand {100*s['ligand_share']:.1f}% | "
              f"protein {100*s['protein_share']:.1f}%")
    print("\n" + "\n".join(verdict))
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
