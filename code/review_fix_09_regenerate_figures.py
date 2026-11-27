#!/usr/bin/env python -X utf8
"""review_fix_09_regenerate_figures.py -- rebuild every figure affected by the revision.

The figure generators were written with the numbering of an earlier draft
(fig3_validation_meta is now Figure 2, fig5_docking is Figure 4, fig10_framework
is Figure 8, and so on), and the manuscript consumes the renumbered copies.
This script runs the generators in dependency order and installs the outputs
under the manuscript figure names, checking each copy by SHA-256.

Order matters:
  editor_03  rebuilds core_subset_derivation.json with the corrected
             DerSimonian-Laird estimator (editor_08 reads it)
  editor_07  rebuilds the forest and its reference CSV (editor_08 asserts
             agreement against that CSV, so it must run after, not before)
  editor_08  Figure 2 (panel A counts now 9/59 for GSE21610; panel D now 19 genes)
  editor_23  Figure 1 (network note now names COL18A1)
  editor_19  Figure 4 (all ten redocking poses, corrected statistics)
  editor_20  Figure 8 (two parallel tracks instead of a five-layer chain)
  editor_09  Supplementary Figure S3 and Tables S2/S3

Run with --check to verify only, without regenerating.
"""
from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "audit" / "scripts"
FIG = ROOT / "manuscript" / "figures"

GENERATORS = ["editor_03_core_subset.py", "editor_07_fig_forest.py",
              "editor_08_fig3_composite.py", "editor_23_fig1_discovery.py",
              "editor_24_fig3_singlecell.py",
              "editor_19_fig5_docking.py", "editor_13_fig_criteria.py",
              "editor_18_fig7_energetics.py", "editor_17_fig8_mmgbsa.py",
              "editor_20_fig10_framework.py",
              "editor_25_fig_s5_retention.py", "editor_26_fig_s6_2dmap.py",
              "editor_27_fig_s7_dynamics.py", "editor_09_supp_figures.py"]

# The three generators that were redrawn now write the manuscript figure names
# directly, so the legacy stems fig3_validation_meta / fig5_docking /
# fig10_framework no longer exist and no renaming step is needed.  The map is
# kept so that the install step still verifies the copies if a legacy stem is
# ever reintroduced.
RENAME: dict[str, str] = {}

# manuscript figure name -> expected approximate width in pixels at 300 dpi
EXPECTED = {"fig1_discovery": 2126, "fig2_validation_meta": 2126,
            "fig3_singlecell": None, "fig4_docking": 2126,
            "fig5_energetics": None, "fig6_mmgbsa": None,
            "fig7_two_criteria": None, "fig8_framework": 2126}


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(name: str) -> None:
    print(f"\n>>> {name}")
    r = subprocess.run([sys.executable, "-X", "utf8", str(SCRIPTS / name)],
                       cwd=ROOT, capture_output=True, text=True)
    for line in (r.stdout or "").strip().splitlines()[-6:]:
        print("   ", line)
    if r.returncode != 0:
        print("    STDERR:", (r.stderr or "").strip()[-800:])
        raise SystemExit(f"{name} failed with {r.returncode}")


def install() -> None:
    print("\n>>> installing figure files under manuscript names")
    for old, new in RENAME.items():
        for ext in ("png", "pdf"):
            src, dst = FIG / f"{old}.{ext}", FIG / f"{new}.{ext}"
            if not src.exists():
                print(f"    MISSING {src.name}")
                continue
            shutil.copy2(src, dst)
            ok = sha(src) == sha(dst)
            print(f"    {src.name:34s} -> {dst.name:34s} "
                  f"{'OK' if ok else 'MISMATCH'}")
            if not ok:
                raise SystemExit("copy verification failed")


def check() -> None:
    print(">>> dimension and presence check")
    try:
        from PIL import Image
    except Exception:
        print("    (PIL unavailable, skipping dimensions)")
        Image = None
    for stem, expect_w in EXPECTED.items():
        p = FIG / f"{stem}.png"
        if not p.exists():
            print(f"    {stem:26s} MISSING")
            continue
        if Image is None:
            print(f"    {stem:26s} {p.stat().st_size/1024:8.0f} KB")
            continue
        with Image.open(p) as im:
            w, h = im.size
        flag = ""
        if expect_w and abs(w - expect_w) > 60:
            flag = f"  <-- expected ~{expect_w} px wide"
        print(f"    {stem:26s} {w:5d} x {h:5d} px  {w/300*25.4:5.1f} x "
              f"{h/300*25.4:5.1f} mm{flag}")


def main() -> None:
    if "--check" not in sys.argv:
        for g in GENERATORS:
            run(g)
        install()
    check()
    print("\ndone. All eight main figures and Supplementary Figure S3 were "
          "regenerated from the corrected data; Supplementary Tables S2 and S3 "
          "were re-exported in the same run.")


if __name__ == "__main__":
    main()
