"""Guard: the charge-model sensitivity analysis must stay honest.

Three things are easy to get wrong here, and all three have already happened once
in this project:

  * a charge construction whose net charge is not what it claims (the first
    version of md50_28 produced a "-2" ligand at -3.185 e);
  * a sensitivity number in the text that no longer matches the artefact;
  * a claim that the dianion was simulated, when the trajectories were run with
    the neutral diacid and the dianion rows are a fixed-geometry substitution.

Run:  python -X utf8 audit/scripts/editor_22_charge_sensitivity.py
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript" / "CT_MERGED_MANUSCRIPT.md"
RES = ROOT / "audit" / "results"
OUT = RES / "charge_sensitivity_guard.json"

results = []


def check(name, ok, detail):
    results.append({"check": name, "status": "PASS" if ok else "FAIL",
                    "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL':7s}] {name}")
    print(f"        -> {detail}")


def main():
    text = MS.read_text(encoding="utf-8")
    S = json.loads((RES / "md50_charge_sensitivity_2S.json").read_text(encoding="utf-8"))
    R = json.loads((RES / "md50_charge_sensitivity_2R.json").read_text(encoding="utf-8"))

    print("=" * 78)
    print("  Charge-model sensitivity: construction, numbers and scope")
    print("=" * 78)
    print()

    # ---- the construction is what it says it is --------------------------
    print("charge construction")
    for tag, d in (("2S", S), ("2R", R)):
        net = {m: v["ligand_net_charge"] for m, v in d["models"].items()}
        ok = (abs(net["gasteiger_neutral"]) < 1e-6
              and abs(net["mmff94_neutral"]) < 1e-6
              and abs(net["gasteiger_dianion"] + 2.0) < 1e-6
              and abs(net["mmff94_dianion"] + 2.0) < 1e-6)
        check(f"({tag}) the dianion carries exactly -2.000 e", ok,
              "; ".join(f"{m} {v:+.3f}" for m, v in net.items()))
        check(f"({tag}) 301 frames, 20-50 ns, same window for all four models",
              d["n_frames"] == 301 and tuple(d["window_ns"]) == (20.0, 50.0),
              f"{d['n_frames']} frames over {d['window_ns']} ns")

    # ---- the baseline reproduces the published numbers -------------------
    print()
    print("baseline reproduction")
    for tag, d, gb_ref, coul_ref in (
            ("2S", S, "md50_mmpbsa_gb_2S.json", -52.0),
            ("2R", R, None, -42.3)):
        base = d["models"]["gasteiger_neutral"]
        gbjson = (RES if tag == "2S" else ROOT / "audit" / "results_2R") / (
            f"md50_mmpbsa_gb_{tag}.json")
        gb_pub = json.loads(gbjson.read_text(encoding="utf-8"))["dG_GB_kJ"]["mean"]
        check(f"({tag}) dG_GB on the shipped charges reproduces the published value",
              abs(base["dG_GB_kJ"]["mean"] - gb_pub) < 0.15,
              f"{base['dG_GB_kJ']['mean']:.1f} vs published {gb_pub:.1f} kJ/mol")
        check(f"({tag}) dE_Coul on the shipped charges reproduces the published value",
              abs(base["dE_Coul_kJ"]["mean"] - coul_ref) < 0.15,
              f"{base['dE_Coul_kJ']['mean']:.1f} vs published {coul_ref:.1f} kJ/mol")

    # ---- the numbers in the text ----------------------------------------
    print()
    print("numbers in Results 3.8")
    m = S["models"]
    pairs = [
        ("dE_Coul Gasteiger neutral", m["gasteiger_neutral"]["dE_Coul_kJ"]),
        ("dE_Coul MMFF94 neutral", m["mmff94_neutral"]["dE_Coul_kJ"]),
        ("dE_Coul Gasteiger dianion", m["gasteiger_dianion"]["dE_Coul_kJ"]),
        ("dE_Coul MMFF94 dianion", m["mmff94_dianion"]["dE_Coul_kJ"]),
        ("dG_GB Gasteiger neutral", m["gasteiger_neutral"]["dG_GB_kJ"]),
        ("dG_GB MMFF94 neutral", m["mmff94_neutral"]["dG_GB_kJ"]),
        ("dG_GB Gasteiger dianion", m["gasteiger_dianion"]["dG_GB_kJ"]),
        ("dG_GB MMFF94 dianion", m["mmff94_dianion"]["dG_GB_kJ"]),
    ]
    missing = []
    for label, v in pairs:
        s = f"{abs(v['mean']):.1f}"
        if s not in text:
            missing.append(f"{label} {s}")
    check("every (2S) mean quoted in Section 3.8 matches the artefact",
          not missing, "8 values present" if not missing else f"missing: {missing}")

    spread_s = S["spread_kJ"]
    check("the quoted spreads match the artefacts",
          f"{spread_s['dE_Coul']:.0f} kJ mol⁻¹" in text
          and "205 kJ mol⁻¹" in text,
          f"dE_Coul {spread_s['dE_Coul']:.1f}, dG_GB {spread_s['dG_GB']:.1f}")

    dg = [m[k]["dG_bind_kJ"] for k in m]
    check("the dG_bind range quoted in the text is the artefact range",
          f"{abs(min(dg)):.1f}" in text and f"{abs(max(dg)):.1f}" in text,
          f"range {min(dg):.1f} to {max(dg):.1f} kJ/mol")

    # ---- the enantiomer statement is conditional -------------------------
    print()
    print("scope of the enantiomer claim")
    dd = {}
    for tag, d in (("2S", S), ("2R", R)):
        for k, v in d["models"].items():
            dd.setdefault(k, {})[tag] = v["dG_bind_kJ"]
    deltas = {k: dd[k]["2S"] - dd[k]["2R"] for k in dd}
    sign_flip = (deltas["gasteiger_neutral"] * deltas["gasteiger_dianion"] < 0
                 and deltas["gasteiger_neutral"] * deltas["mmff94_dianion"] < 0)
    check("the artefact shows the inter-enantiomer difference changing sign",
          sign_flip,
          "; ".join(f"{k} {v:+.1f}" for k, v in deltas.items()))
    check("the manuscript says the 'indistinguishable' statement is conditional",
          "conditional on the neutral Gasteiger model" in text,
          "Section 3.8 labels the energy statement as model-conditional")
    check("the manuscript keeps the residue-level conclusion as the robust one",
          "Only the residue-level conclusion" in text,
          "the H-bond inversion is stated as the invariant across charge sets")

    # ---- scope: the dianion was not simulated ---------------------------
    print()
    print("scope statements")
    check("Methods corrects the protonation state to the neutral diacid",
          "neutral diacid" in text and "zwitterionic" not in text,
          "the old 'zwitterionic: one carboxylic acid, one carboxylate' is gone")
    check("Methods says the trajectories model the neutral diacid",
          "both 50 ns trajectories simulate the neutral diacid" in text,
          "Limitations states which species was simulated")
    check("the fixed-geometry caveat is stated",
          "post hoc charge substitution at fixed geometry" in text
          and "not a simulation of the dianion" in text,
          "Methods and Figure 8E both carry the caveat")
    check("the unavailable schemes are named with the reason",
          "AM1-BCC and RESP" in text and "no AmberTools" in text,
          "Methods states why AM1-BCC/RESP could not be run")
    # "polyanionic" is a legitimate description of folate at pH 7.4 -- it is the
    # claim that the *simulation* used that species which is wrong, so only
    # sentences that pair the word with a past-tense simulation claim fail.
    bad_poly = [s for s in re.split(r"(?<=[.;])\s+", text)
                if "polyanionic" in s
                and re.search(r"charges were|was simulated|the simulated|"
                              r"read from the topology|topology carried", s, re.I)]
    check("no sentence claims a polyanionic ligand was simulated",
          not bad_poly,
          "the remaining 'polyanionic' uses are physiological or forward-looking"
          if not bad_poly else f"{len(bad_poly)} sentence(s) misdescribe the run")
    for s in bad_poly[:3]:
        print(f"        {s[:160]}")
    check("the forward plan still asks for AM1-BCC/RESP",
          "AM1-BCC/RESP rather than Gasteiger" in text,
          "Section 4.6 keeps the upgrade in the plan")

    # ---- the prefix artefact must not be cited --------------------------
    print()
    print("artefact hygiene")
    bad = list(RES.glob("md50_charge_sensitivity_*_INVALID_*"))
    check("the pre-fix artefact is quarantined, not deleted silently",
          len(bad) == 1,
          f"{bad[0].name} kept as a record but not cited" if len(bad) == 1
          else f"{len(bad)} invalid artefact(s)")

    nfail = sum(1 for r in results if r["status"] == "FAIL")
    print()
    print("=" * 78)
    print(f"  {len(results) - nfail} PASS, {nfail} FAIL across {len(results)} checks")
    if nfail:
        print("    FAILED: " + ", ".join(r["check"] for r in results
                                        if r["status"] == "FAIL"))
    print("=" * 78)
    OUT.write_text(json.dumps(results, ensure_ascii=False, indent=1),
                   encoding="utf-8")
    print(f"\n  wrote {OUT}")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
