#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""prep_gromacs_10_static_check.py -- catch broken references before the package
leaves this machine.

There is no bash and no GROMACS here, so the shell scripts cannot be executed.
What can be checked statically:

  * every file a script names (mdp files, structures, tools, analysis) exists
  * every step script sources config.sh and is `set -euo pipefail`
  * every python file compiles
  * the shell scripts are LF-only (a CRLF shebang fails on Linux)
  * the mdp files contain the keywords the scripts claim they do
"""
from __future__ import annotations

import py_compile
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "gromacs_50ns"
problems: list[str] = []


def note(msg: str) -> None:
    problems.append(msg)
    print(f"  FAIL {msg}")


print("=" * 78)
print("1. referenced files exist")
print("=" * 78)
# only the explicit ../<dir>/<file> references are checkable here; bare
# basenames are either outputs of the pipeline (-po em_used.mdp) or appear in
# comments
ref = re.compile(r"\.\./(?:mdp|structures|tools|analysis)/[A-Za-z0-9_.\-/]+")
missing_total = 0
checked = 0
for sh in sorted((PKG / "scripts").glob("*.sh")):
    for ln in sh.read_text(encoding="utf-8").splitlines():
        if ln.lstrip().startswith("#"):
            continue
        for m in ref.finditer(ln):
            target = m.group(0)
            checked += 1
            p = (sh.parent / target).resolve()
            if not p.exists():
                note(f"{sh.name}: '{target}' -> {p} does not exist")
                missing_total += 1
print(f"  checked {checked} path references in "
      f"{len(list((PKG / 'scripts').glob('*.sh')))} scripts, "
      f"{missing_total} broken")

print("\n" + "=" * 78)
print("2. shell script hygiene")
print("=" * 78)
for sh in sorted((PKG / "scripts").glob("*.sh")):
    txt = sh.read_text(encoding="utf-8")
    name = sh.name
    issues = []
    if "\r\n" in txt:
        issues.append("CRLF line endings")
    if not txt.startswith("#!/usr/bin/env bash"):
        issues.append("missing bash shebang")
    if name == "config.sh":
        # sourced, never executed: it must NOT set -e (it would leak into the
        # caller's shell mid-script) and must not cd anywhere
        if "set -e" in txt:
            issues.append("config.sh should not call 'set -e'")
    else:
        if "set -euo pipefail" not in txt:
            issues.append("missing 'set -euo pipefail'")
        if "source " not in txt:
            issues.append("does not source config.sh")
        if "BASH_SOURCE" not in txt:
            issues.append("does not resolve its own directory")
    # Quote balance.  A per-line parity test is wrong, because a shell string
    # may legitimately span several lines (die "..." continued).  Instead the
    # running parity is accumulated over the whole file, skipping complete-line
    # comments and heredoc bodies, and only an ODD final parity is a real error.
    parity, in_heredoc, marker = 0, False, None
    for ln in txt.splitlines():
        s = ln.rstrip()
        if in_heredoc:
            if s.strip() == marker:
                in_heredoc, marker = False, None
            continue
        m = re.search(r"<<-?\s*'?\"?([A-Za-z_][A-Za-z0-9_]*)'?\"?", s)
        if m and not s.lstrip().startswith("#"):
            in_heredoc, marker = True, m.group(1)
            continue
        if s.lstrip().startswith("#"):
            continue
        parity += s.count('"')
    if parity % 2:
        issues.append(f"unbalanced double quotes (parity {parity})")
    if issues:
        note(f"{name}: {'; '.join(issues)}")
    else:
        print(f"  OK   {name}")
for f in (PKG / "tools").glob("*.py"):
    txt = f.read_text(encoding="utf-8")
    if "\r\n" in txt:
        note(f"{f.name}: CRLF line endings")
for f in (PKG / "analysis").glob("*.py"):
    txt = f.read_text(encoding="utf-8")
    if "\r\n" in txt:
        note(f"{f.name}: CRLF line endings")

print("\n" + "=" * 78)
print("3. python files compile")
print("=" * 78)
for f in list((PKG / "tools").glob("*.py")) + list(
        (PKG / "analysis").glob("*.py")):
    try:
        py_compile.compile(str(f), doraise=True, cfile=str(f) + ".pyc")
        print(f"  OK   {f.relative_to(PKG)}")
    except py_compile.PyCompileError as exc:
        note(f"{f.name}: {exc}")
    finally:
        Path(str(f) + ".pyc").unlink(missing_ok=True)

print("\n" + "=" * 78)
print("4. mdp keywords")
print("=" * 78)
expect = {
    "em.mdp": {"integrator": "steep", "constraints": "none"},
    "nvt.mdp": {"define": "-DPOSRES", "tcoupl": "V-rescale", "pcoupl": "no",
                "dt": "0.002", "nsteps": "50000"},
    "npt.mdp": {"define": "-DPOSRES", "pcoupl": "C-rescale",
                "pcoupltype": "isotropic", "nsteps": "50000"},
    "production.mdp": {"nsteps": "25000000", "dt": "0.002",
                       "pcoupl": "C-rescale"},
    "ions.mdp": {"integrator": "steep"},
}
for fname, wanted in expect.items():
    txt = (PKG / "mdp" / fname).read_text(encoding="utf-8")
    got = {}
    for ln in txt.splitlines():
        s = ln.split(";")[0].strip()
        if "=" in s:
            k, v = s.split("=", 1)
            got[k.strip().lower()] = v.strip()
    bad = [f"{k}={v} but file has {got.get(k)!r}"
           for k, v in wanted.items() if got.get(k) != v]
    if bad:
        note(f"{fname}: " + "; ".join(bad))
    else:
        print(f"  OK   {fname}  ({', '.join(wanted)})")
    if "define" in got and "POSRES" in got["define"] and fname in (
            "production.mdp",):
        note(f"{fname} still has position restraints defined")
    if "define" in got and "POSRES" in got["define"] and fname == "em.mdp":
        note("em.mdp should not restrain")

# 25,000,000 x 0.002 ps = 50 ns
prod = (PKG / "mdp" / "production.mdp").read_text(encoding="utf-8")
ns = 25_000_000 * 0.002 / 1000
print(f"\n  production length = {ns:.0f} ns")
if abs(ns - 50) > 0.1:
    note(f"production.mdp is {ns} ns, not 50")

print("\n" + "=" * 78)
if problems:
    print(f"{len(problems)} problem(s) found")
    raise SystemExit(1)
print("static checks passed")
