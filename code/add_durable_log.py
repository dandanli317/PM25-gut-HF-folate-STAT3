#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
add_durable_log.py — make the rerun write its own progress log.

The harness captures a background job's stdout, but that buffer dies with the
session.  Since this run takes ~3 days, the progress record should live on disk.
This adds a tiny tee: every line still goes to stdout, and also to
audit/logs/md_progress.log with a timestamp and an immediate flush.
"""
from pathlib import Path

p = Path("audit/scripts/md_rerun_fixed_v2.py")
t = p.read_text(encoding="utf-8")

if "def _log(" in t:
    print("already patched")
    raise SystemExit(0)

anchor = "TEMPERATURE = 310.0"
inject = '''# ---------------------------------------------------------------------------
# durable progress log: stdout for the job, a file for the record
# ---------------------------------------------------------------------------
LOG_PATH = RUN / "md_progress.log"


def _log(msg: str = "") -> None:
    """Print and append to the on-disk progress log (flushed immediately)."""
    print(msg, flush=True)
    try:
        import datetime
        stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        with LOG_PATH.open("a", encoding="utf-8") as fh:
            fh.write(f"[{stamp}] {msg}\\n")
    except Exception:
        pass


TEMPERATURE = 310.0'''

assert anchor in t
t = t.replace(anchor, inject, 1)

# route the production loop's progress lines through _log as well
t = t.replace(
    '            print(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  "\n'
    '                  f"{el:7.1f}s  {done/el:,.0f} steps/s{eta}", flush=True)',
    '            _log(f"    {done:,}/{total:,} steps ({100*done/total:5.1f}%)  "\n'
    '                 f"{el:7.1f}s  {done/el:,.0f} steps/s{eta}")')

p.write_text(t, encoding="utf-8")
print("added durable progress logging -> audit/md_run_fixed/md_progress.log")
