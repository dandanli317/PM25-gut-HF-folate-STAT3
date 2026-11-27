#!/usr/bin/env python -X utf8
# -*- coding: utf-8 -*-
"""
launch_detached.py — start the MD re-run so that it survives this session.

Why not a pipe
--------------
The first attempt used RedirectStandardOutput/Error and pump tasks.  The parent
exited before the pumps attached, the pipe broke, and the child died on its first
write (EPIPE).  Nothing was logged at all.

What this does instead
----------------------
Opens the two log files and hands the *file handles* to the child as its stdout
and stderr, so no pipe exists between the launcher and the child.  The child is
started with DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP, giving it its own
process group with no console, independent of this session.

The child's own prints are flushed per write, so the log stays current.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "audit" / "scripts" / "md_rerun_fixed_v2.py"
LOGS = ROOT / "audit" / "logs"
RUN = ROOT / "audit" / "md_run_fixed"
LOGS.mkdir(parents=True, exist_ok=True)
RUN.mkdir(parents=True, exist_ok=True)

NS = sys.argv[1] if len(sys.argv) > 1 else "5"
SEG = sys.argv[2] if len(sys.argv) > 2 else "250000"

out_path = LOGS / "md_rerun.out.log"
err_path = LOGS / "md_rerun.err.log"
pid_path = RUN / "md_rerun.pid"

DETACHED_PROCESS = 0x00000008
CREATE_NEW_PROCESS_GROUP = 0x00000200
CREATE_NO_WINDOW = 0x08000000

print(f"launcher: python {sys.version.split()[0]}")
print(f"script  : {SCRIPT}")
print(f"stdout  : {out_path}")
print(f"stderr  : {err_path}")

if not SCRIPT.exists():
    raise SystemExit(f"script not found: {SCRIPT}")

# open the log files and pass the handles -- no pipe is created
out_fh = open(out_path, "ab", buffering=0)
err_fh = open(err_path, "ab", buffering=0)

env = dict(os.environ)
env["PYTHONUNBUFFERED"] = "1"          # never sit on the log
env["PYTHONIOENCODING"] = "utf-8"

proc = subprocess.Popen(
    [sys.executable, str(SCRIPT), "--ns", str(NS), "--segment-steps", str(SEG)],
    cwd=str(ROOT),
    stdout=out_fh,
    stderr=err_fh,
    stdin=subprocess.DEVNULL,
    env=env,
    creationflags=DETACHED_PROCESS | CREATE_NEW_PROCESS_GROUP | CREATE_NO_WINDOW,
    close_fds=True,
)
out_fh.close()
err_fh.close()

pid_path.write_text(str(proc.pid), encoding="ascii")
print(f"\nstarted detached MD re-run")
print(f"  PID     : {proc.pid}")
print(f"  pidfile : {pid_path}")

# confirm it is still alive a moment later
time.sleep(10)
alive = proc.poll() is None
print(f"  alive after 10 s: {alive}")
if not alive:
    print(f"  exit code: {proc.returncode}")
    print("  --- stderr ---")
    print(err_path.read_text(encoding="utf-8", errors="replace")[-2000:])
    raise SystemExit(1)

print("\nwatch progress with:")
print(f'  Get-Content "{out_path}" -Tail 20 -Wait')
print("\nto stop it:")
print(f'  Stop-Process -Id {proc.pid}')
