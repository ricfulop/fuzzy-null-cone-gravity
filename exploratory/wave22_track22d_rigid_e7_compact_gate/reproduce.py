"""Reproduce Track 22D from this folder (local CPU only).

    python3 -I -B reproduce.py           # light stages: mu, Lean generation, verdicts, tests
    python3 -I -B reproduce.py --full    # every stage, including the Singular charts (hours)

Stages and environments (thread caps OMP/OPENBLAS/MKL = 2, TORCH = 4, ELAN_OFFLINE = 1):
  task1_lin.py, task1_sing.py    Task 1 (passagemath-singular 10.8.15)       minutes
  task2_smooth.py                Task 2 J1 + J2/J3 charts, pool of 2       about 1 hour (3350 CPU s)
  task2_j2e_control.py           non-vacuity control of the J2E charts      minutes
  task3_run.py                   Task 3 (python-flint for the HNF)          about 1 minute
  c09.py                         C09 mod-2 reduction (python-flint)         about 1 minute
  c09_scan.py                    C09 box search (numpy)                     seconds
  task45.py L1+                  Tasks 4-5, G003 (python-flint)             seconds
  mu.py                          Task 5 mu bracket (pure Python)            about 16 minutes (983 CPU s)
  leangen.py; lean Track22D.lean Lean certificates                           seconds
  task6.py                       verdicts.json, handoff_22d.json            seconds
  pytest                         test_gate.py, test_track22d.py             about 1 minute
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
UV = ["uv", "run", "--isolated", "--no-project"]
SING = UV + ["--with", "passagemath-singular==10.8.15", "--with", "python-flint", "python", "-I", "-B"]
FLINT = UV + ["--with", "python-flint", "python", "-I", "-B"]
PY = [sys.executable, "-I", "-B"]
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"

NUMPY = UV + ["--with", "numpy", "python", "-I", "-B"]
FULL = [SING + ["task1_lin.py"], SING + ["task1_sing.py"], SING + ["task2_smooth.py"],
        SING + ["task2_j2e_control.py"], FLINT + ["task3_run.py"], FLINT + ["c09.py"],
        NUMPY + ["c09_scan.py"], FLINT + ["task45.py", "L1+"]]
LIGHT = [PY + ["mu.py"], PY + ["leangen.py"], [LEAN, "lean/Track22D.lean"], PY + ["task6.py"],
         PY + ["-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", "test_gate.py", "test_track22d.py"]]


def main():
    stages = (FULL if "--full" in sys.argv else []) + LIGHT
    for cmd in stages:
        print("::", " ".join(cmd), flush=True)
        r = subprocess.run(cmd, cwd=HERE, env=ENV)
        if r.returncode:
            print("stage failed with exit", r.returncode)
            return r.returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())
