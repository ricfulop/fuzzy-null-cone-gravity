"""End-to-end deterministic reproduction entry point for Wave 25 Lane A2c.

Runs:
  1. run_a2c_sweep.py (either --full recomputing M2+M3 in 80-bit Arb, or default fast
     verification reusing cached 80-bit Arb M2+M3 certificates while freshly compiling
     Lean 4.36.0 M1 + 6 mutations and freshly recomputing M4 dual-method moments)
  2. figures.py (300-dpi PNG + Arial-only PDF regeneration)
  3. pytest -p no:cacheprovider -W error -v (full gate, tamper, mutation, font, and hygiene suite)

Zero tracked runs, $0 remote spend, zero __pycache__ residue.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _run(cmd: list[str]) -> None:
    print("+", " ".join(cmd), flush=True)
    proc = subprocess.run(cmd, check=False)
    if proc.returncode != 0:
        raise SystemExit(proc.returncode)


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Wave 25 Lane A2c results, figures, and tests.")
    parser.add_argument(
        "--full",
        action="store_true",
        help="Re-run full 80-bit Arb M2 (~7s) and M3 (~130s) certifications from scratch.",
    )
    args = parser.parse_args()

    sweep_cmd = [sys.executable, "-B", str(ROOT / "run_a2c_sweep.py")]
    if not args.full:
        sweep_cmd.append("--assemble-only")
    _run(sweep_cmd)
    _run([sys.executable, "-B", str(ROOT / "figures.py")])
    _run([
        sys.executable, "-B", "-m", "pytest",
        "-p", "no:cacheprovider", "-W", "error", "-v",
        str(ROOT),
    ])

    for d in ROOT.rglob("__pycache__"):
        shutil.rmtree(d, ignore_errors=True)
    print("Wave 25 Lane A2c reproduction PASSED.", flush=True)


if __name__ == "__main__":
    main()
