"""Single reproducible entry point for Wave 25 Lane A2.

Usage:
  python3 -B reproduce.py           # verify gate, Lean, existing results/figures/tests
  python3 -B reproduce.py --measure # re-run full M1-M4 sweep, regenerate figures, run tests
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce Wave 25 Lane A2 deliverables.")
    parser.add_argument(
        "--measure",
        action="store_true",
        help="Re-run the full M1-M4 numerical sweep and regenerate figures.",
    )
    args = parser.parse_args()

    env = dict(
        os.environ,
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        TORCH_NUM_THREADS="4",
        ELAN_OFFLINE="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    if args.measure or not (ROOT / "results.json").exists():
        from figures import generate_all_figures
        from run_a2_sweep import run_all

        res = run_all()
        generate_all_figures(res)

    cmd = [
        sys.executable,
        "-B",
        "-m",
        "pytest",
        "-p",
        "no:cacheprovider",
        "-W",
        "error",
        "-v",
        str(ROOT),
    ]
    proc = subprocess.run(cmd, env=env, check=False)
    return int(proc.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
