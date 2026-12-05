"""Self-contained reproduction and verification entry point for Wave 25 Lane A2b."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce/verify Wave 25 Lane A2b.")
    parser.add_argument("--rerun", action="store_true", help="Re-run full M1-M4 sweep and regenerate figures.")
    args = parser.parse_args()

    env = dict(
        os.environ,
        OMP_NUM_THREADS="2",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        ELAN_OFFLINE="1",
        PYTHONDONTWRITEBYTECODE="1",
    )

    if args.rerun:
        for script in ("run_a2b_sweep.py", "figures.py"):
            proc = subprocess.run([sys.executable, "-B", str(ROOT / script)], env=env, check=False)
            if proc.returncode != 0:
                return int(proc.returncode)

    proc = subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v", str(ROOT)],
        env=env,
        check=False,
    )
    return int(proc.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
