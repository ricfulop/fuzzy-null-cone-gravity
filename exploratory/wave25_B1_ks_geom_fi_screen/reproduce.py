"""Reproduce and verify Wave 25 Lane B1 outputs cleanly."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Wave 25 Lane B1 results.")
    parser.add_argument("--run-catalog", action="store_true", help="Re-run the full KS catalog pipeline.")
    args = parser.parse_args()

    if args.run_catalog or not (HERE / "results.json").exists():
        subprocess.run([sys.executable, "-B", str(HERE / "run_b1_catalog.py")], check=True)

    subprocess.run(
        [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
        cwd=str(HERE),
        check=True,
    )


if __name__ == "__main__":
    main()
