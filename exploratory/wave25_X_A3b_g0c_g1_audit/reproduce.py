"""Deterministic reproduction entry point for X-A3b-G0cG1."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify byte-identical artifacts without modifying files")
    parser.add_argument("--fast", action="store_true", help="Skip repeating 8 Lean mutation builds (still compiles base Lean live)")
    args = parser.parse_args()

    cmd = [sys.executable, "-B", str(HERE / "run_audit.py")]
    if args.fast:
        cmd.append("--fast")
    if args.check:
        cmd.append("--check")
    subprocess.run(cmd, check=True)


if __name__ == "__main__":
    main()
