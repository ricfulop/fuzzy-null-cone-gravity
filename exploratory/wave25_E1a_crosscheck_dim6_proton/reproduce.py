#!/usr/bin/env python3
"""Entry point for the Lane E1a cross-check: regenerate, validate the handoff, run the tests.

Every step runs in this folder with -B, so no bytecode or pytest cache is written.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = (
    [sys.executable, "-B", "verify_dim6_corridor.py"],
    [sys.executable, "-B", "handoff_check.py"],
    [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
     "test_verify_dim6.py", "test_handoff_tamper.py"],
)


def main():
    for cmd in STEPS:
        print("+ " + " ".join(cmd), flush=True)
        completed = subprocess.run(cmd, cwd=str(HERE), check=False)
        if completed.returncode != 0:
            return completed.returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())
