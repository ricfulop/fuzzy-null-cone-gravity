#!/usr/bin/env python3
"""Entry point for the Lane E1a cross-check, revision 5.

1. Replay the committed handoff (verification.json, decisions.tsv, report.md) from the frozen gate.
   This runs before any regeneration, so the committed files are what gets checked.
2. Regenerate the outputs into a temporary folder and replay that handoff as well.
3. Run the tests with -W error and no pytest cache.
4. Check that this folder holds no __pycache__ or .pytest_cache after the run.
Every step runs with -B, so no bytecode is written in this folder. The leftover check lives
here rather than in the tests: plain pytest writes caches by design, so a test cannot tell
the run mode apart. This script is the supported path.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = [sys.executable, "-B"]
PYTEST = PY + [
    "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v",
    "test_verify_dim6.py", "test_handoff_tamper.py",
]


def _run(cmd):
    print("+ " + " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=str(HERE), check=False).returncode


def main():
    code = _run(PY + ["handoff_check.py"])
    if code:
        return code
    with tempfile.TemporaryDirectory(prefix="e1a_regen_") as scratch:
        code = _run(PY + ["verify_dim6_corridor.py", "--out", scratch])
        if code:
            return code
        code = _run(PY + ["handoff_check.py", "--dir", scratch])
        if code:
            return code
    code = _run(PYTEST)
    if code:
        return code
    return _leftover_caches()


def _leftover_caches():
    left = [name for name in ("__pycache__", ".pytest_cache") if (HERE / name).exists()]
    for name in left:
        print("LEFT BEHIND in this folder: " + name, flush=True)
    print("leftover caches: %d" % len(left), flush=True)
    return 1 if left else 0


if __name__ == "__main__":
    sys.exit(main())
