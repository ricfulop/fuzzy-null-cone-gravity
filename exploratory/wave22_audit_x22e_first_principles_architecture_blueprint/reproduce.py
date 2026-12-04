"""Rebuild every audit X22E output from this folder.

    python3 reproduce.py          # tables, rescoring, Lean check, handoff (about 10 s)
    python3 reproduce.py --rge    # also the RGE spot-check (about 4 CPU-minutes, 2 threads)
"""
import os
import subprocess
import sys
from pathlib import Path

FOLDER = Path(__file__).resolve().parent
ENV = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
           TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")


def run(script):
    subprocess.run([sys.executable, str(FOLDER / script)], check=True, env=ENV, cwd=FOLDER)


if __name__ == "__main__":
    if "--rge" in sys.argv:
        run("rge/rge_spotcheck.py")
    for script in ("audit_tables.py", "rescore.py", "verify_lean.py", "build_handoff.py"):
        run(script)
