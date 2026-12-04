"""Reproduce every number in this audit.

Usage (from this folder):
  python3 -B reproduce.py                       # geometry, charges, Ext, LVS, Lean, handoff
  python3 -B reproduce.py --gv PATH             # also the dP6 solver control with the GV file
  python3 -B reproduce.py --fetch NEW_DIR       # download the arXiv sources (sha256-checked), then solver
  python3 -B reproduce.py --rerun-23c           # also rerun 23C's suite at its pinned commit (~2 min)

Each stage checks the 1-minute load average first (back off above 16) and runs with the
thread caps of the brief. Total CPU without --rerun-23c is about 2 core-minutes.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def run(args):
    if os.getloadavg()[0] > 16:
        raise RuntimeError("1-minute load above 16; retry later")
    print("==", " ".join(args), flush=True)
    subprocess.run([sys.executable, "-B"] + args, cwd=HERE, env={**os.environ, **ENV}, check=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--gv", help="path to anc/nrcExample1_ord10.dat of arXiv:1312.0014v2")
    ap.add_argument("--fetch", help="new directory for the sha256-checked arXiv downloads")
    ap.add_argument("--rerun-23c", action="store_true")
    a = ap.parse_args(argv)
    for script in ("geometry_audit.py", "charges_audit.py", "e3_ext_audit.py", "lvs_checks.py"):
        run([script])
    gv = a.gv
    if a.fetch:
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "fetch_sources.py"), a.fetch], check=True)
        gv = str(Path(a.fetch) / "1312.0014v2" / "anc" / "nrcExample1_ord10.dat")
    if gv:
        run(["solver_control.py", "--gv", gv])
    else:
        print("== solver_control.py skipped (needs --gv or --fetch); outputs/solver_control.json kept")
    if a.rerun_23c:
        run(["rerun_23c.py"])
    run(["check_lean.py"])
    run(["make_handoff.py"])


if __name__ == "__main__":
    main()
