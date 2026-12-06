"""Rebuild every audit output, one job at a time, from the pinned public downloads.

Usage (from this folder):
    export X24K_CACHE=<directory holding the pinned downloads, see sources.tsv>
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
    ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py

The cache must hold the MMNS data pickle and the DKMMR arXiv source archive
with the sha256 values in sources.tsv (src_x checks them before decoding).
Each stage runs as its own process; every stage gates on the 1-minute load
average (<= 16) and appends its CPU time to outputs/compute_ledger.tsv.
Then run: python3 -B -m pytest -p no:cacheprovider -W error -v
"""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = [
    ("stencil_x.py", "probe 1: neutral ranks, h11, tadpole L"),
    ("chambers_x.py", "probe 4: P2/F0/dP1 loci in other 2-face triangulations"),
    ("x24g_cross_x.py", "probe 4: X24G zero-deficit marks re-screened with D_cf deleted"),
    ("pfv_x.py", "probe 3: PFV replays, F10, DKMMR control, brute force vs 24K"),
    ("quiver_x.py", "probe 2: FI cap lemma and per-target bounds"),
    ("rerun_x.py", "probe 5 and D11/D12/D15: 24K rerun at its commit"),
    ("lean_x.py", "Audit.lean build and mutations"),
    ("figure_x.py", "figure"),
    ("verdict_x.py", "grades, verdicts, findings.tsv, wave24_handoff.json"),
]
ENV = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
       "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}


def main():
    if not os.environ.get("X24K_CACHE"):
        sys.exit("set X24K_CACHE to the directory with the pinned downloads (sources.tsv)")
    for script, what in STAGES:
        print(f"== {script}: {what}", flush=True)
        subprocess.run([sys.executable, "-B", script], cwd=HERE, env=os.environ | ENV, check=True)


if __name__ == "__main__":
    main()
