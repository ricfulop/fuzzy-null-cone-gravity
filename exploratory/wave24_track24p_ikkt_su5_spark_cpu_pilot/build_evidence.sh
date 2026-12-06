#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B -W error analysis.py
python3 -B -W error report.py
python3 -B -W error figures/draw.py
python3 -B -W error handoff.py
