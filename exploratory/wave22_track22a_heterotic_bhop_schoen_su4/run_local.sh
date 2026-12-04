#!/bin/sh
set -eu
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
python3 reproduce.py --check
python3 verify_lean.py
pytest -p no:cacheprovider -W error -v
