#!/usr/bin/env bash
set -euo pipefail

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export VECLIB_MAXIMUM_THREADS=4
export NUMEXPR_NUM_THREADS=4
export PYTHONDONTWRITEBYTECODE=1

python3 -B exploratory/wave48_cosmo_dm_inflation_cc/spark_sweep.py
