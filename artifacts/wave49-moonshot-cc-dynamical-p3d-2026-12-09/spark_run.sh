#!/usr/bin/env bash
set -euo pipefail

# Wave 49 Track 4 Spark sweep: 4 BLAS threads per process, at most 3 worker processes, niced for the shared box.
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
export BLIS_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
exec nice -n 10 python3 -B "$(dirname "$0")/spark_sweep.py" "$@"
