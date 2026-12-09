#!/usr/bin/env bash
# W48-XDESERT Spark entry point: thread caps, plain python3, lossless stdout transport.
set -euo pipefail
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
PY="${W48_PYTHON:-python3}"
"$PY" -c 'import sys, numpy, scipy; print("RUNTIME python", sys.version.split()[0], "numpy", numpy.__version__, "scipy", scipy.__version__)'
exec "$PY" -B -u spark_sweep.py "$@"
