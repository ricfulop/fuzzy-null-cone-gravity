#!/usr/bin/env bash
# Probe B Spark run command: re-integrates the audited box grids with lane instrumentation.
# Run from anywhere inside the snapshot; extra arguments are passed to sweep.py.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
python3 -B -c 'import platform, numpy, scipy; print("VERSIONS python=%s numpy=%s scipy=%s" % (platform.python_version(), numpy.__version__, scipy.__version__), flush=True)'
exec python3 -u -B sweep.py "$@"
