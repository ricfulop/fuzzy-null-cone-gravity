#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES=""
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 BLIS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
if python3 -B -c 'import numpy, scipy, mpmath'; then
    exec python3 -B -W error spark_runner.py
fi
exec uv run --isolated --no-project --with numpy==2.3.3 --with scipy==1.16.2 --with mpmath==1.3.0 python -B -W error spark_runner.py
