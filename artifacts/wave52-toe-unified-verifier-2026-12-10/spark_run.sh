#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
if python3 -B -c 'import numpy, scipy, mpmath, sympy'; then
    exec python3 -B spark_replay.py
fi
exec uv run --isolated --no-project --with numpy==2.3.3 --with scipy==1.16.2 --with mpmath==1.3.0 --with sympy==1.14.0 python -B spark_replay.py
