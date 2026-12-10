#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
awk '/^MemAvailable:/ { if ($2 < 4194304) exit 1; ok=1 } END { if (!ok) exit 1 }' /proc/meminfo
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 BLIS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 CUDA_VISIBLE_DEVICES=""
if python3 -B -c 'import numpy, scipy' 2>/dev/null; then
    exec python3 -B -W error spark_probe2.py
fi
exec uv run --isolated --no-project --with numpy==2.3.3 --with scipy==1.16.2 python -B -W error spark_probe2.py
