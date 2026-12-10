#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
awk '/^MemAvailable:/ { if ($2 < 4194304) exit 1; ok=1 } END { if (!ok) exit 1 }' /proc/meminfo
export CUDA_VISIBLE_DEVICES=''
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 BLIS_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
if [[ -f spark_supplement.py ]]; then
    exec python3 -B -W error spark_supplement.py
fi
exec python3 -B -W error spark_runner.py
