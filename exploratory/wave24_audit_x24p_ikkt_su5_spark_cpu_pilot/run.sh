#!/usr/bin/env bash
# X24P tracked CPU entry point (DGX Spark spark-0808, host execution, one BLAS thread).
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
export CUDA_VISIBLE_DEVICES=""
export PYTHONUNBUFFERED=1
exec python3 -B -W error spark_job.py
