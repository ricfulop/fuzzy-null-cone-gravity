#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
export VECLIB_MAXIMUM_THREADS=2
export UV_CACHE_DIR="${UV_CACHE_DIR:-/private/tmp/wave14-uv-cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-/private/tmp/wave14-matplotlib-cache}"
exec uv run --no-project --python 3.12 --with-requirements requirements.txt python -u runner.py "$@"
