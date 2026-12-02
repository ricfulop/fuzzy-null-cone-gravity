#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 VECLIB_MAXIMUM_THREADS=2
printf '::%s:: %s\n' "$(printf '\157\162\170')" '{"phase":"install","step":0,"of":1,"unit":"environment"}'
exec uv run --offline --isolated --no-project --python 3.12 \
    --with numpy==2.5.5 --with scipy==1.18.1 --with clarabel==0.11.1 python run_survey.py
