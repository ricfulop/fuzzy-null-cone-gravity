#!/bin/sh
# Invoke one audit stage. Python jobs check the shared load before evaluation.
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export VECLIB_MAXIMUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
ulimit -t 900
python3 -c 'import os, time; exec("while os.getloadavg()[0] > 16: time.sleep(5)")'
exec uv run --quiet --isolated --no-project --python 3.12 \
    --with python-flint==0.9.0 --with numpy==2.5.5 --with pytest==9.2.0 python "$@"
