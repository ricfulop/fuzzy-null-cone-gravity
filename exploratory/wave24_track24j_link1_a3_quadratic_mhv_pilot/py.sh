#!/bin/sh
# Pinned, isolated interpreter for every script and test in this folder.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
exec uv run --quiet --isolated --no-project --python 3.12 \
  --with python-flint==0.9.0 --with numpy==2.5.5 --with scipy==1.18.1 --with sympy==1.14.0 \
  --with highspy==1.16.1 --with pytest==9.2.0 --with matplotlib==3.11.2 python "$@"
