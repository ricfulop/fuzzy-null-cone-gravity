#!/bin/sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PATH="$HOME/.elan/bin:$PATH"
exec uv run --offline --isolated --no-project --python 3.12 \
    --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath --with numpy \
    --with scipy --with cvxpy --with pytest --with matplotlib --with pillow python -B "$@"
