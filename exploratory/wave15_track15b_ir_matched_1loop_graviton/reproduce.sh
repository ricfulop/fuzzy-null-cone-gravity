#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 certify.py
python3 high_spin.py
python3 refine.py --matrix --output refinement_matrix.json
python3 counterterms.py
python3 massless_thresholds.py
python3 figure.py
lean_bin="$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
"$lean_bin" --version
"$lean_bin" Wave15.lean
python3 -m pytest -p no:cacheprovider -W error -q
