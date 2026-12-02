#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
track2_python=${TRACK2_PYTHON:-python3}
"$track2_python" orientifold.py
"$track2_python" other_families.py
"$track2_python" closure.py
"$track2_python" sdp_audit.py
"$track2_python" controls.py
"$track2_python" make_figures.py
"$track2_python" -m pytest -p no:cacheprovider -v test_wave13_track2.py
