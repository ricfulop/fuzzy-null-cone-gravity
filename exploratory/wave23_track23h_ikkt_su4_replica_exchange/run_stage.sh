#!/bin/bash
# Serial stage runner (one compute process at a time). Usage: bash run_stage.sh 1a|1b|2
set -u
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
PY=(python3 -B)
step() { echo "[$(date '+%F %T')] $*"; "${PY[@]}" "$@"; echo "[$(date '+%F %T')] exit $? : $*"; }
case "$1" in
  1a)
    step driver.py warmup S1a_A
    step driver.py measure S1a_A 3600
    step driver.py labels S1a_A measure
    step analyze_1a.py
    ;;
  1b)
    step kernel_checks.py
    step driver.py warmup P_A
    step driver.py warmup P_C
    step driver.py measure P_A 5000 2
    step driver.py measure P_C 5000 1
    step driver.py labels P_A measure
    step driver.py labels P_C measure
    step analyze_pilot.py
    ;;
  2)
    step run_stage2.py
    ;;
esac
echo "[$(date '+%F %T')] stage $1 done"
