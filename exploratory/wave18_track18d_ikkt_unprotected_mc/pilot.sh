#!/bin/bash
# Pilot/tuning runs (excluded from all quoted estimates; decisions D15).
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
PY=python3
waitload() { while [ "$(sysctl -n vm.loadavg | awk '{print int($2)}')" -gt 24 ]; do sleep 30; done; }
run() { waitload; echo "== $(date +%T) $*" ; "$PY" "$@"; echo "exit $?"; }
run run_a.py 8.0 fs3 50 400 0.10 1.1 101 pilots/a_om8.npz 5
run run_b.py 8.0 fs3 100 400 -1 -1 201 pilots/b_om8.npz 5
run run_a.py 4.2 rand 100 1000 0.06 2.1 102 pilots/a_om42.npz 5
run run_b.py 4.2 rand 200 1500 -1 -1 202 pilots/b_om42.npz 5
run run_a.py 2.0 rand 100 600 0.06 4.4 103 pilots/a_om2_tl44.npz 5
run run_a.py 2.0 rand 100 1000 0.06 2.2 104 pilots/a_om2_tl22.npz 5
run run_b.py 2.0 rand 200 1500 -1 -1 203 pilots/b_om2.npz 5
echo "ALL DONE $(date +%T)"
