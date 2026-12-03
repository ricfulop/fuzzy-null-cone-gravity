#!/bin/bash
# Second pilot batch (tuning only; excluded from estimates, decisions D15/D23).
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
waitload() { while [ "$(sysctl -n vm.loadavg | awk '{print int($2)}')" -gt 24 ]; do sleep 30; done; }
run() { waitload; echo "== $(date +%T) $*" ; python3 "$@"; echo "exit $?"; }
run run_b.py 8.0 fs3 100 400 0.02 211 pilots/b2_om8.npz 5
run run_b.py 4.2 triv 200 1500 0.05 212 pilots/b2_om42.npz 5
run run_b.py 2.0 triv 300 1500 0.05 213 pilots/b2_om2.npz 5
run run_a.py 2.0 triv 300 1000 0.06 4.4 114 pilots/a2_om2.npz 5
echo "ALL DONE $(date +%T)"
