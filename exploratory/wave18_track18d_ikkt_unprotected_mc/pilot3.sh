#!/bin/bash
# Pilot batch 3 (decision D23): sampler-B dilatation width scan. Pilots are excluded from all estimates.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
waitload() { while [ "$(sysctl -n vm.loadavg | awk '{print int($2)}')" -gt 24 ]; do sleep 30; done; }
run() { waitload; echo "== $(date +%T) $*" ; python3 "$@"; echo "exit $?"; }
run run_b.py 4.2 triv 200 3000 0.2 311 pilots/b3_om42_d20.npz 5
run run_b.py 4.2 triv 200 3000 0.35 312 pilots/b3_om42_d35.npz 5
run run_b.py 8.0 fs3 100 600 0.08 313 pilots/b3_om8_d08.npz 5
run run_b.py 2.0 triv 300 2000 0.2 314 pilots/b3_om2_d20.npz 5
run run_a.py 4.2 fs3 100 600 0.09 2.1 315 pilots/a3_om42_e09.npz 5
run run_a.py 2.0 triv 100 400 0.08 4.4 316 pilots/a3_om2_e08.npz 5
echo "ALL DONE $(date +%T)"
