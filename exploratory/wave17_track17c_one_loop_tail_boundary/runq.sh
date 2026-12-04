#!/bin/bash
# usage: runq.sh "cmd1" "cmd2" ... ; waits for 1-min load <= 24 before each command
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1
cd "$(dirname "$0")"
for c in "$@"; do
  while :; do l=$(sysctl -n vm.loadavg | awk "{print \$2}"); awk -v l="$l" "BEGIN{exit !(l<=24)}" && break; echo "load $l > 24, waiting"; sleep 30; done
  echo "RUN $c"; eval "$c" 2>&1 | tail -2
done
