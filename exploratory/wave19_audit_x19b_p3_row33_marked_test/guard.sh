#!/bin/bash
# Audit X19B load guard: wait while the 1-minute load average exceeds 24, then run.
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
while true; do
  load=$(sysctl -n vm.loadavg | awk '{print $2}')
  if awk -v l="$load" 'BEGIN{exit !(l <= 24)}'; then break; fi
  echo "load $load > 24, waiting" >&2
  sleep 30
done
RUN=(uv run --isolated --no-project --with passagemath-singular==10.8.15 --with sympy==1.14.0 python)
"${RUN[@]}" "$@"
echo "exit $?"
