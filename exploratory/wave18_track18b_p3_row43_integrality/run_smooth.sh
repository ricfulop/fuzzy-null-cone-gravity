#!/bin/bash
# Sequential smoothness certificates (one heavy process at a time).
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
RUN=(uv run --isolated --no-project --with passagemath-singular==10.8.15 python)
for job in "$@"; do
  mem=${job%%:*}; p=${job##*:}
  while [ "$(sysctl -n vm.loadavg | awk '{print int($2)}')" -gt 24 ]; do sleep 30; done
  echo "=== $mem $p start $(date)"
  "${RUN[@]}" smooth43.py "$mem" "$p" > "logs/smooth_${mem}_${p}.log" 2>&1
  echo "=== $mem $p exit $? $(date)"
done
