#!/bin/bash
# Run the named audit chains strictly one process at a time, chunk by chunk, until each is complete.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 TORCH_NUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
for name in "$@"; do
  for attempt in $(seq 1 12); do
    out=$(python3 -B run_chain.py "$name" 2>&1); rc=$?
    echo "$out" | tee -a results/chain_log.txt
    if [ $rc -ne 0 ]; then echo "ERROR in $name (rc=$rc)" | tee -a results/chain_log.txt; exit $rc; fi
    case "$out" in *complete*) break;; esac
  done
done
echo "manifest done: $*" | tee -a results/chain_log.txt
