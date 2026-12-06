#!/bin/bash
# Continuation queue (decision D14). One compute process at a time, one resumable chunk per
# invocation of run_chain.py (frozen settings from audit_design.json, amendments A1-A3).
# The two SU(4) starts are interleaved chunk by chunk so that both grow together if the session
# has to stop early; the SU(3) Gibbs chain (sampler B) runs last. run_chain.py checks the 1-minute
# load inside its own process before each chunk and backs off while it is above 16.
# A chain that is already complete returns "complete" immediately, so extra entries are harmless.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 TORCH_NUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
order=(su4_hmc_spread su4_hmc_commuting su4_hmc_spread su4_hmc_commuting su4_hmc_spread su4_hmc_commuting
       su4_hmc_spread su4_hmc_commuting su3_gibbs su3_gibbs su3_gibbs)
echo "queue start $(date -u +%Y-%m-%dT%H:%M:%SZ): ${order[*]}" >> results/chain_log.txt
for name in "${order[@]}"; do
  out=$(python3 -B run_chain.py "$name" 2>&1); rc=$?
  printf '%s\n' "$out" | grep -v -E 'RuntimeWarning|^  ' >> results/chain_log.txt
  printf '%s\n' "$out" | grep -c -E 'RuntimeWarning' | sed "s/^/$name: runtime-warning lines suppressed from log: /" >> results/chain_log.txt
  if [ $rc -ne 0 ]; then echo "STOP in $name (rc=$rc)" >> results/chain_log.txt; exit $rc; fi
done
echo "queue done $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> results/chain_log.txt
