#!/bin/zsh
# Run from the audit directory. Each sampler invocation checkpoints a single
# chain and independently enforces the load and per-process CPU constraints.
set -eu
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
export VECLIB_MAXIMUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1

destination=${1:?output directory required}
shift
mkdir -p "$destination"
for slot in "$@"; do
  cpu="$(python3 -c 'from pathlib import Path; import json,numpy as np,sys; print(sum(json.loads(str(np.load(p,allow_pickle=False)["metadata"]))["cpu_seconds"] for p in Path(sys.argv[1]).glob("o*.npz")))' "$destination")"
  if ! python3 -c 'import sys; sys.exit(float(sys.argv[1]) > 15.4*3600)' "$cpu"; then
    print -u2 "Aggregate budget threshold reached"
    exit 1
  fi
  case "$slot" in
    81|82|83)
      index=${slot[-1]}
      blocks=(3 2 1)
      python3 sampler.py "$destination/o${slot}.npz" --omega 8 --seed $((36800+index)) --block ${blocks[index]} --step .085 --min-steps 10 --max-steps 22 --samples 3000
      ;;
    421|422|423|424)
      index=${slot[-1]}
      blocks=(3 1 3 1)
      python3 sampler.py "$destination/o${slot}.npz" --omega 4.2 --seed $((36200+index)) --block ${blocks[index]} --step .105 --min-steps 14 --max-steps 28 --samples 3000
      ;;
    *)
      print -u2 "Unknown chain slot $slot"
      exit 1
      ;;
  esac
done
