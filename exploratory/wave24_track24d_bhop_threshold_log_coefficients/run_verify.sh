#!/bin/sh
# Keep launches sequential. A busy machine produces a temporary failure.
set -eu
cd "$(dirname "$0")"
python3 local_job.py python3 reproduce.py --stage1
python3 local_job.py python3 reproduce.py --stage2
python3 local_job.py python3 verify_lean.py
python3 local_job.py python3 figures/plot_thresholds.py
python3 local_job.py python3 -m pytest -p no:cacheprovider -W error -v
