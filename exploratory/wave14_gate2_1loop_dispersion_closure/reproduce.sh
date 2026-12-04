#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
source ./environment.sh
lean_bin="${LEAN_GATE2_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean}"
runner=(uv run --isolated --no-project --python 3.12
  --with numpy==2.5.5 --with scipy==1.18.1 --with clarabel==0.11.1
  --with mpmath==1.4.1 --with pytest==9.2.0 --with matplotlib==3.11.2)
"${runner[@]}" python diagnose.py
"${runner[@]}" python certificate.py
"${runner[@]}" python supplement.py
"$lean_bin" wave14_gate2_no_go.lean
"${runner[@]}" python make_figure.py
pdffonts figures/arc_separation.pdf
"${runner[@]}" python -m pytest -p no:cacheprovider -W error -q test_wave14_gate2.py
