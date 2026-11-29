#!/bin/sh
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
exec python3 -B "$HERE/run_canonical_controls_bounded.py" "$@"
