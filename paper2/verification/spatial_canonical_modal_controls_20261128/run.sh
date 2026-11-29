#!/bin/sh
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
exec python3.12 -I -B "$HERE/run_canonical_modal_controls_bounded.py" "$@"
