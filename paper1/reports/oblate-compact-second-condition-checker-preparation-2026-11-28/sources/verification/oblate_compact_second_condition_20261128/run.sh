#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
exec python3 verification/oblate_compact_second_condition_20261128/run_bounded.py
