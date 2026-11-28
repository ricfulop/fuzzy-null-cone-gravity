#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
exec python3 verification/oblate_odd_lapse_sign_20261128/run_bounded.py
