#!/bin/sh
# Lane E1a cross-check: regenerate the outputs, then run the tests with -W error and no skips.
set -eu
cd "$(dirname "$0")"
python3 -B verify_dim6_corridor.py
python3 -B -m pytest -p no:cacheprovider -W error -v test_verify_dim6.py
