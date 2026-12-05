#!/bin/sh
# Lane E1a cross-check entry point: regenerate the outputs, validate the handoff, run the tests.
set -eu
cd "$(dirname "$0")"
python3 -B reproduce.py
