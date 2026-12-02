"""Paths and deterministic output for the local Track 2 checks."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPLORATORY = HERE.parent
BASELINE = "c47be51"
LEAN = (
    Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)


def read_result(directory, filename):
    return json.loads((EXPLORATORY / directory / filename).read_text())


def save_result(filename, result):
    (HERE / filename).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
