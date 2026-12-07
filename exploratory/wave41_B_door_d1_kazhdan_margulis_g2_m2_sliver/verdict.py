"""Frozen Door D1 verdict gate."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, CLOSED, HOLD = DESIGN["verdict_enum"]
REQUIRED = DESIGN["all_required"]
KEYS = set(REQUIRED[CONSTRUCTIVE]) | set(REQUIRED[CLOSED])


def classify(evidence):
    if set(evidence) != KEYS or any(type(value) is not bool for value in evidence.values()):
        raise ValueError("Evidence must contain exactly the registered Boolean gates")
    passing = [label for label, keys in REQUIRED.items() if all(evidence[key] for key in keys)]
    if len(passing) > 1:
        raise ValueError("Constructive and universal-exclusion evidence are inconsistent")
    return passing[0] if passing else HOLD
