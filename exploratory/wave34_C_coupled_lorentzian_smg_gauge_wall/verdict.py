"""Frozen three-way decision rule."""

import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
VIABLE, OBSTRUCTION, HOLD = DESIGN["verdict_enum"]


def classify(flags):
    positive = all(flags.get(key) is True for key in DESIGN["constructive_required"])
    negative = all(flags.get(key) is True for key in DESIGN["obstruction_required"])
    if positive == negative:
        return HOLD
    return VIABLE if positive else OBSTRUCTION
