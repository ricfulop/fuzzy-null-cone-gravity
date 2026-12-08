"""The reducer accepts only explicit affirmative evidence for each required predicate."""

import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
PRIMAL, DUAL, HOLD = DESIGN["verdicts"]


def classify(evidence):
    if not all(evidence.get(key) is True for key in DESIGN["common"]):
        return HOLD

    primal = all(evidence.get(key) is True for key in DESIGN["primal"])
    dual = all(evidence.get(key) is True for key in DESIGN["dual"])
    if primal == dual:
        return HOLD
    return PRIMAL if primal else DUAL
