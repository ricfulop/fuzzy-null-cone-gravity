"""Read the frozen outcome criteria and apply a fail-closed verdict."""
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, HOLD, OBSTRUCTION = GATE["verdicts"]


def evaluate(evidence, scope):
    if not isinstance(evidence, dict) or not isinstance(scope, dict):
        return HOLD
    for key, expected in GATE["scope"].items():
        actual = scope.get(key)
        if type(actual) is not type(expected) or actual != expected:
            return HOLD
    constructive = all(evidence.get(key) is True for key in GATE["domains"]["constructive"])
    obstruction = all(evidence.get(key) is True for key in GATE["domains"]["obstruction"])
    if constructive and obstruction:
        return HOLD
    if constructive:
        return CONSTRUCTIVE
    if obstruction:
        return OBSTRUCTION
    return HOLD
