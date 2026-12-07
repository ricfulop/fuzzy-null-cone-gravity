"""Frozen routing for joint compactification evidence."""

import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, HOLD, SCOPED = DESIGN["verdicts"]
POSITIVE = frozenset(DESIGN["evidence_keys"][:-1])
FIELDS = POSITIVE | {"scoped_obstruction"}
ROUTES = {"g2", "hyperbolic"}


def classify(evidence):
    if type(evidence) is not dict or evidence.keys() != ROUTES:
        return HOLD
    complete = []
    blocked = []
    for route in evidence.values():
        if type(route) is not dict or route.keys() != FIELDS:
            return HOLD
        if any(type(value) is not bool for value in route.values()):
            return HOLD
        passed = all(route[key] for key in POSITIVE)
        if passed and route["scoped_obstruction"]:
            return HOLD
        complete.append(passed)
        blocked.append(route["scoped_obstruction"])
    if any(complete):
        return CONSTRUCTIVE
    if all(blocked):
        return SCOPED
    return HOLD


def with_guardrails(evidence):
    return {"verdict": classify(evidence), **DESIGN["guardrails"]}
