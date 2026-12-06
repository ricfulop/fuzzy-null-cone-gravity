"""Frozen decision rule for the same-candidate audit."""

import json
from pathlib import Path


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIRED = tuple(DESIGN["required"])
STATES = frozenset(DESIGN["evidence_states"])


def grade(gates: dict[str, str]) -> str:
    if set(gates) != set(REQUIRED):
        raise ValueError("Provide an evidence state for each frozen gate")
    if any(type(state) is not str or state not in STATES for state in gates.values()):
        raise ValueError("Invalid evidence state")
    if "fail" in gates.values():
        return "OBSTRUCTED"
    if "unverified" in gates.values():
        return "HOLD"
    return "SURVIVES"


def link4_released(gates: dict[str, str]) -> bool:
    return grade(gates) == "SURVIVES"
