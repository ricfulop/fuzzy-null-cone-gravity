"""Frozen Task-0 grading for one candidate."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
GATES = tuple(DESIGN["gates"])


def grade(evidence):
    if set(evidence) != set(GATES):
        raise ValueError("Evidence must supply exactly the frozen candidate gates")
    if any(status not in DESIGN["statuses"] for status in evidence.values()):
        raise ValueError("Invalid gate status")
    if "fail" in evidence.values():
        return "OBSTRUCTED"
    if "unverified" in evidence.values():
        return "HOLD"
    return "VACUUM-PASS"
