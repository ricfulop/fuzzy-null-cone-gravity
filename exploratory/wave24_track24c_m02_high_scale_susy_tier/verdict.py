"""Pre-registered M02 classifier."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
GATES = tuple(DESIGN["criteria"])
GRADES = {"PASS", "FAIL", "OPEN"}


def m02(grades):
    if set(grades) != set(GATES) or set(grades.values()) - GRADES:
        raise ValueError("Expected five valid M02 grades")
    if "FAIL" in grades.values():
        return "M02-FAIL"
    if "OPEN" in grades.values():
        return "M02-CONDITIONAL"
    return "M02-PASS"


def gauge_grade(provenance, residual, tolerance):
    if provenance == "fitted":
        return "FAIL"
    if provenance != "frozen-spectrum" or residual is None or tolerance is None:
        return "OPEN"
    return "PASS" if abs(residual) <= tolerance else "FAIL"


def lifetime_grade(limits, envelopes):
    if any(envelopes.get(key) is not None and envelopes[key] <= limit
           for key, limit in limits.items()):
        return "FAIL"
    if all(envelopes.get(key) is not None for key in limits):
        return "PASS"
    return "OPEN"
