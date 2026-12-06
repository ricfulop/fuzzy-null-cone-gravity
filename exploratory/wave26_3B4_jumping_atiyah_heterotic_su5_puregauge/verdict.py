"""Reduce evidence grades on one specified pair."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIRED = tuple(DESIGN["required"])


def assess(grades, *, fabricated_proxy_spectrum_used):
    if fabricated_proxy_spectrum_used is not False:
        raise ValueError("Candidate grades require genuine evidence.")
    if set(grades) != set(REQUIRED):
        raise ValueError("Supply every frozen gate grade for the same pair.")
    if any(grade not in DESIGN["grades"] for grade in grades.values()):
        raise ValueError("Invalid evidence grade.")
    if all(grade == "pass" for grade in grades.values()):
        return "VACUUM"
    if "fail" in grades.values():
        return "SCOPED_OBSTRUCTION"
    if "pass" in grades.values():
        return "PARTIAL"
    return "HOLD"
