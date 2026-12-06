"""Evaluate the frozen admission gate for one fixed candidate."""
import json
from pathlib import Path


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def grade(checks, exact_failures):
    """Return the physical admission grade and authorization to score."""
    required = set(DESIGN["required_checks"])
    if set(checks) != required:
        raise ValueError("Provide exactly the checks for a single candidate")
    if any(value is not None and type(value) is not bool for value in checks.values()):
        raise ValueError("Use true, false, or null for each check")
    if any(key not in required or checks[key] is not False for key in exact_failures):
        raise ValueError("An obstruction must identify a failed required check")
    if exact_failures:
        return "SCOPED_OBSTRUCTION", False
    if all(value is True for value in checks.values()):
        return "PASS", True
    return "HOLD", False
