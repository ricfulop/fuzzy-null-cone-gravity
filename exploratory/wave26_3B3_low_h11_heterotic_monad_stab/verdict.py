"""Frozen grading contract for one candidate pair."""

import json
from pathlib import Path


def _unique_object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def _invalid_constant(value):
    raise ValueError(f"Non-JSON constant: {value}")


def read_json(path):
    return json.loads(
        Path(path).read_text(encoding="utf-8"),
        object_pairs_hook=_unique_object,
        parse_constant=_invalid_constant,
    )


DESIGN = read_json(Path(__file__).with_name("design_gate.json"))
GATES = tuple(DESIGN["gates"])


def verdict(grades):
    """Fail on a proved obstruction even when other gates are unverified."""
    if type(grades) is not dict or set(grades) != set(GATES):
        raise ValueError("A grade for each and only each frozen gate is required")
    if any(type(grade) is not str or grade not in DESIGN["grades"]
           for grade in grades.values()):
        raise ValueError("Use the three frozen evidence grades")
    if "fail" in grades.values():
        return "OBSTRUCTED"
    if "unverified" in grades.values():
        return "HOLD"
    return "SURVIVES"
