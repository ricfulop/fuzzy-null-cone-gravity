"""Frozen decision gate for W27-3B."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIRED = frozenset(DESIGN["required"])
OBSTRUCTIONS = frozenset(DESIGN["verified_local_obstruction"])
STATUSES = ("PASS", "FAIL", "OPEN")


def grade(candidates, local_obstructions):
    """Grade complete same-candidate records and scoped obstruction evidence."""
    if set(local_obstructions) != OBSTRUCTIONS:
        raise ValueError("Incomplete or unknown obstruction keys")
    if any(type(value) is not bool for value in local_obstructions.values()):
        raise ValueError("Obstruction values must be booleans")
    for evidence in candidates.values():
        if set(evidence) != REQUIRED:
            raise ValueError("Incomplete or unknown candidate gates")
        if any(status not in STATUSES for status in evidence.values()):
            raise ValueError("Unknown gate status")
    if any(all(status == "PASS" for status in evidence.values())
           for evidence in candidates.values()):
        return "UNIFIED_VACUUM"
    if any(local_obstructions.values()):
        return "SCOPED_OBSTRUCTION"
    return "OPEN"


def score_links(verdict):
    """Authorize scoring only with a unified witness."""
    if verdict not in DESIGN["verdicts"]:
        raise ValueError("Unknown verdict")
    return verdict == "UNIFIED_VACUUM"
