"""Pure reducer for the frozen evidence vector."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
BASE = tuple(DESIGN["required_for_pole_free"])
CLEAN = tuple(DESIGN["also_required_for_clean"])
OBSTRUCTIONS = tuple(DESIGN["obstruction_checks"])
KEYS = frozenset(BASE + CLEAN + OBSTRUCTIONS)


def evaluate(evidence):
    if set(evidence) != KEYS or any(type(value) is not bool for value in evidence.values()):
        return {"verdict": "OBSTRUCTED_SM48_R2", "reason": "invalid_evidence_vector"}
    blockers = [key for key in OBSTRUCTIONS if evidence[key]]
    missing = [key for key in BASE if not evidence[key]]
    open_checks = [key for key in CLEAN if not evidence[key]]
    if blockers or missing:
        return {"verdict": "OBSTRUCTED_SM48_R2", "obstructions": blockers, "unmet": missing}
    if open_checks:
        return {"verdict": "PARTIAL_POLE_FREE_ONLY", "unmet": open_checks}
    return {"verdict": "FERMIONSCAT_R2_CERTIFIED_CLEAN", "unmet": []}
