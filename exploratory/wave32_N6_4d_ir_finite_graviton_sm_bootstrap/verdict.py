"""Frozen verdict reducer. Evidence must be supplied by verified certificates."""
import json
from enum import Enum
from pathlib import Path


class Verdict(str, Enum):
    PRIMAL = "N6_FINITE_SPIN_PRIMAL_CERTIFIED"
    DUAL = "HIGHER_SPIN_TOWER_FORCED_DUAL_CERTIFIED"
    HOLD = "HOLD_EXACT_OPEN_GAP"


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
COMMON, PRIMAL, DUAL = (
    frozenset(DESIGN[key]) for key in ("common_evidence", "primal_evidence", "dual_evidence")
)
KEYS = COMMON | PRIMAL | DUAL


def classify(evidence):
    if set(evidence) != KEYS or any(type(value) is not bool for value in evidence.values()):
        return Verdict.HOLD
    if not all(evidence[key] for key in COMMON):
        return Verdict.HOLD
    primal = all(evidence[key] for key in PRIMAL)
    dual = all(evidence[key] for key in DUAL)
    if primal == dual:
        return Verdict.HOLD
    return Verdict.PRIMAL if primal else Verdict.DUAL
