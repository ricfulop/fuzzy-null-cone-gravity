"""Frozen reducer. Gate certificates must come from the stage implementations."""

from enum import Enum
import json
from pathlib import Path


class Verdict(str, Enum):
    VIABLE = "CONSTRUCTIVE_SOFT_CODE_PROTOTYPE_VIABLE"
    OBSTRUCTION = "SCOPED_OBSTRUCTION_SOFT_CODE_TRADEOFF"
    HOLD = "HOLD_EXACT_OPEN_GAP"


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIRED_KEYS = set(DESIGN["common"] + DESIGN["viable"] + DESIGN["obstruction"])


def reduce(evidence):
    if set(evidence) != REQUIRED_KEYS or any(type(v) is not bool for v in evidence.values()):
        return Verdict.HOLD
    if all(evidence[k] for k in DESIGN["common"]):
        if all(evidence[k] for k in DESIGN["viable"]):
            return Verdict.VIABLE
        if all(evidence[k] for k in DESIGN["obstruction"]):
            return Verdict.OBSTRUCTION
    return Verdict.HOLD
