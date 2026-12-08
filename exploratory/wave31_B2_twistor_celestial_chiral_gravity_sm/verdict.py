"""Frozen decision rule for the Wave 31 B2 audit."""

import json
from enum import Enum
from pathlib import Path


class Verdict(str, Enum):
    SURVIVOR = "SURVIVOR_4D_TWISTOR_CELESTIAL_TOE"
    OBSTRUCTION = "SCOPED_OBSTRUCTION_4D_TWISTOR_CELESTIAL"
    HOLD = "HOLD_EXACT_OPEN_GAP"


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
EVIDENCE = tuple(DESIGN["evidence_required"])
SURVIVOR = tuple(DESIGN["survivor_requires_all"])
OBSTRUCTION = tuple(DESIGN["scoped_obstruction_requires_any"])
INPUTS = EVIDENCE + SURVIVOR + OBSTRUCTION


def grade(inputs):
    """Return HOLD for incomplete, ill-typed or contradictory evidence."""
    if type(inputs) is not dict or set(inputs) != set(INPUTS):
        return Verdict.HOLD
    if any(type(inputs[name]) is not bool for name in INPUTS):
        return Verdict.HOLD
    if not all(inputs[name] for name in EVIDENCE):
        return Verdict.HOLD
    survivor = all(inputs[name] for name in SURVIVOR)
    obstruction = any(inputs[name] for name in OBSTRUCTION)
    if survivor and obstruction:
        return Verdict.HOLD
    if survivor:
        return Verdict.SURVIVOR
    if obstruction:
        return Verdict.OBSTRUCTION
    return Verdict.HOLD
