"""Frozen binary decision rule for W42-INV1 (Task 0)."""

import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, ONLY_1A, ONLY_1B, NOGO = GATE["verdicts"]
CRITERIA_1A = tuple(GATE["mechanism_1A"]["criteria"])
CRITERIA_1B = tuple(GATE["mechanism_1B"]["criteria"])


class IntegrityFailure(RuntimeError):
    """Raised when custody, replay or proxy integrity is not established."""


def satisfied(evidence, keys):
    """Only the literal boolean True satisfies a pre-registered requirement."""
    return all(evidence.get(key) is True for key in keys)


def mechanism_status(evidence):
    return {"1A": satisfied(evidence, CRITERIA_1A), "1B": satisfied(evidence, CRITERIA_1B)}


def decide(evidence):
    if not satisfied(evidence, GATE["integrity"]):
        missing = [k for k in GATE["integrity"] if evidence.get(k) is not True]
        raise IntegrityFailure(f"integrity not established: {missing}")
    status = mechanism_status(evidence)
    if status["1A"] and status["1B"]:
        return CONSTRUCTIVE
    if status["1A"]:
        return ONLY_1A
    if status["1B"]:
        return ONLY_1B
    return NOGO
