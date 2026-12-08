"""Frozen decision rule for the W35-C1 evidence ledger."""

import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
CONSTRUCTIVE, OBSTRUCTION, HOLD = GATE["verdicts"]


def satisfied(evidence, keys):
    return all(evidence.get(key) is True for key in keys)


def decide(evidence):
    """Only explicit verified booleans satisfy pre-registered requirements."""
    if not satisfied(evidence, GATE["integrity"]):
        return HOLD

    constructive = satisfied(evidence, GATE["constructive"])
    obstruction = any(satisfied(evidence, keys) for keys in GATE["obstructions"].values())
    if constructive == obstruction:
        return HOLD
    return CONSTRUCTIVE if constructive else OBSTRUCTION
