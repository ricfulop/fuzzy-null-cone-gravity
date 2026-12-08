import itertools
import json
from pathlib import Path

import pytest

from verdict import CONSTRUCTIVE, HOLD, KEYS, SCOPED, classify


def test_all_boolean_inputs():
    counts = {HOLD: 0, CONSTRUCTIVE: 0, SCOPED: 0}
    for values in itertools.product((False, True), repeat=len(KEYS)):
        evidence = dict(zip(KEYS, values, strict=True))
        result = classify(evidence)
        counts[result] += 1
        if result == CONSTRUCTIVE:
            assert values == (True, False, False, True, True, True)
        if result == SCOPED:
            assert values in {(True, True, True, False, False, False),
                              (True, True, True, False, True, False)}
    assert counts == {HOLD: 61, CONSTRUCTIVE: 1, SCOPED: 2}


@pytest.mark.parametrize("value", [0, 1, None, "true", []])
def test_nonboolean_evidence_fails_closed(value):
    evidence = dict.fromkeys(KEYS, True)
    evidence["physical_one_loop_matching"] = value
    assert classify(evidence) == HOLD


def test_missing_and_extra_evidence_fails_closed():
    assert classify({}) == HOLD
    assert classify(dict.fromkeys((*KEYS, "extra"), True)) == HOLD


def test_frozen_gate_matches_classifier():
    gate = json.loads(Path(__file__).with_name("design_gate.json").read_text())
    assert tuple(gate["evidence"]) == KEYS
    assert list(gate["fixed"].values()) == ["LINK1-CONDITIONAL", False, False, False, "OPEN", False, 0, 0]
