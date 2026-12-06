import json
from pathlib import Path

import pytest

from verdict import AFFIRMATIVE, HOLD, NO_GO, PROXY, REQUIRED, RETIRE, SAVE, classify


def evidence(*, affirmative=False, no_go=False, proxy=False):
    return {**dict.fromkeys(AFFIRMATIVE, affirmative), NO_GO: no_go, PROXY: proxy}


@pytest.mark.parametrize(
    ("inputs", "expected"),
    [
        (evidence(affirmative=True), SAVE),
        (evidence(no_go=True), RETIRE),
        (evidence(), HOLD),
        (evidence(affirmative=True, no_go=True), HOLD),
        (evidence(affirmative=True, proxy=True), HOLD),
        (evidence(no_go=True, proxy=True), HOLD),
    ],
)
def test_reachability(inputs, expected):
    assert classify(inputs) == expected


@pytest.mark.parametrize("key", AFFIRMATIVE)
def test_every_save_premise_is_live(key):
    inputs = evidence(affirmative=True)
    assert classify(inputs) == SAVE
    inputs[key] = False
    assert classify(inputs) == HOLD
    inputs[key] = True
    assert classify(inputs) == SAVE


def test_no_go_flag_flips_hold_and_retire():
    inputs = evidence()
    assert classify(inputs) == HOLD
    inputs[NO_GO] = True
    assert classify(inputs) == RETIRE
    inputs[NO_GO] = False
    assert classify(inputs) == HOLD


@pytest.mark.parametrize("bad", [None, 0, 1, [], "true"])
def test_non_boolean_evidence_never_certifies(bad):
    inputs = evidence(affirmative=True)
    inputs[AFFIRMATIVE[0]] = bad
    assert classify(inputs) == HOLD


def test_record_schema_matches_frozen_design():
    design = json.loads(Path(__file__).with_name("design_gate.json").read_text())
    assert set(design["evidence_contract"]) == REQUIRED
    assert set(design["decisions"]) == {HOLD, RETIRE, SAVE}
    inputs = evidence(no_go=True)
    assert classify(inputs) == RETIRE
    assert classify({**inputs, "invented": True}) == HOLD
    del inputs[PROXY]
    assert classify(inputs) == HOLD
