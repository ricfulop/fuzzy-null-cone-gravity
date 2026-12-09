import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import BASE, CLEAN, KEYS, OBSTRUCTIONS, evaluate


def complete():
    return {key: key not in OBSTRUCTIONS for key in KEYS}


def test_complete():
    assert evaluate(complete())["verdict"] == "FERMIONSCAT_R2_CERTIFIED_CLEAN"


@pytest.mark.parametrize("key", CLEAN)
def test_each_open_clean_check_gives_partial(key):
    evidence = complete()
    evidence[key] = False
    assert evaluate(evidence) == {"verdict": "PARTIAL_POLE_FREE_ONLY", "unmet": [key]}


@pytest.mark.parametrize("key", BASE + OBSTRUCTIONS)
def test_each_base_failure_or_obstruction_blocks(key):
    evidence = complete()
    evidence[key] = not evidence[key]
    assert evaluate(evidence)["verdict"] == "OBSTRUCTED_SM48_R2"


@pytest.mark.parametrize("value", [None, 0, 1, "true"])
def test_non_boolean_evidence_blocks(value):
    evidence = complete()
    evidence[BASE[0]] = value
    assert evaluate(evidence)["reason"] == "invalid_evidence_vector"


def test_absent_or_extra_key_blocks():
    evidence = complete()
    del evidence[BASE[0]]
    assert evaluate(evidence)["reason"] == "invalid_evidence_vector"
    assert evaluate({**complete(), "extra": True})["reason"] == "invalid_evidence_vector"
