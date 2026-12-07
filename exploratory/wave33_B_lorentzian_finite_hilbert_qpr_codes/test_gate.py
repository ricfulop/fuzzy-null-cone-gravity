import pytest

from verdict import CONSTRUCTIVE, HOLD, REQUIRED, SCOPED, VALID, grade


def test_three_reachable_verdicts():
    evidence = dict.fromkeys(REQUIRED, True)
    evidence["scoped_exact_theorem"] = False
    assert grade(evidence) == CONSTRUCTIVE
    evidence["boost_ceiling_scaling"] = False
    assert grade(evidence) == HOLD
    evidence["scoped_exact_theorem"] = True
    assert grade(evidence) == SCOPED


@pytest.mark.parametrize("key", sorted(REQUIRED))
def test_missing_predicate_holds(key):
    evidence = dict.fromkeys(REQUIRED - {key}, True)
    assert grade(evidence) == HOLD


@pytest.mark.parametrize("key", sorted(VALID))
def test_failed_control_holds(key):
    evidence = dict.fromkeys(REQUIRED, True)
    evidence["boost_ceiling_scaling"] = False
    evidence[key] = False
    assert grade(evidence) == HOLD


def test_malformed_and_contradictory_evidence_holds():
    evidence = dict.fromkeys(REQUIRED, True)
    assert grade(evidence) == HOLD
    evidence["scoped_exact_theorem"] = False
    evidence["unregistered"] = True
    assert grade(evidence) == HOLD
    del evidence["unregistered"]
    evidence["formal_controls"] = 1
    assert grade(evidence) == HOLD
