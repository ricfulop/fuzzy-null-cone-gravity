"""Exercise the frozen rule, with each gate individually decisive."""

import itertools

import pytest

from verdict import DESIGN, REQUIRED, grade, link4_released


def evidence(default="pass", **changes):
    return dict.fromkeys(REQUIRED, default) | changes


def test_reachability():
    observed = {
        grade(dict(zip(REQUIRED, states, strict=True)))
        for states in itertools.product(DESIGN["evidence_states"], repeat=len(REQUIRED))
    }
    assert observed == set(DESIGN["verdicts"])


@pytest.mark.parametrize("gate", REQUIRED)
def test_live_grade_flip(gate):
    live = evidence()
    assert grade(live) == "SURVIVES"
    assert link4_released(live)
    live[gate] = "unverified"
    assert grade(live) == "HOLD"
    assert not link4_released(live)
    live[gate] = "fail"
    assert grade(live) == "OBSTRUCTED"
    assert not link4_released(live)
    live[gate] = "pass"
    assert grade(live) == "SURVIVES"


def test_failure_takes_precedence():
    assert grade(evidence("unverified", exact_spectrum="fail")) == "OBSTRUCTED"


@pytest.mark.parametrize("bad_value", [True, None, "PASS", ["pass"]])
def test_invalid_evidence(bad_value):
    with pytest.raises(ValueError):
        grade(evidence(exact_spectrum=bad_value))


def test_missing_and_unknown_gates():
    live = evidence()
    del live["exact_spectrum"]
    with pytest.raises(ValueError):
        grade(live)
    with pytest.raises(ValueError):
        grade(evidence(extra_gate="pass"))
