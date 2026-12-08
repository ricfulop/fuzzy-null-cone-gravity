"""Exercise reachability and fail-closed behavior of the frozen gate."""
import pytest

from verdict import CONSTRUCTIVE, GATE, HOLD, OBSTRUCTION, evaluate


def completed(domain):
    return dict.fromkeys(GATE["domains"][domain], True)


def test_verdict_reachability():
    assert evaluate(completed("constructive"), GATE["scope"]) == CONSTRUCTIVE
    assert evaluate(completed("obstruction"), GATE["scope"]) == OBSTRUCTION
    assert evaluate({}, GATE["scope"]) == HOLD


@pytest.mark.parametrize("domain", ["constructive", "obstruction"])
def test_every_required_field(domain):
    for key in GATE["domains"][domain]:
        for invalid in (None, 1, "true", False, []):
            evidence = completed(domain)
            evidence[key] = invalid
            assert evaluate(evidence, GATE["scope"]) == HOLD


@pytest.mark.parametrize("key", list(GATE["scope"]))
def test_scope_cannot_be_bypassed(key):
    scope = dict(GATE["scope"])
    del scope[key]
    assert evaluate(completed("constructive"), scope) == HOLD
    scope[key] = 0 if isinstance(GATE["scope"][key], bool) else True
    assert evaluate(completed("obstruction"), scope) == HOLD


def test_simultaneous_claims_need_distinct_scope():
    assert evaluate(completed("constructive") | completed("obstruction"), GATE["scope"]) == HOLD


def test_malformed_payload():
    assert evaluate([], GATE["scope"]) == HOLD
    assert evaluate(completed("obstruction"), None) == HOLD
