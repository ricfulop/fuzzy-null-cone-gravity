import pytest

from verdict import DESIGN, DUAL, HOLD, PRIMAL, classify


def affirmative(*groups):
    return {key: True for group in groups for key in DESIGN[group]}


def test_three_paths_and_conflicting_evidence():
    assert classify({}) == HOLD
    assert classify(affirmative("common", "primal")) == PRIMAL
    assert classify(affirmative("common", "dual")) == DUAL
    assert classify(affirmative("common", "primal", "dual")) == HOLD


@pytest.mark.parametrize("group", ["primal", "dual"])
@pytest.mark.parametrize("bad", [False, None, 1, "true"])
def test_each_predicate_fails_closed(group, bad):
    for key in DESIGN["common"] + DESIGN[group]:
        evidence = affirmative("common", group)
        evidence[key] = bad
        assert classify(evidence) == HOLD
        del evidence[key]
        assert classify(evidence) == HOLD


def test_restricted_certificates_cannot_promote():
    assert classify({"restricted_primal": True, "restricted_dual": True}) == HOLD
