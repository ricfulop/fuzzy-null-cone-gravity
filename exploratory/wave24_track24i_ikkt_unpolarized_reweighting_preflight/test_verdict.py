import pytest

from verdict import CONTROL, DIRECT, verdict


@pytest.fixture
def go():
    return dict.fromkeys(CONTROL + DIRECT, "PASS") | {"projection": "PROCEED"}


@pytest.mark.parametrize(("criterion", "mutation", "expected"), [
    ("phase", "FAIL", "REWEIGHT-NO-GO"),
    ("phase", "MARGINAL", "REWEIGHT-MARGINAL"),
    ("cutoffs", "FAIL", "REWEIGHT-MARGINAL"),
    ("ward", "OPEN", "INCOMPLETE"),
    ("projection", "STOP", "REWEIGHT-NO-GO"),
    ("kernel", "FAIL", "INCOMPLETE"),
])
def test_go_is_reachable_and_mutated_grade_changes_verdict(go, criterion, mutation, expected):
    assert verdict(go) == "REWEIGHT-GO"
    assert verdict(go | {criterion: mutation}) == expected
