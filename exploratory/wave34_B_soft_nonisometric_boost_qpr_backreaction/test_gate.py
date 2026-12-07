import pytest

from verdict import DESIGN, REQUIRED_KEYS, Verdict, reduce


def test_enum():
    assert [v.value for v in Verdict] == DESIGN["outcomes"]


def test_branches_and_precedence():
    evidence = dict.fromkeys(REQUIRED_KEYS, True)
    assert reduce(evidence) is Verdict.VIABLE
    evidence["analytic_joint_limit_verified"] = False
    assert reduce(evidence) is Verdict.OBSTRUCTION
    evidence["positive_sandwich_floor_certified"] = False
    assert reduce(evidence) is Verdict.HOLD


@pytest.mark.parametrize("key", DESIGN["common"])
def test_missing_common_certificate(key):
    evidence = dict.fromkeys(REQUIRED_KEYS, True)
    evidence[key] = False
    assert reduce(evidence) is Verdict.HOLD
    del evidence[key]
    assert reduce(evidence) is Verdict.HOLD


@pytest.mark.parametrize("value", [1, "true", None])
def test_reject_non_boolean(value):
    evidence = dict.fromkeys(REQUIRED_KEYS, True)
    evidence["lean_verified"] = value
    assert reduce(evidence) is Verdict.HOLD


def test_credit():
    assert DESIGN["credit"] == dict(
        fabricated_proxy_spectrum_used=False,
        link1_full_pass=False,
        link3_full_pass=False,
        link4_day0_pass=False,
        gate5_credit="OPEN",
    )
