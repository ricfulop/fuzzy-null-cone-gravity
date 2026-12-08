"""Fail-closed tests of the frozen W42-INV1 decision rule."""

import pytest

from verdict import (CONSTRUCTIVE, CRITERIA_1A, CRITERIA_1B, GATE, NOGO, ONLY_1A, ONLY_1B,
                     IntegrityFailure, decide)


def as_evidence(keys, value=True):
    return dict.fromkeys(keys, value)


INTEGRITY = as_evidence(GATE["integrity"])
A = as_evidence(CRITERIA_1A)
B = as_evidence(CRITERIA_1B)


def test_four_binary_labels_are_frozen():
    assert GATE["verdicts"] == ["WALL_BROKEN_CONSTRUCTIVE", "PARTIAL_BREAKTHROUGH_1A_ONLY",
                                "PARTIAL_BREAKTHROUGH_1B_ONLY", "OBSTRUCTED_EXACT_NOGO"]


@pytest.mark.parametrize(("evidence", "expected"), [
    (INTEGRITY | A | B, CONSTRUCTIVE),
    (INTEGRITY | A, ONLY_1A),
    (INTEGRITY | B, ONLY_1B),
    (INTEGRITY, NOGO),
])
def test_truth_table(evidence, expected):
    assert decide(evidence) == expected


@pytest.mark.parametrize("key", GATE["integrity"])
def test_integrity_fails_closed(key):
    with pytest.raises(IntegrityFailure):
        decide(INTEGRITY | A | B | {key: False})
    with pytest.raises(IntegrityFailure):
        decide({k: v for k, v in (INTEGRITY | A | B).items() if k != key})


@pytest.mark.parametrize("key", CRITERIA_1A)
@pytest.mark.parametrize("bad", [False, None, 1, "True", 1.0])
def test_1a_requires_literal_true(key, bad):
    assert decide(INTEGRITY | A | B | {key: bad}) == ONLY_1B


@pytest.mark.parametrize("key", CRITERIA_1B)
@pytest.mark.parametrize("bad", [False, None, 1, "True", 1.0])
def test_1b_requires_literal_true(key, bad):
    assert decide(INTEGRITY | A | B | {key: bad}) == ONLY_1A


def test_criteria_are_disjoint_and_nonempty():
    assert len(CRITERIA_1A) == len(set(CRITERIA_1A)) == 12
    assert len(CRITERIA_1B) == len(set(CRITERIA_1B)) == 10
    assert not set(CRITERIA_1A) & set(CRITERIA_1B)
    assert not set(GATE["integrity"]) & (set(CRITERIA_1A) | set(CRITERIA_1B))


def test_policy_floor_and_thresholds():
    policy = GATE["policy"]
    assert policy["fabricated_proxy_spectrum_used"] is False
    assert policy["full_4d_gravitational_consistency_claimed"] is False
    assert policy["paper_regulators_equated"] is False
    assert policy["gate5_credit"] == "OPEN" and policy["remote_cloud_spend_usd"] == 0
    assert GATE["mechanism_1B"]["widths"] == [2, 3, 4, 5]
    assert GATE["mechanism_1B"]["thresholds"]["neutral_gap_floor"] > 0.346077
    assert GATE["mechanism_1A"]["N_T"] == "3300"
    assert GATE["mechanism_1A"]["minimal_order_claims"]["with_exact_U1_B_minus_L"] == 12
