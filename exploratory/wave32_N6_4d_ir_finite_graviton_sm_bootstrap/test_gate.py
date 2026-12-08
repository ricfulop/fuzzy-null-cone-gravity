import pytest

from verdict import COMMON, DUAL, KEYS, PRIMAL, Verdict, classify


def evidence(active):
    return {key: key in active for key in KEYS}


@pytest.mark.parametrize(
    ("active", "expected"),
    [
        (COMMON | PRIMAL, Verdict.PRIMAL),
        (COMMON | DUAL, Verdict.DUAL),
        (COMMON, Verdict.HOLD),
        (KEYS, Verdict.HOLD),
        (PRIMAL | DUAL, Verdict.HOLD),
        (frozenset(), Verdict.HOLD),
    ],
)
def test_outcomes(active, expected):
    assert classify(evidence(active)) == expected


@pytest.mark.parametrize("key", sorted(COMMON))
@pytest.mark.parametrize(("active", "expected"), [(PRIMAL, Verdict.PRIMAL), (DUAL, Verdict.DUAL)])
def test_each_common_gate_required(key, active, expected):
    assert classify(evidence(COMMON | active)) == expected
    assert classify(evidence((COMMON - {key}) | active)) == Verdict.HOLD


@pytest.mark.parametrize("key", sorted(PRIMAL | DUAL))
def test_each_certificate_gate_required(key):
    active = PRIMAL if key in PRIMAL else DUAL
    assert classify(evidence(COMMON | (active - {key}))) == Verdict.HOLD


def test_invalid_payloads_fail_closed():
    payload = evidence(COMMON | PRIMAL)
    assert classify({**payload, "unknown": True}) == Verdict.HOLD
    invalid_key = min(COMMON)
    assert classify({**payload, invalid_key: 1}) == Verdict.HOLD
    del payload[invalid_key]
    assert classify(payload) == Verdict.HOLD
