import pytest

from verdict import CONSTRUCTIVE, GATE, HOLD, OBSTRUCTION, decide


def as_evidence(keys):
    return dict.fromkeys(keys, True)


INTEGRITY = as_evidence(GATE["integrity"])
POSITIVE = as_evidence(GATE["constructive"])
WALLS = tuple(as_evidence(keys) for keys in GATE["obstructions"].values())


@pytest.mark.parametrize(
    ("evidence", "expected"),
    [({}, HOLD), (INTEGRITY, HOLD), (INTEGRITY | POSITIVE, CONSTRUCTIVE)]
    + [(INTEGRITY | wall, OBSTRUCTION) for wall in WALLS]
    + [(INTEGRITY | wall | POSITIVE, HOLD) for wall in WALLS],
)
def test_verdicts(evidence, expected):
    assert decide(evidence) == expected


@pytest.mark.parametrize("key", GATE["integrity"] + GATE["constructive"])
def test_constructive_evidence_fails_closed(key):
    assert decide(INTEGRITY | POSITIVE | {key: 1}) == HOLD


@pytest.mark.parametrize(
    ("wall", "key"),
    [(wall, key) for wall in WALLS for key in wall],
)
def test_obstruction_evidence_fails_closed(wall, key):
    assert decide(INTEGRITY | wall | {key: None}) == HOLD


def test_finite_controls_never_award_continuum_credit():
    controls = dict.fromkeys(GATE["finite_controls"], True)
    assert decide(INTEGRITY | controls) == HOLD


def test_credit_floor():
    assert GATE["fabricated_proxy_spectrum_used"] is False
    assert GATE["link3_full_pass"] is False
    assert GATE["link4_day0_pass"] is False
    assert GATE["gate5_credit"] == "OPEN"
