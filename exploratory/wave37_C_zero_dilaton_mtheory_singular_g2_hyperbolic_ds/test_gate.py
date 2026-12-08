import pytest

from verdict import CONSTRUCTIVE, FIELDS, HOLD, POSITIVE, SCOPED, classify, with_guardrails


def route(**overrides):
    return {**dict.fromkeys(FIELDS, False), **overrides}


def both(first, second):
    return {"g2": first, "hyperbolic": second}


@pytest.mark.parametrize("missing", sorted(POSITIVE))
def test_all_positive_gates_are_required(missing):
    almost_complete = route(**dict.fromkeys(POSITIVE - {missing}, True))
    assert classify(both(almost_complete, route())) == HOLD


@pytest.mark.parametrize("order", [False, True])
def test_constructive_on_either_route(order):
    states = [route(), route(**dict.fromkeys(POSITIVE, True))]
    assert classify(both(*states[::(-1 if order else 1)])) == CONSTRUCTIVE


def test_scoped_requires_proof_for_both_routes():
    obstructed = route(scoped_obstruction=True)
    assert classify(both(obstructed, route())) == HOLD
    assert classify(both(obstructed, obstructed)) == SCOPED


@pytest.mark.parametrize("bad", [None, {}, {"g2": {}}, both({}, route()),
                                 both(route(positive_stationary_vacuum=1), route()),
                                 both(route(**dict.fromkeys(FIELDS, True)), route()),
                                 both(route(extra=True), route())])
def test_fail_closed(bad):
    assert classify(bad) == HOLD


def test_guardrails_cannot_be_earned_by_local_classifier():
    flags = with_guardrails(both(route(**dict.fromkeys(POSITIVE, True)), route()))
    assert flags == {
        "verdict": CONSTRUCTIVE,
        "link1_status": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "fabricated_proxy_spectrum_used": False,
    }
