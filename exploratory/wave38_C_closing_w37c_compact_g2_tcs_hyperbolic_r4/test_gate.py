"""Exercise evidence removal and contradictory evidence at the frozen gate."""
import pytest

from verdict import CONSTRUCTIVE, DESIGN, HOLD, OBSTRUCTION, classify

INTEGRITY = dict.fromkeys(DESIGN["integrity"], True)
COMPLETE = {
    route: dict.fromkeys(keys, True)
    for route, keys in DESIGN["constructive"].items()
}
EXCLUSIONS = dict.fromkeys(DESIGN["obstruction"].values(), True)


def test_empty_and_slice_evidence_hold():
    assert classify({}, {}, {}) == HOLD
    assert classify(INTEGRITY, {}, {}) == HOLD
    assert classify(INTEGRITY, {}, {"standard_tcs_nonchiral": True}) == HOLD


@pytest.mark.parametrize("route", COMPLETE)
def test_complete_route_yields_candidate(route):
    assert classify(INTEGRITY, {route: COMPLETE[route]}, {}) == CONSTRUCTIVE


@pytest.mark.parametrize(
    "route,key", [(route, key) for route, keys in COMPLETE.items() for key in keys]
)
def test_candidate_needs_each_condition(route, key):
    values = COMPLETE[route] | {key: 1}
    assert classify(INTEGRITY, {route: values}, {}) == HOLD


@pytest.mark.parametrize("key", INTEGRITY)
def test_integrity_failure_holds_even_with_route(key):
    assert classify(INTEGRITY | {key: False}, COMPLETE, {}) == HOLD


def test_two_exclusions_required():
    for key in EXCLUSIONS:
        assert classify(INTEGRITY, {}, {key: True}) == HOLD
    assert classify(INTEGRITY, {}, EXCLUSIONS) == OBSTRUCTION


def test_contradictory_certification_holds():
    assert classify(INTEGRITY, COMPLETE, EXCLUSIONS) == HOLD
