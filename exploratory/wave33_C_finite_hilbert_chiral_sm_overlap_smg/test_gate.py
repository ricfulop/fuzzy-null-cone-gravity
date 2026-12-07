"""Frozen fail-closed checks."""

import json
from pathlib import Path

import pytest

from verdict import GATES, HOLD, OBSTRUCTION, ROUTES, STATES, VIABLE, grade


def evidence(initial="open"):
    return {route: dict.fromkeys(GATES, initial) for route in ROUTES}


def test_contract():
    data = json.loads(Path(__file__).with_name("design_gate.json").read_text())
    assert data["verdicts"] == [VIABLE, OBSTRUCTION, HOLD]
    assert data["routes"] == list(ROUTES)
    assert data["states"] == list(STATES)
    assert data["gates"] == list(GATES)
    assert data["invariants"] == {
        "fabricated_proxy_spectrum_used": False,
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
    }


def test_three_outcomes():
    data = evidence()
    assert grade(data) == HOLD
    data[ROUTES[0]][GATES[0]] = "obstructed"
    assert grade(data) == HOLD
    data[ROUTES[1]][GATES[1]] = "obstructed"
    assert grade(data) == OBSTRUCTION
    data[ROUTES[1]] = dict.fromkeys(GATES, "proved")
    assert grade(data) == VIABLE


def test_cross_route_no_pooling():
    data = evidence("proved")
    data[ROUTES[0]][GATES[0]] = "open"
    data[ROUTES[1]][GATES[1]] = "open"
    assert grade(data) == HOLD


@pytest.mark.parametrize("bad", [False, True, 1, "pass", None, [], {}, "OPEN"])
def test_invalid_state_fails_closed(bad):
    data = evidence("proved")
    data[ROUTES[0]][GATES[0]] = bad
    assert grade(data) == HOLD


def test_missing_and_extra_rows_fail_closed():
    data = evidence("proved")
    del data[ROUTES[0]][GATES[0]]
    assert grade(data) == HOLD
    data[ROUTES[0]][GATES[0]] = "proved"
    data["proxy"] = {}
    assert grade(data) == HOLD
