"""Freeze the verdict branches and reject promotion through proxy data."""

import pytest

from verdict import GATES, HOLD, SCOPED, SURVIVOR, classify


def row(row_id="model", status="PASS", concrete=True):
    return {
        "id": row_id,
        "concrete_model": concrete,
        "fabricated_proxy_spectrum_used": False,
        "gates": {gate: {"status": status, "evidence": "test fixture"} for gate in GATES},
    }


def test_survivor():
    assert classify([row()], ["model"]) == (SURVIVOR, {"model": "PASS"})


@pytest.mark.parametrize("gate", GATES)
def test_each_open_gate_withholds_credit(gate):
    evidence = row()
    evidence["gates"][gate]["status"] = "OPEN"
    assert classify([evidence], ["model"]) == (HOLD, {"model": "OPEN"})


def test_nonconcrete():
    assert classify([row(concrete=False)], ["model"]) == (HOLD, {"model": "OPEN"})


def test_scoped_exclusion():
    first = row("obstructed", status="EXCLUDED", concrete=False)
    second = row("outside", status="OPEN")
    assert classify([first, second], ["obstructed"]) == (
        SCOPED, {"obstructed": "EXCLUDED", "outside": "OPEN"}
    )
    assert classify([first, second], ["obstructed", "outside"])[0] == HOLD


@pytest.mark.parametrize("proxy", [True, 0, None, "false"])
def test_proxy_is_strict(proxy):
    evidence = row()
    evidence["fabricated_proxy_spectrum_used"] = proxy
    with pytest.raises(ValueError, match="proxy"):
        classify([evidence], ["model"])


def test_invalid_evidence():
    evidence = row()
    evidence["gates"]["link1"]["evidence"] = " "
    with pytest.raises(ValueError, match="Evidence"):
        classify([evidence], ["model"])


def test_missing_scope():
    with pytest.raises(ValueError, match="represented"):
        classify([row()], ["other"])
