"""Exercise live transitions through the frozen decision rule."""

import pytest

from verdict import DESIGN, grade


def candidate(lane, name):
    return {
        "id": name,
        "lane": lane,
        "scope": "Synthetic decision-rule test fixture",
        "gates": {
            key: {"state": "PASS", "evidence": "Fixture"}
            for key in DESIGN["required"][lane]
        },
    }


@pytest.mark.parametrize("lane", ["A", "B"])
def test_every_gate_flips_grade(lane):
    row = candidate(lane, "test")
    result = grade([row])
    assert result["verdict"] == "UNIFIED_PASS"
    assert result["link4_day0"] == "ELIGIBLE"
    assert result["eligible_candidate_ids"] == ["test"]
    for gate in row["gates"].values():
        for state, verdict in [("OPEN", "HOLD"), ("FAIL", "SCOPED_OBSTRUCTION")]:
            gate["state"] = state
            result = grade([row])
            assert result["verdict"] == verdict
            assert result["link4_day0"] == "WITHHELD"
            assert result["fabricated_proxy_spectrum_used"] is False
        gate["state"] = "PASS"


def test_no_gluing_and_empty():
    first, second = candidate("A", "first"), candidate("A", "second")
    first["gates"]["three_families"]["state"] = "FAIL"
    second["gates"]["kahler_stabilization"]["state"] = "FAIL"
    assert grade([first, second])["verdict"] == "SCOPED_OBSTRUCTION"
    first["gates"]["three_families"]["state"] = "OPEN"
    assert grade([first, second])["verdict"] == "HOLD"
    assert grade([])["verdict"] == "HOLD"


@pytest.mark.parametrize("broken", ["duplicate", "missing_gate", "bad_state", "empty_evidence"])
def test_reject_malformed(broken):
    row = candidate("B", "test")
    rows = [row]
    if broken == "duplicate":
        rows.append(row)
    elif broken == "missing_gate":
        del row["gates"]["k_theory"]
    elif broken == "bad_state":
        row["gates"]["k_theory"]["state"] = True
    else:
        row["gates"]["k_theory"]["evidence"] = " "
    with pytest.raises(ValueError):
        grade(rows)
