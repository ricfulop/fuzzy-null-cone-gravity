"""Frozen Task-0 unit tests for Wave 40 Track W40-D3 verdict engine and design gate."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

import verdict

TRACK_DIR = Path(__file__).resolve().parent.parent


def _base_governance() -> dict[str, Any]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "single_threaded_cpu_only": True,
        "distinct_paper1_paper2_regulators_preserved": True,
        "quarantine_exit_codes": {sha: 1 for sha in verdict.QUARANTINED_COMMITS},
    }


def _all_closed_evidence() -> dict[str, Any]:
    return {
        "governance": _base_governance(),
        "p1_ir_screening_and_nbreak_verified": True,
        "p2_membrane_sol_and_bounce_verified": True,
        "p3_causal_timing_weinberg_ppn_verified": True,
        "p4_wave25_link1_floor_verified": True,
        "p4_crosscheck_and_lean_verified": True,
        "mechanisms": [
            {
                "id": mid,
                "gates": {gid: "FAIL" for gid in verdict.EXPECTED_GATE_IDS},
            }
            for mid in verdict.EXPECTED_MECHANISM_IDS
        ],
    }


def test_design_gate_json_matches_verdict_constants() -> None:
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    assert gate["track"] == "W40-D3"
    assert tuple(gate["verdict_enum"]) == verdict.VALID_VERDICTS
    assert tuple(gate["quarantined_commits"]) == verdict.QUARANTINED_COMMITS
    assert tuple(m["id"] for m in gate["mechanisms"]) == verdict.EXPECTED_MECHANISM_IDS
    assert tuple(g["id"] for g in gate["door_d3_gates"]) == verdict.EXPECTED_GATE_IDS
    assert tuple(gate["gate_status_enum"]) == verdict.VALID_GATE_STATUSES


def test_scoped_obstruction_door_d3_closed() -> None:
    out = verdict.classify_verdict(_all_closed_evidence())
    assert out["verdict"] == "SCOPED_OBSTRUCTION_DOOR_D3_CLOSED"
    assert out["breach_count"] == 0
    assert out["open_gap_count"] == 0
    assert out["closed_count"] == len(verdict.EXPECTED_MECHANISM_IDS)


def test_hold_exact_open_gap_branch() -> None:
    ev = _all_closed_evidence()
    ev["mechanisms"][0]["gates"] = {
        "D3_G1": "PASS",
        "D3_G2": "PASS",
        "D3_G3": "OPEN",
        "D3_G4": "PASS",
        "D3_G5": "PASS",
        "D3_G6": "PASS",
    }
    out = verdict.classify_verdict(ev)
    assert out["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert out["breach_count"] == 0
    assert out["open_gap_ids"] == [verdict.EXPECTED_MECHANISM_IDS[0]]


def test_constructive_door_d3_breach_branch() -> None:
    ev = _all_closed_evidence()
    ev["mechanisms"][4]["gates"] = {gid: "PASS" for gid in verdict.EXPECTED_GATE_IDS}
    out = verdict.classify_verdict(ev)
    assert out["verdict"] == "CONSTRUCTIVE_DOOR_D3_BREACH"
    assert out["breach_count"] == 1
    assert out["breach_ids"] == [verdict.EXPECTED_MECHANISM_IDS[4]]


def test_breach_dominates_open_gap() -> None:
    ev = _all_closed_evidence()
    ev["mechanisms"][0]["gates"] = {
        gid: ("OPEN" if gid == "D3_G3" else "PASS") for gid in verdict.EXPECTED_GATE_IDS
    }
    ev["mechanisms"][1]["gates"] = {gid: "PASS" for gid in verdict.EXPECTED_GATE_IDS}
    out = verdict.classify_verdict(ev)
    assert out["verdict"] == "CONSTRUCTIVE_DOOR_D3_BREACH"
    assert out["breach_ids"] == [verdict.EXPECTED_MECHANISM_IDS[1]]
    assert out["open_gap_ids"] == [verdict.EXPECTED_MECHANISM_IDS[0]]


@pytest.mark.parametrize(
    "bad_key,bad_val",
    [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("remote_cloud_spend_usd", 1),
        ("tracked_cloud_runs", 1),
        ("single_threaded_cpu_only", False),
        ("distinct_paper1_paper2_regulators_preserved", False),
    ],
)
def test_governance_fail_closed(bad_key: str, bad_val: Any) -> None:
    ev = _all_closed_evidence()
    ev["governance"][bad_key] = bad_val
    with pytest.raises(ValueError):
        verdict.classify_verdict(ev)


def test_quarantine_fail_closed() -> None:
    ev = _all_closed_evidence()
    ev["governance"]["quarantine_exit_codes"][verdict.QUARANTINED_COMMITS[0]] = 0
    with pytest.raises(ValueError):
        verdict.classify_verdict(ev)


def test_missing_pillar_flag_or_non_bool_fail_closed() -> None:
    ev = _all_closed_evidence()
    ev["p1_ir_screening_and_nbreak_verified"] = False
    with pytest.raises(ValueError):
        verdict.classify_verdict(ev)

    ev2 = copy.deepcopy(_all_closed_evidence())
    ev2["p1_ir_screening_and_nbreak_verified"] = 1
    with pytest.raises(TypeError):
        verdict.classify_verdict(ev2)


def test_duplicate_or_invalid_mechanism_fail_closed() -> None:
    ev = _all_closed_evidence()
    ev["mechanisms"][1]["id"] = ev["mechanisms"][0]["id"]
    with pytest.raises(ValueError):
        verdict.classify_verdict(ev)

    ev2 = _all_closed_evidence()
    ev2["mechanisms"][0]["gates"]["D3_G1"] = "PARTIAL"
    with pytest.raises(ValueError):
        verdict.classify_verdict(ev2)
