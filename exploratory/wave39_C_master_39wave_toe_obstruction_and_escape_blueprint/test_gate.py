"""Frozen Task-0 gate unit tests for Wave 39 Track W39-C."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from verdict import (
    EXPECTED_DOOR_IDS,
    EXPECTED_GATE_IDS,
    EXPECTED_PARADIGM_IDS,
    QUARANTINED_COMMITS,
    REQUIRED_GOVERNANCE_EXACT,
    VALID_GATE_STATUSES,
    VALID_VERDICTS,
    classify_verdict,
    validate_governance,
)

TRACK_DIR = Path(__file__).resolve().parent


def _valid_governance() -> dict:
    gov = dict(REQUIRED_GOVERNANCE_EXACT)
    gov["quarantine_exit_codes"] = {c: 1 for c in QUARANTINED_COMMITS}
    return gov


def _zero_survivor_matrix() -> list[dict]:
    rows = []
    for pid in EXPECTED_PARADIGM_IDS:
        rows.append(
            {
                "id": pid,
                "gates": {
                    "G1": "PASS",
                    "G2": "PASS",
                    "G3": "FAIL",
                    "G4": "FAIL",
                    "G5": "FAIL",
                    "G6": "PARTIAL",
                },
            }
        )
    return rows


def _valid_doors() -> list[dict]:
    return [
        {"id": did, "currently_closed_as_survivor": False}
        for did in EXPECTED_DOOR_IDS
    ]


def _base_evidence() -> dict:
    return {
        "governance": _valid_governance(),
        "paradigm_matrix": _zero_survivor_matrix(),
        "escape_doors": _valid_doors(),
        "p1_all_16_paradigms_ingested_from_disk": True,
        "p2_shared_constants_zero_contradictions": True,
        "p2_cross_wave_lean_audit_verified": True,
        "p3_escape_blueprint_and_3_doors_formalized": True,
        "p4_wave25_link1_floor_verified": True,
        "p4_crosscheck_and_lean_verified": True,
    }


def test_design_gate_json_schema_and_constants() -> None:
    gate_path = TRACK_DIR / "design_gate.json"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    assert gate["track"] == "W39-C"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert tuple(gate["quarantined_commits"]) == QUARANTINED_COMMITS
    assert len(gate["paradigms"]) == 16
    assert tuple(p["id"] for p in gate["paradigms"]) == EXPECTED_PARADIGM_IDS
    assert tuple(g["id"] for g in gate["joint_toe_gates"]) == EXPECTED_GATE_IDS
    assert tuple(gate["gate_status_enum"]) == VALID_GATE_STATUSES
    assert tuple(d["id"] for d in gate["escape_doors"]) == EXPECTED_DOOR_IDS
    assert len(gate["pinned_wave25_files"]) == 5
    for key, val in REQUIRED_GOVERNANCE_EXACT.items():
        assert gate["governance"][key] == val
    consts = gate["shared_campaign_constants"]
    assert consts["c_weyl_exact"] == "73/30"
    assert consts["a_euler_exact"] == "253/90"
    assert consts["str_a0_sm48_exact"] == -68
    assert consts["wave25_a1c_pure_g2_signed_exact"] == "-3243/125"
    assert consts["wave25_a5_common_c1_exact"] == "2801/100"


def test_blueprint_verified_verdict_path() -> None:
    res = classify_verdict(_base_evidence())
    assert res["verdict"] == "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED"
    assert res["survivor_count"] == 0
    assert res["survivor_ids"] == []
    assert res["inconsistency_reasons"] == []
    assert res["gate_histogram"]["G5"]["FAIL"] == 16


def test_constructive_survivor_verdict_path() -> None:
    ev = _base_evidence()
    ev["paradigm_matrix"][3]["gates"] = {g: "PASS" for g in EXPECTED_GATE_IDS}
    res = classify_verdict(ev)
    assert res["verdict"] == "TOE_CONSTRUCTIVE_SURVIVOR_FOUND"
    assert res["survivor_count"] == 1
    assert res["survivor_ids"] == ["P04"]


@pytest.mark.parametrize(
    "flag_name",
    [
        "p1_all_16_paradigms_ingested_from_disk",
        "p2_shared_constants_zero_contradictions",
        "p2_cross_wave_lean_audit_verified",
        "p3_escape_blueprint_and_3_doors_formalized",
        "p4_wave25_link1_floor_verified",
        "p4_crosscheck_and_lean_verified",
    ],
)
def test_inconsistent_ledger_when_any_required_flag_false(flag_name: str) -> None:
    ev = _base_evidence()
    ev[flag_name] = False
    res = classify_verdict(ev)
    assert res["verdict"] == "INCONSISTENT_LEDGER"
    assert len(res["inconsistency_reasons"]) >= 1


def test_inconsistent_ledger_on_short_matrix_or_bad_status() -> None:
    ev = _base_evidence()
    ev["paradigm_matrix"] = ev["paradigm_matrix"][:-1]
    res = classify_verdict(ev)
    assert res["verdict"] == "INCONSISTENT_LEDGER"

    ev2 = _base_evidence()
    ev2["paradigm_matrix"][0]["gates"]["G1"] = "MAYBE"
    res2 = classify_verdict(ev2)
    assert res2["verdict"] == "INCONSISTENT_LEDGER"

    ev3 = _base_evidence()
    ev3["escape_doors"] = ev3["escape_doors"][:-1]
    res3 = classify_verdict(ev3)
    assert res3["verdict"] == "INCONSISTENT_LEDGER"


@pytest.mark.parametrize(
    "bad_key,bad_val",
    [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_global_verdict", "LINK1-PASS"),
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
def test_governance_fail_closed(bad_key: str, bad_val: object) -> None:
    gov = _valid_governance()
    gov[bad_key] = bad_val
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_quarantine_fail_closed() -> None:
    for bad_commit in QUARANTINED_COMMITS:
        gov = _valid_governance()
        gov["quarantine_exit_codes"][bad_commit] = 0
        with pytest.raises(ValueError):
            validate_governance(gov)

    gov2 = _valid_governance()
    gov2["quarantine_exit_codes"].pop(QUARANTINED_COMMITS[0])
    with pytest.raises(ValueError):
        validate_governance(gov2)


def test_strict_type_checks() -> None:
    ev = _base_evidence()
    ev["p1_all_16_paradigms_ingested_from_disk"] = 1
    with pytest.raises(TypeError):
        classify_verdict(ev)

    with pytest.raises(TypeError):
        classify_verdict("not_a_dict")  # type: ignore[arg-type]

    ev_missing = copy.deepcopy(_base_evidence())
    del ev_missing["governance"]
    with pytest.raises(ValueError):
        classify_verdict(ev_missing)
