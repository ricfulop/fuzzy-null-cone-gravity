"""Frozen Task-0 tests for Wave 37 Track W37-B design gate and verdict reducer."""

from __future__ import annotations

import json
import pathlib

import pytest

from verdict import (
    QUARANTINED_COMMITS,
    REQUIRED_BOOL_FLAGS,
    VALID_VERDICTS,
    classify_verdict,
    validate_governance,
)

TRACK_DIR = pathlib.Path(__file__).resolve().parent
GATE_PATH = TRACK_DIR / "design_gate.json"


def _base_governance() -> dict:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": {sha: 1 for sha in QUARANTINED_COMMITS},
    }


def _base_evidence(**overrides: bool) -> dict:
    ev = {
        "governance": _base_governance(),
        "p1_pure_gravity_reproduced": True,
        "p1_sm48_asqg_unitary_pole_free": False,
        "p1_sm48_asqg_obstructed": False,
        "p2_idg_sm48_causal_dispersive_viable": False,
        "p2_idg_obstructed": False,
        "p3_nonlocal_fy_and_cc_vise_closed": False,
        "p3_fy_or_cc_vise_obstructed": False,
        "p4_wave25_link1_floor_verified": True,
        "open_construction_gaps_remain": True,
    }
    ev.update(overrides)
    return ev


def test_design_gate_schema_and_pinned_constants() -> None:
    raw = GATE_PATH.read_text(encoding="utf-8")
    gate = json.loads(raw)
    assert gate["schema_version"] == "w37b-design-gate-v1"
    assert gate["track"] == "W37-B"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert tuple(gate["quarantined_commits"]) == QUARANTINED_COMMITS

    gov = gate["governance"]
    assert gov["fabricated_proxy_spectrum_used"] is False
    assert gov["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gov["link1_full_pass"] is False
    assert gov["link3_full_pass"] is False
    assert gov["link4_day0_pass"] is False
    assert gov["gate5_credit"] == "OPEN"
    assert gov["remote_cloud_spend_usd"] == 0
    assert gov["tracked_cloud_runs"] == 0
    assert "ab0ae252" in gov["excluded_refuted_commits"]
    assert gov["unaudited_candidate_tags"]["2d7ad976"] == "W26-1R_UNAUDITED_CANDIDATE"

    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]
    assert set(pinned.keys()) == {"A5_c3", "A5_c4", "A1c_e3", "A2d_s4", "A3g_g2"}
    for entry in pinned.values():
        assert len(entry["sha256"]) == 64


def test_constructive_asqg_verdict_reachable() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_sm48_asqg_unitary_pole_free=True,
            p2_idg_obstructed=True,
            p3_nonlocal_fy_and_cc_vise_closed=True,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_FORM_FACTOR_QG_CANDIDATE"
    assert res["asqg_host_viable"] is True
    assert res["matter_cc_viable"] is True


def test_constructive_idg_verdict_reachable() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_sm48_asqg_obstructed=True,
            p2_idg_sm48_causal_dispersive_viable=True,
            p3_nonlocal_fy_and_cc_vise_closed=True,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_FORM_FACTOR_QG_CANDIDATE"
    assert res["idg_host_viable"] is True
    assert res["matter_cc_viable"] is True


def test_hold_open_gap_verdict_reachable() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_sm48_asqg_unitary_pole_free=True,
            p2_idg_obstructed=True,
            p3_nonlocal_fy_and_cc_vise_closed=False,
            p3_fy_or_cc_vise_obstructed=False,
            open_construction_gaps_remain=True,
        )
    )
    assert res["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_scoped_obstruction_both_hosts_verdict_reachable() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_sm48_asqg_obstructed=True,
            p2_idg_obstructed=True,
            p3_fy_or_cc_vise_obstructed=True,
            open_construction_gaps_remain=True,
        )
    )
    assert res["verdict"] == "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG"
    assert len(res["obstruction_reasons"]) == 3


def test_scoped_obstruction_p3_alone_blocks_constructive() -> None:
    res = classify_verdict(
        _base_evidence(
            p1_sm48_asqg_unitary_pole_free=True,
            p2_idg_obstructed=True,
            p3_fy_or_cc_vise_obstructed=True,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG"


@pytest.mark.parametrize(
    "pos_key,neg_key",
    [
        ("p1_sm48_asqg_unitary_pole_free", "p1_sm48_asqg_obstructed"),
        ("p2_idg_sm48_causal_dispersive_viable", "p2_idg_obstructed"),
        ("p3_nonlocal_fy_and_cc_vise_closed", "p3_fy_or_cc_vise_obstructed"),
    ],
)
def test_contradictory_flags_rejected(pos_key: str, neg_key: str) -> None:
    with pytest.raises(ValueError, match="Contradictory"):
        classify_verdict(_base_evidence(**{pos_key: True, neg_key: True}))


def test_fail_closed_governance_and_quarantine_checks() -> None:
    for key, bad_val in [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("remote_cloud_spend_usd", 1),
        ("tracked_cloud_runs", 1),
        ("link1_global_verdict", "LINK1-PASS"),
    ]:
        gov = _base_governance()
        gov[key] = bad_val
        with pytest.raises(ValueError, match="Governance invariant violated"):
            validate_governance(gov)

    gov_q = _base_governance()
    gov_q["quarantine_exit_codes"][QUARANTINED_COMMITS[0]] = 0
    with pytest.raises(ValueError, match="exit code 1"):
        validate_governance(gov_q)


def test_fail_closed_without_wave25_floor_and_non_bool() -> None:
    with pytest.raises(ValueError, match="Wave 25 Link-1 floor"):
        classify_verdict(_base_evidence(p4_wave25_link1_floor_verified=False))

    for key in REQUIRED_BOOL_FLAGS:
        ev = _base_evidence()
        ev[key] = 1  # strict bool required, int rejected
        with pytest.raises(TypeError, match="strict bool"):
            classify_verdict(ev)
