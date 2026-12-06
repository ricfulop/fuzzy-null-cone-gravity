"""Frozen Task-0 Governance Tests for Wave 28 Track W28-B2.

Tests all 3 frozen verdict pathways, fail-closed proxy/verification guards, strict RFC-8259
JSON enforcement, and design_gate.json schema/hygiene integrity.

This file is frozen at Task 0 and MUST remain byte-identical through final verification.
"""

from __future__ import annotations

from pathlib import Path
import pytest

import verdict as V

HERE = Path(__file__).resolve().parent
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
USER_HOME_PREFIX = chr(47) + "Users" + chr(47)


def _base_obstruction_grades() -> dict[str, str]:
    return {
        "P1_vacuum_reaudit": "PARTIAL_BULK_CLEAR_BDGL_AND_CONTROL_OBSTRUCTED",
        "P2_axiverse_cosmology": "BIFURCATED_SMALL_W0_CMP_KILL_MOD_W0_HIGH_CC_NO_QCD_AXION",
        "P3_chiral_sm_audit": "OBSTRUCTED_CHIRAL_SM_NOGO_AND_ZERO_TADPOLE",
        "P4_link1_eft_gate": "DIAGNOSTIC_EFT_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS",
        "V1_crosscheck_and_lean": "PASS",
        "V2_repro_figures_hygiene": "PASS",
    }


def _base_survivor_grades() -> dict[str, str]:
    return {
        "P1_vacuum_reaudit": "PASS_CONTROLLED_DS_WITH_BDGL_AND_SB",
        "P2_axiverse_cosmology": "PASS_COSMO_AXIVERSE_AND_REALISTIC_CC",
        "P3_chiral_sm_audit": "PASS_SAME_CY3_CHIRAL_SM",
        "P4_link1_eft_gate": "SURVIVES_LINK1_UNIFIED",
        "V1_crosscheck_and_lean": "PASS",
        "V2_repro_figures_hygiene": "PASS",
    }


def test_design_gate_schema_and_hygiene() -> None:
    gate = V.load_gate()
    assert gate["track_code"] == "W28-B2"
    assert gate["baseline_commit"] == "86058231da7fe02bdb454ce7ff76a36a8bbbe6a9"
    assert gate["quarantined_non_ancestors"] == ["c3c4dca", "a0a5f68", "417c8be"]
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert gate["frozen_physics_thresholds"]["forbid_fabricated_proxy_spectrum"] is True
    assert set(gate["verdict_classes"]) == {
        "SURVIVOR_LARGE_H11_PFV_KKLT",
        "SCOPED_OBSTRUCTION_LARGE_H11_PFV_KKLT",
        "HOLD_EXACT_OPEN_GAP",
    }
    assert len(gate["pinned_w26_1_sha256"]) == 7

    for name in ("design_gate.json", "verdict.py", "test_gate.py"):
        txt = (HERE / name).read_text(encoding="utf-8")
        assert BANNED_TOKEN not in txt.lower(), f"Banned token in {name}"
        assert USER_HOME_PREFIX not in txt, f"Hardcoded user home path in {name}"


def test_strict_rfc8259_json_rejects_bad_inputs() -> None:
    with pytest.raises(ValueError):
        V.strict_json_loads('{"a": 1, "a": 2}')
    for bad in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError):
            V.strict_json_loads(bad)
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("nan")})
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": [1.0, float("inf")]})


def test_verdict_scoped_obstruction_path() -> None:
    res = V.compute_verdict(
        _base_obstruction_grades(),
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res["verdict"] == "SCOPED_OBSTRUCTION_LARGE_H11_PFV_KKLT"
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_day0_pass_claimed"] is False
    assert res["gate_5_credit"] == "OPEN"


def test_verdict_survivor_path_link4_earned_vs_open() -> None:
    res_l4 = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=1,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_l4["verdict"] == "SURVIVOR_LARGE_H11_PFV_KKLT"
    assert res_l4["link3_full_pass_claimed"] is True
    assert res_l4["link4_day0_pass_claimed"] is True
    assert res_l4["gate_5_credit"] == "EARNED_DAY0_DERIVED"

    res_open = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_open["verdict"] == "SURVIVOR_LARGE_H11_PFV_KKLT"
    assert res_open["link3_full_pass_claimed"] is True
    assert res_open["link4_day0_pass_claimed"] is False
    assert res_open["gate_5_credit"] == "OPEN"


def test_verdict_fail_closed_hold_guards() -> None:
    # Fabricated proxy forces fail-closed HOLD_EXACT_OPEN_GAP even if survivor grades passed
    res_fab = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=1,
        fabricated_proxy_spectrum_used=True,
    )
    assert res_fab["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert res_fab["link3_full_pass_claimed"] is False
    assert res_fab["link4_day0_pass_claimed"] is False
    assert res_fab["gate_5_credit"] == "OPEN"

    # Failed V1 or V2 forces fail-closed HOLD_EXACT_OPEN_GAP
    g_v1 = _base_obstruction_grades()
    g_v1["V1_crosscheck_and_lean"] = "FAIL"
    res_v1 = V.compute_verdict(
        g_v1,
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_v1["verdict"] == "HOLD_EXACT_OPEN_GAP"

    # Any OPEN pillar forces fail-closed HOLD_EXACT_OPEN_GAP
    g_open = _base_obstruction_grades()
    g_open["P3_chiral_sm_audit"] = "OPEN"
    res_open = V.compute_verdict(
        g_open,
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_open["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_verdict_rejects_inconsistent_counts_and_grades() -> None:
    with pytest.raises(ValueError):
        V.compute_verdict(
            _base_obstruction_grades(),
            unified_survivor_count=1,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
    with pytest.raises(ValueError):
        V.compute_verdict(
            _base_survivor_grades(),
            unified_survivor_count=1,
            link1_admissible_unified_count=2,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
    with pytest.raises(ValueError):
        bad = _base_obstruction_grades()
        bad["P1_vacuum_reaudit"] = "BOGUS_GRADE"
        V.compute_verdict(
            bad,
            unified_survivor_count=0,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
