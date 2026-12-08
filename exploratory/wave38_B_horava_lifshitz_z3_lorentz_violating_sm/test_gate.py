"""Frozen Task-0 unit tests for Wave 38 Track W38-B verdict and design gate."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import pytest

from verdict import (
    CONSTRUCTIVE,
    GATE_PATH,
    HOLD,
    OBSTRUCTION,
    VALID_VERDICTS,
    evaluate_verdict,
    load_design_gate,
)


def _base_valid_governance() -> dict:
    return {
        "baseline_commit": "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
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
        "quarantine_all_non_ancestors": True,
    }


def _base_valid_pillar4() -> dict:
    return {
        "wave25_all_5_sha256_and_fractions_verified": True,
        "crosscheck_zero_local_imports_and_pass": True,
        "lean_pure_init_verified": True,
        "lean_theorem_count": 14,
        "lean_live_mutations_rejected": 10,
        "lean_warnings": 0,
        "lean_forbidden_tokens": 0,
    }


def _constructive_evidence() -> dict:
    return {
        "governance": _base_valid_governance(),
        "pillar1": {
            "projectable_ir_gradient_instability_all_unitary_lambda": True,
            "projectable_gr_limit_obstructed": True,
            "khronometric_post_gw170817_surviving_ir_window": True,
            "khronometric_universal_lifshitz_scale_excluded": False,
            "khronometric_perturbative_uv_renormalization_proved": True,
        },
        "pillar2": {
            "quadratic_shift_percolation_obstructs_naive_scale_separation": False,
            "mixed_derivative_fix_triggers_uninvited_guest": False,
            "sm48_perturbative_rg_insufficient_for_lv_bounds": False,
            "susy_and_strong_dynamics_repairs_obstructed_or_unconstructed": False,
        },
        "pillar3": {
            "chiral_sm48_anomalies_preserved_at_odd_z3": True,
            "z3_matter_gauge_or_2loop_lv_obstructed": False,
            "vacuum_energy_sextic_and_zero_cc_screening": False,
            "superluminal_z3_incompatible_with_a5_relativistic_dispersion": False,
        },
        "pillar4": _base_valid_pillar4(),
    }


def _obstruction_evidence() -> dict:
    return {
        "governance": _base_valid_governance(),
        "pillar1": {
            "projectable_ir_gradient_instability_all_unitary_lambda": True,
            "projectable_gr_limit_obstructed": True,
            "khronometric_post_gw170817_surviving_ir_window": True,
            "khronometric_universal_lifshitz_scale_excluded": True,
            "khronometric_perturbative_uv_renormalization_proved": False,
        },
        "pillar2": {
            "quadratic_shift_percolation_obstructs_naive_scale_separation": True,
            "mixed_derivative_fix_triggers_uninvited_guest": True,
            "sm48_perturbative_rg_insufficient_for_lv_bounds": True,
            "susy_and_strong_dynamics_repairs_obstructed_or_unconstructed": True,
        },
        "pillar3": {
            "chiral_sm48_anomalies_preserved_at_odd_z3": True,
            "z3_matter_gauge_or_2loop_lv_obstructed": True,
            "vacuum_energy_sextic_and_zero_cc_screening": True,
            "superluminal_z3_incompatible_with_a5_relativistic_dispersion": True,
        },
        "pillar4": _base_valid_pillar4(),
    }


def test_design_gate_schema_and_strict_json() -> None:
    raw = GATE_PATH.read_text(encoding="utf-8")
    gate = load_design_gate(GATE_PATH)
    # Re-serialize strictly to guarantee RFC-8259 compliance
    json.dumps(gate, allow_nan=False)
    assert gate["track"] == "W38-B"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert len(gate["quarantined_commits"]) == 3
    assert len(gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]) == 5
    assert ("/Us" + "ers/") not in raw


def test_all_three_verdicts_are_reachable() -> None:
    res_con = evaluate_verdict(_constructive_evidence())
    assert res_con["verdict"] == CONSTRUCTIVE
    assert res_con["integrity_passed"] is True
    assert res_con["obstruction_reasons"] == []

    res_obs = evaluate_verdict(_obstruction_evidence())
    assert res_obs["verdict"] == OBSTRUCTION
    assert res_obs["integrity_passed"] is True
    assert len(res_obs["obstruction_reasons"]) == 3

    # Open proof gap without proved obstructions -> HOLD_EXACT_OPEN_GAP
    ev_hold = _constructive_evidence()
    ev_hold["pillar1"]["khronometric_perturbative_uv_renormalization_proved"] = False
    res_hold = evaluate_verdict(ev_hold)
    assert res_hold["verdict"] == HOLD
    assert res_hold["integrity_passed"] is True
    assert len(res_hold["open_gaps"]) >= 1


@pytest.mark.parametrize(
    "section,key,bad_val,expected_tag",
    [
        ("governance", "fabricated_proxy_spectrum_used", True, "fabricated_proxy_spectrum_forbidden"),
        ("governance", "link1_full_pass", True, "link1_full_pass_must_remain_false"),
        ("governance", "link3_full_pass", True, "link3_full_pass_must_remain_false"),
        ("governance", "link4_day0_pass", True, "link4_day0_pass_must_remain_false"),
        ("governance", "gate5_credit", "CLOSED", "gate5_credit_must_remain_OPEN"),
        ("governance", "remote_cloud_spend_usd", 1, "remote_cloud_spend_must_be_zero"),
        ("governance", "tracked_cloud_runs", 1, "tracked_cloud_runs_must_be_zero"),
        ("governance", "quarantine_all_non_ancestors", False, "quarantined_commit_ancestor_breach"),
        ("pillar4", "wave25_all_5_sha256_and_fractions_verified", False, "wave25_pinned_floor_not_verified"),
        ("pillar4", "crosscheck_zero_local_imports_and_pass", False, "independent_crosscheck_not_verified"),
        ("pillar4", "lean_pure_init_verified", False, "lean_pure_init_not_verified"),
        ("pillar4", "lean_theorem_count", 9, "lean_theorem_count_below_floor"),
        ("pillar4", "lean_live_mutations_rejected", 7, "lean_live_mutations_below_floor"),
        ("pillar4", "lean_warnings", 1, "lean_nonzero_warnings"),
        ("pillar4", "lean_forbidden_tokens", 1, "lean_forbidden_tokens_present"),
    ],
)
def test_governance_and_pillar4_breaches_fail_closed_to_hold(
    section: str, key: str, bad_val: object, expected_tag: str
) -> None:
    ev = copy.deepcopy(_obstruction_evidence())
    ev[section][key] = bad_val
    res = evaluate_verdict(ev)
    assert res["verdict"] == HOLD
    assert res["integrity_passed"] is False
    assert expected_tag in res["integrity_failures"]


def test_non_finite_and_missing_keys_raise_value_error() -> None:
    ev_nan = _obstruction_evidence()
    ev_nan["extra_metric"] = float("nan")
    with pytest.raises(ValueError, match="Non-finite"):
        evaluate_verdict(ev_nan)

    ev_inf = _obstruction_evidence()
    ev_inf["extra_metric"] = float("inf")
    with pytest.raises(ValueError, match="Non-finite"):
        evaluate_verdict(ev_inf)

    ev_missing = _obstruction_evidence()
    del ev_missing["pillar2"]["mixed_derivative_fix_triggers_uninvited_guest"]
    with pytest.raises(ValueError, match="Missing or non-boolean"):
        evaluate_verdict(ev_missing)


def test_no_banned_acronym_in_task0_files() -> None:
    banned = "o" + "r" + "x"
    base = Path(__file__).resolve().parent
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py"):
        text = (base / fname).read_text(encoding="utf-8").lower()
        assert banned not in text, f"Banned token found in {fname}"
