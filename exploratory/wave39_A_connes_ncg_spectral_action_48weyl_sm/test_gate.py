"""Frozen Task-0 unit tests for Wave 39 Track W39-A verdict and design gate."""
from __future__ import annotations

import copy
import json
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


def _base_valid_pillar1() -> dict:
    return {
        "finite_triple_ko6_order0_order1_verified": True,
        "unimodularity_exact_sm_hypercharges_verified": True,
        "seeley_dewitt_a0_a2_a4_exact_match_ccm": True,
        "internal_spectral_torsion_nonvanishing_verified": True,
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
        "pillar1": _base_valid_pillar1(),
        "pillar2": {
            "minimal_sm_gauge_unification_triangle_mismatch": False,
            "minimal_ccm_higgs_mass_excluded_without_extra_scalar": False,
            "bl_spectral_symmetry_breaking_obstructed": False,
            "weyl_squared_subplanckian_ghost_or_tachyon_obstructed": False,
            "quartic_cc_overshoot_and_zero_ir_screening": False,
        },
        "pillar3": {
            "lorentzian_bosonic_spectral_action_constructed": True,
            "nonlocal_entire_cutoff_hits_dispersion_or_tachyon_wall": False,
            "nonperturbative_lorentzian_qg_path_integral_constructed": True,
        },
        "pillar4": _base_valid_pillar4(),
    }


def _obstruction_evidence() -> dict:
    return {
        "governance": _base_valid_governance(),
        "pillar1": _base_valid_pillar1(),
        "pillar2": {
            "minimal_sm_gauge_unification_triangle_mismatch": True,
            "minimal_ccm_higgs_mass_excluded_without_extra_scalar": True,
            "bl_spectral_symmetry_breaking_obstructed": True,
            "weyl_squared_subplanckian_ghost_or_tachyon_obstructed": True,
            "quartic_cc_overshoot_and_zero_ir_screening": True,
        },
        "pillar3": {
            "lorentzian_bosonic_spectral_action_constructed": False,
            "nonlocal_entire_cutoff_hits_dispersion_or_tachyon_wall": True,
            "nonperturbative_lorentzian_qg_path_integral_constructed": False,
        },
        "pillar4": _base_valid_pillar4(),
    }


def test_design_gate_schema_and_strict_json() -> None:
    raw = GATE_PATH.read_text(encoding="utf-8")
    gate = load_design_gate(GATE_PATH)
    json.dumps(gate, allow_nan=False)
    assert gate["track"] == "W39-A"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert len(gate["quarantined_commits"]) == 3
    assert (
        len(
            gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"][
                "pinned_wave25_files"
            ]
        )
        == 5
    )
    assert ("/Us" + "ers/") not in raw
    assert ("o" + "r" + "x") not in raw.lower()


def test_all_three_verdicts_are_reachable() -> None:
    res_con = evaluate_verdict(_constructive_evidence())
    assert res_con["verdict"] == CONSTRUCTIVE
    assert res_con["integrity_passed"] is True
    assert res_con["obstruction_reasons"] == []
    assert res_con["open_gaps"] == []

    res_obs = evaluate_verdict(_obstruction_evidence())
    assert res_obs["verdict"] == OBSTRUCTION
    assert res_obs["integrity_passed"] is True
    assert len(res_obs["obstruction_reasons"]) == 3
    assert len(res_obs["open_gaps"]) == 3

    ev_hold = _constructive_evidence()
    ev_hold["pillar3"]["nonperturbative_lorentzian_qg_path_integral_constructed"] = False
    res_hold = evaluate_verdict(ev_hold)
    assert res_hold["verdict"] == HOLD
    assert res_hold["integrity_passed"] is True
    assert "P3_no_nonperturbative_lorentzian_qg_path_integral" in res_hold["open_gaps"]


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
        ("governance", "quarantine_all_non_ancestors", False, "quarantined_commit_ancestor_detected"),
        ("pillar1", "finite_triple_ko6_order0_order1_verified", False, "pillar1_finite_spectral_triple_not_verified"),
        ("pillar1", "unimodularity_exact_sm_hypercharges_verified", False, "pillar1_unimodularity_hypercharges_not_verified"),
        ("pillar1", "seeley_dewitt_a0_a2_a4_exact_match_ccm", False, "pillar1_seeley_dewitt_a0_a2_a4_not_verified"),
        ("pillar4", "wave25_all_5_sha256_and_fractions_verified", False, "wave25_pinned_floor_not_verified"),
        ("pillar4", "crosscheck_zero_local_imports_and_pass", False, "independent_crosscheck_not_verified"),
        ("pillar4", "lean_pure_init_verified", False, "lean_pure_init_certificate_not_verified"),
        ("pillar4", "lean_theorem_count", 9, "lean_theorem_count_below_minimum"),
        ("pillar4", "lean_live_mutations_rejected", 7, "lean_live_mutations_below_minimum"),
        ("pillar4", "lean_warnings", 1, "lean_warnings_nonzero"),
        ("pillar4", "lean_forbidden_tokens", 1, "lean_forbidden_tokens_nonzero"),
    ],
)
def test_fail_closed_integrity_gates(
    section: str, key: str, bad_val: object, expected_tag: str
) -> None:
    ev = _obstruction_evidence()
    ev[section][key] = bad_val
    res = evaluate_verdict(ev)
    assert res["verdict"] == HOLD
    assert res["integrity_passed"] is False
    assert expected_tag in res["integrity_failures"]


def test_malformed_and_nonfinite_inputs_rejected() -> None:
    ev = _constructive_evidence()
    ev_nan = copy.deepcopy(ev)
    ev_nan["extra_metric"] = float("nan")
    with pytest.raises(ValueError, match="Non-finite"):
        evaluate_verdict(ev_nan)

    ev_inf = copy.deepcopy(ev)
    ev_inf["extra_metric"] = float("inf")
    with pytest.raises(ValueError, match="Non-finite"):
        evaluate_verdict(ev_inf)

    ev_missing = copy.deepcopy(ev)
    del ev_missing["pillar2"]
    with pytest.raises(ValueError, match="Missing required evidence section"):
        evaluate_verdict(ev_missing)

    ev_badtype = copy.deepcopy(ev)
    ev_badtype["pillar4"]["lean_theorem_count"] = True
    with pytest.raises(ValueError, match="Missing or non-integer"):
        evaluate_verdict(ev_badtype)
