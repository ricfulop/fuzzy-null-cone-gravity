"""Task-0 Frozen Unit Tests for design_gate.json & verdict.py (Wave 29 Track W29-NS)."""

from __future__ import annotations

import copy
from pathlib import Path
import pytest

import verdict as V

HERE = Path(__file__).resolve().parent


def _base_obstruction_payloads() -> tuple[dict, dict, dict, dict, dict]:
    p1 = {
        "mpmath_dps": 120,
        "all_three_10d_strings_audited": True,
        "so16_modular_integral_positive": True,
        "freund_rubin_vacua_audited": True,
        "dudas_mourad_singularities_verified": True,
        "veff_4d_casimir_flux_audited": True,
        "controlled_weak_coupling_4d_ds_survivor_count": 0,
        "all_static_4d_ds_obstructed": True,
    }
    p2 = {
        "mpmath_dps": 120,
        "all_sm_families_audited": True,
        "two_loop_cc_restoration_audited": True,
        "tachyon_and_moduli_stab_audited": True,
        "higgs_hierarchy_and_ky_audited": True,
        "stabilized_weak_coupling_ds_3gen_sm_survivor_count": 0,
        "zero_stabilized_ds_sm_survivors_verified": True,
    }
    p3 = {
        "mpmath_dps": 120,
        "bubble_of_nothing_audited": True,
        "brane_nucleation_audited": True,
        "day0_bounds_audited": True,
        "nonpert_stable_day0_survivor_count": 0,
        "instabilities_and_day0_obstructions_verified": True,
    }
    p4 = {
        "fabricated_proxy_spectrum_used": False,
        "w26_1_used": False,
        "link1_full_pass_granted": False,
        "wave25_digests_verified": True,
        "wave25_live_calibration_passed": True,
        "diagnostic_benchmarks_scored": True,
        "unified_survivor_count": 0,
        "unified_clears_link3": False,
        "unified_clears_link1_wave25": False,
        "link4_credit": "OPEN",
    }
    lean = {
        "lean_version": "Lean (version 4.36.0, arm64-apple-darwin24.6.0)",
        "imports_beyond_init": 0,
        "classical_choice_count": 0,
        "native_decide_count": 0,
        "sorry_count": 0,
        "warning_count": 0,
        "theorem_count": 20,
        "mutations_tested": 10,
        "mutations_rejected": 10,
        "build_succeeded": True,
    }
    return p1, p2, p3, p4, lean


def test_frozen_gate_schema_and_hygiene() -> None:
    gate = V.load_gate()
    assert gate["track_id"] == "wave29_NS_nonsusy_10d_strings_tadpole_sm"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert gate["compute_policy"]["remote_cloud_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_cloud_runs"] == 0
    assert gate["compute_policy"]["mpmath_dps_required"] == 120
    assert gate["strict_invariants"]["fabricated_proxy_spectrum_used"] is False
    assert gate["strict_invariants"]["w26_1_used"] is False
    assert gate["strict_invariants"]["link1_full_pass_granted"] is False
    assert len(gate["pinned_wave25_link1_references"]) == 4

    for fname in ("design_gate.json", "verdict.py", "test_gate.py"):
        raw = (HERE / fname).read_text(encoding="utf-8")
        assert V.check_text_hygiene(raw) == [], f"Hygiene failure in {fname}"


def test_strict_json_rejects_duplicates_and_nonfinite() -> None:
    with pytest.raises(ValueError, match="Duplicate JSON object key"):
        V.strict_json_loads('{"a": 1, "a": 2}')
    for bad in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}'):
        with pytest.raises(ValueError):
            V.strict_json_loads(bad)
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("nan")})


def test_verdict_obstruction_fires_cleanly() -> None:
    p1, p2, p3, p4, lean = _base_obstruction_payloads()
    res = V.reduce_verdict(p1, p2, p3, p4, lean)
    assert res["verdict"] == V.VERDICT_OBSTRUCTION
    assert res["errors"] == []
    assert res["unified_survivor_count"] == 0
    assert res["link4_credit"] == "OPEN"
    assert res["fabricated_proxy_spectrum_used"] is False
    assert res["w26_1_used"] is False
    assert res["link1_full_pass_granted"] is False


def test_verdict_survivor_fires_cleanly() -> None:
    p1, p2, p3, p4, lean = _base_obstruction_payloads()
    p1["controlled_weak_coupling_4d_ds_survivor_count"] = 1
    p1["all_static_4d_ds_obstructed"] = False
    p2["stabilized_weak_coupling_ds_3gen_sm_survivor_count"] = 1
    p2["zero_stabilized_ds_sm_survivors_verified"] = False
    p3["nonpert_stable_day0_survivor_count"] = 1
    p3["instabilities_and_day0_obstructions_verified"] = False
    p4["unified_survivor_count"] = 1
    p4["unified_clears_link3"] = True
    p4["unified_clears_link1_wave25"] = True
    p4["link4_credit"] = "EARNED_DAY0_DERIVED"
    res = V.reduce_verdict(p1, p2, p3, p4, lean)
    assert res["verdict"] == V.VERDICT_SURVIVOR
    assert res["errors"] == []


@pytest.mark.parametrize(
    "mut_name,target_idx,key,val,expected_err",
    [
        ("fabricated_proxy_true", 3, "fabricated_proxy_spectrum_used", True, "p4_fabricated_proxy_spectrum_forbidden"),
        ("w26_1_used_true", 3, "w26_1_used", True, "p4_refuted_w26_1_used"),
        ("link1_full_pass_true", 3, "link1_full_pass_granted", True, "p4_link1_full_pass_granted_forbidden"),
        ("link4_credit_without_survivors", 3, "link4_credit", "EARNED_DAY0_DERIVED", "p4_link4_credit_granted_with_zero_survivors"),
        ("wave25_digests_unverified", 3, "wave25_digests_verified", False, "p4_wave25_digests_unverified"),
        ("p1_low_precision", 0, "mpmath_dps", 50, "p1_mpmath_dps_below_120"),
        ("p2_missing_2loop", 1, "two_loop_cc_restoration_audited", False, "p2_two_loop_cc_incomplete"),
        ("p3_missing_bon", 2, "bubble_of_nothing_audited", False, "p3_bon_incomplete"),
        ("lean_classical_choice", 4, "classical_choice_count", 1, "lean_classical_choice_forbidden"),
        ("lean_native_decide", 4, "native_decide_count", 1, "lean_native_decide_forbidden"),
        ("lean_sorry", 4, "sorry_count", 1, "lean_sorry_forbidden"),
        ("lean_external_import", 4, "imports_beyond_init", 1, "lean_external_imports_forbidden"),
        ("lean_too_few_mutations", 4, "mutations_rejected", 5, "lean_live_mutation_gate_failed"),
    ],
)
def test_fail_closed_adversarial_mutations(
    mut_name: str, target_idx: int, key: str, val: object, expected_err: str
) -> None:
    payloads = [copy.deepcopy(x) for x in _base_obstruction_payloads()]
    payloads[target_idx][key] = val
    res = V.reduce_verdict(*payloads)
    assert res["verdict"] == V.VERDICT_HOLD, f"{mut_name} failed to hold!"
    assert expected_err in res["errors"], f"{mut_name} missing {expected_err}: {res['errors']}"


def test_cross_pillar_inconsistency_fails_closed() -> None:
    p1, p2, p3, p4, lean = _base_obstruction_payloads()
    p1["controlled_weak_coupling_4d_ds_survivor_count"] = 1
    p1["all_static_4d_ds_obstructed"] = False
    res = V.reduce_verdict(p1, p2, p3, p4, lean)
    assert res["verdict"] == V.VERDICT_HOLD
    assert "inconsistent_cross_pillar_survivor_accounting" in res["errors"]
