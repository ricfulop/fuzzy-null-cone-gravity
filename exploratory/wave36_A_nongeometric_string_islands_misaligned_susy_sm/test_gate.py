"""Frozen Task-0 gate unit tests and live adversarial mutation battery for W36-A."""

from __future__ import annotations

import copy
from typing import Any

import pytest

import verdict as V


def _make_base_link1(gate: dict[str, Any]) -> dict[str, Any]:
    verified = {}
    for key, spec in gate["pinned_wave25_link1_files"].items():
        verified[key] = {
            "path": spec["path"],
            "sha256": spec["sha256"],
            "exact_fraction_checks_passed": True,
        }
    return {
        "all_5_files_verified": True,
        "verified_files": verified,
    }


def _make_obstructed_candidate(cid: str, code: str = "NONZERO_NB_MINUS_NF_STRING_SCALE_CC") -> dict[str, Any]:
    return {
        "candidate_id": cid,
        "control_classification": "physical",
        "mechanism_in_model": True,
        "status": "OBSTRUCTED",
        "n_geom_moduli": 0,
        "modular_invariance_ok": True,
        "modular_invariance_rel_err": 1e-28,
        "level_matched": True,
        "tachyon_free": True,
        "v1_pointwise_zero": False,
        "v1_over_mp4": 3.13e-2,
        "two_loop_v2_suppressed": False,
        "sm_gauge_group": False,
        "chiral_generations": 0,
        "no_light_exotics": False,
        "qcd_asymptotically_free": False,
        "vacuum_class": "RUNAWAY",
        "dilaton_stabilized_min": False,
        "g_s": 0.5,
        "lambda_min_mass2": -1.0,
        "fifth_force_and_kk_pass": False,
        "obstruction_codes": [code],
    }


def _make_passing_candidate(cid: str) -> dict[str, Any]:
    return {
        "candidate_id": cid,
        "control_classification": "physical",
        "mechanism_in_model": True,
        "status": "PASS_ALL",
        "n_geom_moduli": 0,
        "modular_invariance_ok": True,
        "modular_invariance_rel_err": 1e-30,
        "level_matched": True,
        "tachyon_free": True,
        "v1_pointwise_zero": False,
        "v1_over_mp4": 1e-122,
        "two_loop_v2_suppressed": True,
        "sm_gauge_group": True,
        "chiral_generations": 3,
        "no_light_exotics": True,
        "qcd_asymptotically_free": True,
        "vacuum_class": "DS",
        "dilaton_stabilized_min": True,
        "g_s": 0.25,
        "lambda_min_mass2": 1e-6,
        "fifth_force_and_kk_pass": True,
        "obstruction_codes": [],
    }


def _make_full_obstructed_payload(gate: dict[str, Any]) -> dict[str, Any]:
    return {
        "honesty_floor": copy.deepcopy(gate["honesty_floor_required"]),
        "link1_floor": _make_base_link1(gate),
        "candidates": [
            _make_obstructed_candidate(cid) for cid in gate["pre_registered_candidates"]
        ],
    }


def test_gate_loads_and_schema_frozen() -> None:
    gate = V.load_gate()
    assert gate["frozen"] is True
    assert gate["track"] == "W36-A"
    assert gate["verdict_enum"] == list(V.ALLOWED_VERDICTS)
    assert len(gate["pinned_wave25_link1_files"]) == 5
    assert len(gate["pre_registered_candidates"]) == 11
    assert len(gate["quarantined_commits_must_not_be_ancestors"]) == 3


def test_all_obstructed_yields_scoped_obstruction() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    res = V.evaluate_verdict(payload, gate)
    assert res["verdict"] == V.VERDICT_OBSTRUCTION
    assert res["passing_candidates"] == []
    assert res["open_gap_candidates"] == []
    assert len(res["obstructed_candidates"]) == len(gate["pre_registered_candidates"])


def test_single_passing_candidate_yields_constructive() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][0] = _make_passing_candidate(gate["pre_registered_candidates"][0])
    res = V.evaluate_verdict(payload, gate)
    assert res["verdict"] == V.VERDICT_CONSTRUCTIVE
    assert res["passing_candidates"] == [gate["pre_registered_candidates"][0]]


def test_open_gap_without_pass_yields_hold() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][2]["status"] = "OPEN_GAP"
    payload["candidates"][2]["obstruction_codes"] = ["UNCLOSED_IN_SCOPE_GAP"]
    res = V.evaluate_verdict(payload, gate)
    assert res["verdict"] == V.VERDICT_HOLD
    assert res["open_gap_candidates"] == [gate["pre_registered_candidates"][2]]


# --- Live Adversarial Mutation Battery (18 distinct mutations) ---


def test_mut01_reject_nan_json() -> None:
    with pytest.raises(V.GateValidationError):
        V.strict_json_loads('{"x": NaN}')


def test_mut02_reject_infinity_json() -> None:
    with pytest.raises(V.GateValidationError):
        V.strict_json_loads('{"x": Infinity}')


def test_mut03_reject_missing_preregistered_candidate() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"].pop()
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut04_reject_duplicate_candidate_id() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"].append(copy.deepcopy(payload["candidates"][0]))
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut05_reject_forged_link1_full_pass() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["honesty_floor"]["link1_full_pass"] = True
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut06_reject_forged_gate5_credit() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["honesty_floor"]["gate5_credit"] = "CLOSED"
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut07_reject_fabricated_proxy_spectrum() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["honesty_floor"]["fabricated_proxy_spectrum_used"] = True
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut08_reject_link1_sha_tamper() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["link1_floor"]["verified_files"]["A5_c3"]["sha256"] = "0" * 64
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut09_reject_link1_fraction_check_false() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["link1_floor"]["verified_files"]["A2d_S4"]["exact_fraction_checks_passed"] = False
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut10_reject_pass_with_nonzero_geom_moduli() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["n_geom_moduli"] = 1
    assert V.candidate_passes_all_gates(cand, gate) is False
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][0] = cand
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut11_reject_pass_with_strong_coupling_gs_ge_1() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["g_s"] = 1.0
    assert V.candidate_passes_all_gates(cand, gate) is False
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][0] = cand
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut12_reject_pass_with_ads_vacuum() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["vacuum_class"] = "ADS"
    assert V.candidate_passes_all_gates(cand, gate) is False
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][0] = cand
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)


def test_mut13_reject_pass_with_nonpositive_hessian() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["lambda_min_mass2"] = 0.0
    assert V.candidate_passes_all_gates(cand, gate) is False


def test_mut14_reject_pass_with_unsuppressed_v1() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["v1_over_mp4"] = 1e-60
    assert V.candidate_passes_all_gates(cand, gate) is False


def test_mut15_reject_pass_with_unsuppressed_v2() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["two_loop_v2_suppressed"] = False
    assert V.candidate_passes_all_gates(cand, gate) is False


def test_mut16_reject_pass_with_wrong_generation_count() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["chiral_generations"] = 4
    assert V.candidate_passes_all_gates(cand, gate) is False


def test_mut17_reject_pass_with_ir_free_qcd() -> None:
    gate = V.load_gate()
    cand = _make_passing_candidate(gate["pre_registered_candidates"][0])
    cand["qcd_asymptotically_free"] = False
    assert V.candidate_passes_all_gates(cand, gate) is False


def test_mut18_reject_inconsistent_v1_zero_flag() -> None:
    gate = V.load_gate()
    payload = _make_full_obstructed_payload(gate)
    payload["candidates"][0]["v1_pointwise_zero"] = True
    payload["candidates"][0]["v1_over_mp4"] = 1e-3
    with pytest.raises(V.GateValidationError):
        V.evaluate_verdict(payload, gate)
