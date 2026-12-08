"""Frozen Task-0 unit tests for Wave 33 Track W33-A fail-closed verdict gate."""

from __future__ import annotations

import copy
import math
from typing import Any, Dict

import pytest

from verdict import (
    VERDICT_CONSTRUCTIVE_VIABLE,
    VERDICT_HOLD,
    VERDICT_SCOPED_OBSTRUCTION,
    assert_strict_json_value,
    evaluate_verdict,
    load_design_gate,
)


def _make_base_bundle(gate: Dict[str, Any], viable: bool = False) -> Dict[str, Any]:
    pins = {k: True for k in gate["wave25_link1_pins"]}
    q_rcs = {c: 1 for c in gate["quarantined_commits"]}

    def _pillar(name: str) -> Dict[str, Any]:
        req = {k: True for k in gate["pillar_gates"][name]["required_checks"]}
        return {
            "execution_ok": True,
            "mpmath_dps": 120,
            "checks": req,
            "status": "CLEAR" if viable else "SCOPED_OBSTRUCTION",
            "toe_clear": viable,
            "scoped_obstruction_proven": not viable,
        }

    def _cand(cid: str, role: str, ok: bool) -> Dict[str, Any]:
        return {
            "id": cid,
            "role": role,
            "p1_saddle_and_concave_entropy_ok": ok,
            "p1_neff_and_collider_ok": ok,
            "p2_simultaneous_lambda_lhc_higgs_holo_ok": ok,
            "p3_phase_transitions_and_2loop_ok": ok,
            "p4_inflation_bbn_cmb_desi_link1_ok": ok,
            "unitary_local_uv_formulation_exists": ok,
            "p2_lhc_cutoff_GeV": 20000.0 if ok else 9.44e-12,
            "p2_higgs_correction_ratio": 0.05 if ok else 466.0,
            "p2_cardinality_over_sgh": 0.9 if ok else 4.83e60,
            "p4_delta_neff": 0.05 if ok else 1.63,
            "p4_cmb_r_sigma": 0.5 if ok else 40.0,
            "obstruction_gates": [] if ok else ["vise_cutoff_or_higgs"],
        }

    cands = [
        _cand("baseline_sm_45weyl", "baseline", False),
        _cand("repair_r1_graviton_horizon", "constructive_repair", False),
        _cand("repair_r2_holographic_depleted_dos", "constructive_repair", False),
        _cand("repair_r3_bosonic_dark_sector", "constructive_repair", viable),
    ]

    return {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "w26_1_ab0ae252_dependency_used": False,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "banned_token_hits": 0,
            "home_path_leak_hits": 0,
            "baseline_commit": gate["baseline_commit"],
            "quarantined_commit_exit_codes": q_rcs,
            "task0_freeze_verified": True,
        },
        "wave25_link1_integrity": {
            "pin_matches": pins,
            "live_sm_positivity_pass": True,
            "live_negative_control_rejected": True,
        },
        "pillar1": _pillar("pillar1"),
        "pillar2": _pillar("pillar2"),
        "pillar3": _pillar("pillar3"),
        "pillar4": _pillar("pillar4"),
        "candidate_evaluations": cands,
        "independent_crosscheck": {
            "passed": True,
            "ast_zero_local_imports": True,
            "checks_passed": 18,
            "checks_total": 18,
            "max_rel_err": 1e-15,
        },
        "lean4_certificate": {
            "build_ok": True,
            "pure_init_no_mathlib": True,
            "warnings": 0,
            "sorry_count": 0,
            "native_decide_count": 0,
            "classical_choice_used": False,
            "theorem_count": 18,
            "mutations_total": 8,
            "mutations_rejected": 8,
            "mutations_escaped": 0,
        },
        "figures_and_hygiene": {
            "figure_count": 2,
            "all_png_ge_300dpi": True,
            "all_pdf_arial_only": True,
            "strict_rfc8259_json": True,
        },
        "open_corners": [
            "Non-perturbative Lorentzian unitary realization of scale-dependent DOS depletion remains unconstructed."
        ],
    }


def test_design_gate_valid_and_enum_exact() -> None:
    gate = load_design_gate()
    assert gate["verdict_enum"] == [
        VERDICT_CONSTRUCTIVE_VIABLE,
        VERDICT_SCOPED_OBSTRUCTION,
        VERDICT_HOLD,
    ]
    assert len(gate["quarantined_commits"]) == 3
    assert len(gate["wave25_link1_pins"]) == 7


def test_scoped_obstruction_path() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=False)
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert res["integrity_passed"] is True
    assert res["viable_candidates"] == []
    assert res["constructive_repairs_tested"] == 3
    assert res["link1_full_pass_granted"] is False
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_day0_pass_claimed"] is False
    assert res["gate_5_credit"] == "OPEN"


def test_constructive_viable_path() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=True)
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_CONSTRUCTIVE_VIABLE
    assert res["integrity_passed"] is True
    assert res["viable_candidates"] == ["repair_r3_bosonic_dark_sector"]


def test_fail_closed_on_missing_repairs() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=False)
    bundle["candidate_evaluations"] = bundle["candidate_evaluations"][:3]
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_HOLD
    assert res["integrity_passed"] is False


def test_fail_closed_on_quarantined_commit_leak() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=False)
    bad = copy.deepcopy(bundle)
    bad["governance"]["quarantined_commit_exit_codes"][gate["quarantined_commits"][0]] = 0
    res = evaluate_verdict(bad, gate)
    assert res["verdict"] == VERDICT_HOLD


def test_fail_closed_on_nan_and_banned_tokens() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=False)
    bad_nan = copy.deepcopy(bundle)
    bad_nan["independent_crosscheck"]["max_rel_err"] = math.nan
    res_nan = evaluate_verdict(bad_nan, gate)
    assert res_nan["verdict"] == VERDICT_HOLD

    bad_tok = copy.deepcopy(bundle)
    bad_tok["governance"]["banned_token_hits"] = 1
    res_tok = evaluate_verdict(bad_tok, gate)
    assert res_tok["verdict"] == VERDICT_HOLD


def test_fail_closed_on_lean_mutation_escape_and_pin_tamper() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=False)

    bad_lean = copy.deepcopy(bundle)
    bad_lean["lean4_certificate"]["mutations_escaped"] = 1
    assert evaluate_verdict(bad_lean, gate)["verdict"] == VERDICT_HOLD

    bad_pin = copy.deepcopy(bundle)
    first_pin = next(iter(gate["wave25_link1_pins"]))
    bad_pin["wave25_link1_integrity"]["pin_matches"][first_pin] = False
    assert evaluate_verdict(bad_pin, gate)["verdict"] == VERDICT_HOLD


def test_viable_threshold_enforced_against_fake_true_flags() -> None:
    gate = load_design_gate()
    bundle = _make_base_bundle(gate, viable=True)
    # Candidate claims all booleans True, but LHC cutoff < 14 TeV -> must NOT pass!
    bundle["candidate_evaluations"][3]["p2_lhc_cutoff_GeV"] = 100.0
    res = evaluate_verdict(bundle, gate)
    assert res["verdict"] == VERDICT_HOLD
    assert res["viable_candidates"] == []


def test_strict_json_rejects_inf() -> None:
    with pytest.raises(ValueError):
        assert_strict_json_value({"x": math.inf})
