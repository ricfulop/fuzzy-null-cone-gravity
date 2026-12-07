"""Frozen Task-0 gate tests for Wave 34 Track W34-A."""

from __future__ import annotations

import copy
import math
from pathlib import Path
from typing import Any

import pytest

from verdict import (
    VALID_VERDICTS,
    VERDICT_HOLD,
    VERDICT_OBSTRUCTION,
    VERDICT_VIABLE,
    evaluate_verdict,
    load_design_gate,
)


def _base_evidence() -> dict[str, Any]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "link1_full_pass_granted": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate_5_credit": "OPEN",
        "verification": {
            "crosscheck_passed": True,
            "crosscheck_max_rel_err": 1e-15,
            "mpmath_dps": 120,
            "lean_passed": True,
            "lean_theorem_count": 16,
            "lean_live_mutations_rejected": 8,
            "lean_live_mutations_escaped": 0,
            "wave25_all_pins_verified": True,
            "wave25_negative_controls_rejected": 3,
            "quarantine_all_exit_1": True,
        },
        "coverage": {
            "decoupled_architectures_tested": 4,
            "dynamical_Nt_laws_tested": 4,
        },
        "obstruction_proofs": {
            "p1_compression_screening_tradeoff_proved": True,
            "p2_dynamical_Nt_obstruction_or_tension_quantified": True,
            "p3_local_global_higgs_separation_proved": True,
            "unproven_conditional_gap_blocks_obstruction": False,
        },
        "candidates": [
            {
                "id": "cand_obstructed",
                "Ltilde_local_GeV": 14000.0,
                "N_fund_over_S_GH_obs": 1.0,
                "uv_ir_elasticity_eta_RG": 1.0,
                "ew_latent_heat_frac_shift_no_pretuning": 5.6e26,
                "fundamental_trace_complete": True,
                "inflation_N_e": 60.0,
                "inflation_n_s": 0.9667,
                "inflation_r": 0.0033,
                "bbn_delta_N_eff": 0.01,
                "planck_R_CMB_sigma": 1.2,
                "desi_dr2_bao_reduced_chi2": 1.1,
                "bare_lambda0_fraction": 0.94,
                "gsl_monotonic_dN_dt_ge_0": True,
                "N_t_le_S_GH_obs_everywhere": True,
                "cosmo_ew_qcd_survived": False,
                "local_higgs_dMH2_over_mH2": 644.04,
                "lhc_unitarity_ward_preserved": True,
                "wave25_ir_diagnostic_compatible": True,
            }
        ],
    }


def _viable_candidate() -> dict[str, Any]:
    return {
        "id": "cand_viable_synthetic",
        "Ltilde_local_GeV": 14000.0,
        "N_fund_over_S_GH_obs": 0.9,
        "uv_ir_elasticity_eta_RG": 1.0,
        "ew_latent_heat_frac_shift_no_pretuning": 1e-4,
        "fundamental_trace_complete": True,
        "inflation_N_e": 60.0,
        "inflation_n_s": 0.966,
        "inflation_r": 0.003,
        "bbn_delta_N_eff": 0.02,
        "planck_R_CMB_sigma": 0.8,
        "desi_dr2_bao_reduced_chi2": 1.05,
        "bare_lambda0_fraction": 0.15,
        "gsl_monotonic_dN_dt_ge_0": True,
        "N_t_le_S_GH_obs_everywhere": True,
        "cosmo_ew_qcd_survived": True,
        "local_higgs_dMH2_over_mH2": 0.5,
        "lhc_unitarity_ward_preserved": True,
        "wave25_ir_diagnostic_compatible": True,
    }


def test_design_gate_schema_and_enum() -> None:
    gate = load_design_gate()
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert len(gate["quarantined_commits"]) == 3
    assert len(gate["audited_wave25_pins"]) == 7


def test_obstruction_branch_exact() -> None:
    res = evaluate_verdict(_base_evidence())
    assert res["verdict"] == VERDICT_OBSTRUCTION
    assert res["survivors_count"] == 0
    assert res["errors"] == []


def test_viable_branch_exact() -> None:
    ev = _base_evidence()
    ev["candidates"].append(_viable_candidate())
    res = evaluate_verdict(ev)
    assert res["verdict"] == VERDICT_VIABLE
    assert res["survivors_count"] == 1
    assert res["survivor_ids"] == ["cand_viable_synthetic"]


def test_hold_on_incomplete_obstruction_or_conditional_gap() -> None:
    ev = _base_evidence()
    ev["obstruction_proofs"]["p3_local_global_higgs_separation_proved"] = False
    assert evaluate_verdict(ev)["verdict"] == VERDICT_HOLD

    ev2 = _base_evidence()
    ev2["obstruction_proofs"]["unproven_conditional_gap_blocks_obstruction"] = True
    assert evaluate_verdict(ev2)["verdict"] == VERDICT_HOLD


@pytest.mark.parametrize(
    "mutator",
    [
        lambda e: e.__setitem__("fabricated_proxy_spectrum_used", True),
        lambda e: e.__setitem__("remote_cloud_spend_usd", 1),
        lambda e: e.__setitem__("tracked_cloud_runs", 1),
        lambda e: e.__setitem__("link1_full_pass_granted", True),
        lambda e: e.__setitem__("link3_full_pass", True),
        lambda e: e.__setitem__("link4_day0_pass", True),
        lambda e: e.__setitem__("gate_5_credit", "CLOSED"),
        lambda e: e["verification"].__setitem__("crosscheck_passed", False),
        lambda e: e["verification"].__setitem__("crosscheck_max_rel_err", 1e-6),
        lambda e: e["verification"].__setitem__("mpmath_dps", 50),
        lambda e: e["verification"].__setitem__("lean_passed", False),
        lambda e: e["verification"].__setitem__("lean_live_mutations_escaped", 1),
        lambda e: e["verification"].__setitem__("wave25_all_pins_verified", False),
        lambda e: e["verification"].__setitem__("quarantine_all_exit_1", False),
        lambda e: e["coverage"].__setitem__("dynamical_Nt_laws_tested", 2),
        lambda e: e["coverage"].__setitem__("decoupled_architectures_tested", 3),
    ],
)
def test_fail_closed_governance_and_verification(mutator: Any) -> None:
    ev = copy.deepcopy(_base_evidence())
    ev["candidates"].append(_viable_candidate())
    mutator(ev)
    res = evaluate_verdict(ev)
    assert res["verdict"] == VERDICT_HOLD
    assert len(res["errors"]) >= 1


@pytest.mark.parametrize(
    "field,bad_value",
    [
        ("Ltilde_local_GeV", 1000.0),
        ("N_fund_over_S_GH_obs", 1.01),
        ("uv_ir_elasticity_eta_RG", 1e10),
        ("ew_latent_heat_frac_shift_no_pretuning", 1.5),
        ("fundamental_trace_complete", False),
        ("inflation_N_e", 55.0),
        ("inflation_n_s", 0.99),
        ("inflation_r", 0.05),
        ("bbn_delta_N_eff", 0.18),
        ("planck_R_CMB_sigma", 2.05),
        ("desi_dr2_bao_reduced_chi2", 2.5),
        ("bare_lambda0_fraction", 0.91),
        ("gsl_monotonic_dN_dt_ge_0", False),
        ("N_t_le_S_GH_obs_everywhere", False),
        ("local_higgs_dMH2_over_mH2", 1.01),
        ("lhc_unitarity_ward_preserved", False),
        ("local_higgs_dMH2_over_mH2", math.nan),
        ("planck_R_CMB_sigma", math.inf),
    ],
)
def test_candidate_pillar_threshold_boundaries(field: str, bad_value: Any) -> None:
    ev = copy.deepcopy(_base_evidence())
    cand = _viable_candidate()
    cand[field] = bad_value
    ev["candidates"] = [cand]
    res = evaluate_verdict(ev)
    assert res["verdict"] == VERDICT_OBSTRUCTION
    assert res["survivors_count"] == 0


def test_task0_files_contain_no_banned_acronym() -> None:
    banned = "".join(chr(c) for c in (111, 114, 120))
    track_dir = Path(__file__).resolve().parent
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py"):
        text = (track_dir / fname).read_text(encoding="utf-8").lower()
        assert banned not in text, f"banned acronym found in {fname}"
