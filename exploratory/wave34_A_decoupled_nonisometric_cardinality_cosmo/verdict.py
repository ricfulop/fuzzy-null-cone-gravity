"""Frozen Task-0 3-way verdict evaluator for Wave 34 Track W34-A."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

VERDICT_VIABLE = "CONSTRUCTIVE_DECOUPLED_CARDINAL_VIABLE"
VERDICT_OBSTRUCTION = "SCOPED_OBSTRUCTION_DECOUPLED_CARDINAL"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"

VALID_VERDICTS = (
    VERDICT_VIABLE,
    VERDICT_OBSTRUCTION,
    VERDICT_HOLD,
)


def load_design_gate(gate_path: Path | None = None) -> dict[str, Any]:
    path = gate_path if gate_path is not None else Path(__file__).with_name("design_gate.json")
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _is_finite_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _require_true_bool(mapping: dict[str, Any], key: str, errors: list[str]) -> bool:
    val = mapping.get(key)
    if not isinstance(val, bool):
        errors.append(f"field '{key}' must be bool, got {type(val).__name__}")
        return False
    if not val:
        errors.append(f"field '{key}' must be True")
    return val


def _evaluate_candidate(cand: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    th = gate["quantitative_thresholds"]
    p1_th = th["pillar1_nonisometric_decoupling"]
    p2_th = th["pillar2_dynamical_Nt_cosmology"]
    p3_th = th["pillar3_local_higgs_pole_mass"]
    p4_th = th["pillar4_audited_wave25_link1"]

    reasons: list[str] = []

    l_local = cand.get("Ltilde_local_GeV")
    n_fund_ratio = cand.get("N_fund_over_S_GH_obs")
    eta_rg = cand.get("uv_ir_elasticity_eta_RG")
    ew_shift = cand.get("ew_latent_heat_frac_shift_no_pretuning")
    fund_trace_complete = cand.get("fundamental_trace_complete") is True
    p1_ok = (
        _is_finite_number(l_local)
        and float(l_local) >= float(p1_th["lhc_cutoff_min_GeV"])
        and _is_finite_number(n_fund_ratio)
        and 0.0 < float(n_fund_ratio) <= 1.0
        and _is_finite_number(eta_rg)
        and 0.0 < float(eta_rg) <= float(p1_th["max_physical_uv_ir_elasticity_eta_RG"])
        and _is_finite_number(ew_shift)
        and abs(float(ew_shift)) <= float(p1_th["max_ew_latent_heat_frac_shift_without_pretuning"])
        and fund_trace_complete
    )
    if not p1_ok:
        reasons.append("P1_nonisometric_decoupled_screening_failed")

    inf_ne = cand.get("inflation_N_e")
    inf_ns = cand.get("inflation_n_s")
    inf_r = cand.get("inflation_r")
    bbn_dneff = cand.get("bbn_delta_N_eff")
    cmb_sigma = cand.get("planck_R_CMB_sigma")
    bao_red_chi2 = cand.get("desi_dr2_bao_reduced_chi2")
    bare_frac = cand.get("bare_lambda0_fraction")
    gsl_ok = cand.get("gsl_monotonic_dN_dt_ge_0") is True
    nt_holo_ok = cand.get("N_t_le_S_GH_obs_everywhere") is True
    ew_qcd_cosmo_ok = cand.get("cosmo_ew_qcd_survived") is True
    p2_ok = (
        _is_finite_number(inf_ne)
        and float(inf_ne) >= float(p2_th["inflation_efolds_min"])
        and _is_finite_number(inf_ns)
        and float(p2_th["inflation_ns_min"]) <= float(inf_ns) <= float(p2_th["inflation_ns_max"])
        and _is_finite_number(inf_r)
        and 0.0 <= float(inf_r) < float(p2_th["inflation_r_max"])
        and _is_finite_number(bbn_dneff)
        and 0.0 <= float(bbn_dneff) <= float(p2_th["bbn_delta_neff_max"])
        and _is_finite_number(cmb_sigma)
        and abs(float(cmb_sigma)) <= float(p2_th["planck_R_CMB_max_sigma"])
        and _is_finite_number(bao_red_chi2)
        and float(bao_red_chi2) <= float(p2_th["desi_dr2_bao_max_reduced_chi2"])
        and _is_finite_number(bare_frac)
        and 0.0 <= float(bare_frac) < float(p2_th["max_bare_lambda0_fraction"])
        and gsl_ok
        and nt_holo_ok
        and ew_qcd_cosmo_ok
    )
    if not p2_ok:
        reasons.append("P2_dynamical_Nt_cosmology_failed")

    higgs_shift = cand.get("local_higgs_dMH2_over_mH2")
    lhc_ward_ok = cand.get("lhc_unitarity_ward_preserved") is True
    p3_ok = (
        lhc_ward_ok
        and _is_finite_number(higgs_shift)
        and 0.0 <= abs(float(higgs_shift)) <= float(p3_th["max_natural_delta_mH2_over_mH2"])
    )
    if not p3_ok:
        reasons.append("P3_local_higgs_pole_mass_failed")

    p4_ok = (
        _is_finite_number(l_local)
        and float(l_local) >= float(p4_th["electron_mass_GeV"])
        and cand.get("wave25_ir_diagnostic_compatible") is True
    )
    if not p4_ok:
        reasons.append("P4_audited_link1_ir_compat_failed")

    return {
        "id": str(cand.get("id", "unnamed")),
        "p1_ok": p1_ok,
        "p2_ok": p2_ok,
        "p3_ok": p3_ok,
        "p4_ok": p4_ok,
        "all_pillars_ok": bool(p1_ok and p2_ok and p3_ok and p4_ok),
        "failed_pillars": reasons,
    }


def evaluate_verdict(evidence: dict[str, Any], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Deterministically evaluate the frozen 3-way verdict from structured evidence."""
    cfg = gate if gate is not None else load_design_gate()
    th = cfg["quantitative_thresholds"]
    gov = cfg["governance"]

    errors: list[str] = []
    if not isinstance(evidence, dict):
        return {
            "verdict": VERDICT_HOLD,
            "reason": "evidence payload must be a JSON object",
            "errors": ["invalid_evidence_type"],
            "survivors_count": 0,
            "candidate_evaluations": [],
        }

    # Governance fail-closed checks
    if evidence.get("fabricated_proxy_spectrum_used") is not False:
        errors.append("fabricated_proxy_spectrum_used_must_be_false")
    if evidence.get("remote_cloud_spend_usd") != 0:
        errors.append("remote_cloud_spend_usd_must_be_0")
    if evidence.get("tracked_cloud_runs") != 0:
        errors.append("tracked_cloud_runs_must_be_0")
    if evidence.get("link1_full_pass_granted") is not False:
        errors.append("link1_full_pass_granted_forbidden_to_forge")
    if evidence.get("link3_full_pass") is not False:
        errors.append("link3_full_pass_must_be_false_without_full_closure")
    if evidence.get("link4_day0_pass") is not False:
        errors.append("link4_day0_pass_must_be_false_without_full_closure")
    if evidence.get("gate_5_credit") != gov["gate_5_credit_default"]:
        errors.append("gate_5_credit_must_remain_OPEN")

    # Verification checks
    ver = evidence.get("verification", {})
    if not isinstance(ver, dict):
        errors.append("missing_verification_block")
        ver = {}

    crosscheck_ok = _require_true_bool(ver, "crosscheck_passed", errors)
    crosscheck_err = ver.get("crosscheck_max_rel_err")
    if not _is_finite_number(crosscheck_err) or float(crosscheck_err) > float(
        th["verification"]["crosscheck_max_rel_err"]
    ):
        errors.append("crosscheck_max_rel_err_exceeded_or_invalid")

    mpmath_dps = ver.get("mpmath_dps")
    if not isinstance(mpmath_dps, int) or isinstance(mpmath_dps, bool) or mpmath_dps < int(
        th["verification"]["mpmath_dps_min"]
    ):
        errors.append("mpmath_dps_below_minimum")

    lean_ok = _require_true_bool(ver, "lean_passed", errors)
    lean_theorems = ver.get("lean_theorem_count")
    lean_mut_rej = ver.get("lean_live_mutations_rejected")
    lean_mut_esc = ver.get("lean_live_mutations_escaped")
    if not isinstance(lean_theorems, int) or lean_theorems < int(th["verification"]["lean_min_theorems"]):
        errors.append("lean_theorem_count_below_minimum")
    if not isinstance(lean_mut_rej, int) or lean_mut_rej < int(
        th["verification"]["lean_min_live_mutations_rejected"]
    ):
        errors.append("lean_live_mutations_rejected_below_minimum")
    if lean_mut_esc != 0:
        errors.append("lean_live_mutations_escaped_nonzero")

    wave25_ok = _require_true_bool(ver, "wave25_all_pins_verified", errors)
    wave25_neg_rej = ver.get("wave25_negative_controls_rejected")
    if wave25_neg_rej != int(th["pillar4_audited_wave25_link1"]["required_negative_controls_rejected"]):
        errors.append("wave25_negative_controls_not_all_rejected")

    quarantine_ok = _require_true_bool(ver, "quarantine_all_exit_1", errors)

    # Candidate evaluation
    candidates = evidence.get("candidates", [])
    if not isinstance(candidates, list) or len(candidates) == 0:
        errors.append("candidates_list_empty_or_invalid")
        candidates = []

    evals = [_evaluate_candidate(c, cfg) for c in candidates if isinstance(c, dict)]
    survivors = [e["id"] for e in evals if e["all_pillars_ok"]]

    # Coverage counts
    cov = evidence.get("coverage", {})
    if not isinstance(cov, dict):
        errors.append("missing_coverage_block")
        cov = {}

    decoupled_tested = cov.get("decoupled_architectures_tested", 0)
    dyn_laws_tested = cov.get("dynamical_Nt_laws_tested", 0)
    if not isinstance(decoupled_tested, int) or decoupled_tested < int(
        th["pillar1_nonisometric_decoupling"]["min_decoupled_architectures_tested"]
    ):
        errors.append("insufficient_decoupled_architectures_tested")
    if not isinstance(dyn_laws_tested, int) or dyn_laws_tested < int(
        th["pillar2_dynamical_Nt_cosmology"]["min_dynamical_laws_tested"]
    ):
        errors.append("insufficient_dynamical_Nt_laws_tested")

    # Obstruction theorem flags
    obs = evidence.get("obstruction_proofs", {})
    if not isinstance(obs, dict):
        obs = {}
    p1_obs_proved = obs.get("p1_compression_screening_tradeoff_proved") is True
    p2_obs_proved = obs.get("p2_dynamical_Nt_obstruction_or_tension_quantified") is True
    p3_obs_proved = obs.get("p3_local_global_higgs_separation_proved") is True
    unproven_conditional_gap = obs.get("unproven_conditional_gap_blocks_obstruction") is True

    verification_complete = (
        len(errors) == 0
        and crosscheck_ok
        and lean_ok
        and wave25_ok
        and quarantine_ok
    )

    if not verification_complete:
        return {
            "verdict": VERDICT_HOLD,
            "reason": "verification, governance, or coverage gate incomplete",
            "errors": errors,
            "survivors_count": len(survivors),
            "survivor_ids": survivors,
            "candidate_evaluations": evals,
        }

    if len(survivors) >= 1:
        return {
            "verdict": VERDICT_VIABLE,
            "reason": f"{len(survivors)} constructive candidate(s) cleared all four pillars simultaneously",
            "errors": [],
            "survivors_count": len(survivors),
            "survivor_ids": survivors,
            "candidate_evaluations": evals,
        }

    if p1_obs_proved and p2_obs_proved and p3_obs_proved and not unproven_conditional_gap:
        return {
            "verdict": VERDICT_OBSTRUCTION,
            "reason": (
                "Zero simultaneous survivors across all decoupled non-isometric architectures and "
                "dynamical N(t) laws; exact Pillar 1 compression-screening tradeoff, Pillar 2 "
                "cosmological/bare-Lambda0 tension, and Pillar 3 local-vs-global Higgs separation proved"
            ),
            "errors": [],
            "survivors_count": 0,
            "survivor_ids": [],
            "candidate_evaluations": evals,
        }

    return {
        "verdict": VERDICT_HOLD,
        "reason": "Zero simultaneous survivors, but obstruction proof flags remain incomplete or conditional",
        "errors": ["obstruction_proofs_incomplete_or_conditional"],
        "survivors_count": 0,
        "survivor_ids": [],
        "candidate_evaluations": evals,
    }
