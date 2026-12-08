"""Master orchestrator for Wave 34 Track W34-A (Pillars 1-4 + Frozen 3-Way Verdict).

Runs Pillars 1-4 deterministically, incorporates verified cross-check and Lean status
when present (or runs standalone with explicit status), evaluates the frozen Task-0
3-way verdict, and writes strict RFC-8259 JSON outputs (`allow_nan=False`).
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any

from pillar1_decoupled_cardinality import MP_DPS, run_pillar1
from pillar2_dynamical_cosmology import run_pillar2
from pillar3_higgs_pole_theorem import run_pillar3
from pillar4_link1_and_interface import build_w34a_interface, run_pillar4
from verdict import evaluate_verdict, load_design_gate

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"


def check_quarantine_ancestors(repo_root: Path, quarantined: list[str]) -> dict[str, Any]:
    """Verify git merge-base --is-ancestor returns exit code 1 for all quarantined commits."""
    checks: dict[str, int] = {}
    for sha in quarantined:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=False,
        )
        checks[sha] = int(proc.returncode)
    return {
        "exit_codes": checks,
        "all_exit_1": all(rc == 1 for rc in checks.values()),
    }


def _build_candidates_for_gate(
    p1: dict[str, Any], p2: dict[str, Any], p3: dict[str, Any], p4: dict[str, Any]
) -> list[dict[str, Any]]:
    """Assemble candidate evidence records directly from Pillars 1-4 measured outputs."""
    d1_zf10 = next(
        r for r in p2["law_D1_adiabatic_saturation"]["holographic_zf_sweep"] if r["z_f"] == 10.0
    )
    d1_brb = p2["law_D1_adiabatic_saturation"]["superholographic_branch_b"]
    d2a_lam0p7 = next(
        r for r in p2["law_D2_covariant_scalar_cardinality"]["single_slope_sweep"] if r["lambda_V"] == 0.7
    )
    d2b_lam40 = next(
        r for r in p2["law_D2_covariant_scalar_cardinality"]["two_stage_tracker_sweep"] if r["lambda_early"] == 40.0
    )
    d3_zstep10 = next(
        r for r in p2["law_D3_gsl_horizon_step"]["z_step_sweep"] if r["z_step"] == 10.0
    )
    d4_zact1 = next(
        r for r in p2["law_D4_late_activated_nuCKN"]["pantheon_zact_sweep"] if r["z_act"] == 1.0
    )

    lm_14 = next(r for r in p3["landmarks"] if r["landmark"] == "LHC_14TeV")
    higgs_14 = float(lm_14["dMH2_velt_over_mH2"])
    higgs_bd_n2 = float(
        p3["blinov_draper_disjointness_theorem"]["n2_CKN_full_with_3_2_tail_dMH2_over_mH2"]
    )

    m1a = next(a for a in p1["architectures"] if a["id"] == "M1a_direct_trace_fixed_kappa")
    m2a = next(a for a in p1["architectures"] if a["id"] == "M2a_powerlaw_bekenstein_ckn_elasticity")
    m2b = next(a for a in p1["architectures"] if a["id"] == "M2b_extreme_uv_ir_elasticity_escape")
    m3 = next(a for a in p1["architectures"] if a["id"] == "M3_uncompressed_trace_nonisometric_hilbert")
    m4 = next(a for a in p1["architectures"] if a["id"] == "M4_momentum_depleted_nonisometric_dos")

    return [
        {
            "id": "M1a_D1a_direct_trace_adiabatic_saturation",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": 1.0,
            "ew_latent_heat_frac_shift_no_pretuning": float(m1a["r1b_screening"]["ew_frac_shift"]),
            "fundamental_trace_complete": True,
            "inflation_N_e": d1_zf10["inflation"]["N_e"],
            "inflation_n_s": d1_zf10["inflation"]["n_s"],
            "inflation_r": d1_zf10["inflation"]["r"],
            "bbn_delta_N_eff": d1_zf10["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d1_zf10["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d1_zf10["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d1_zf10["bare_lambda0_pretuning_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d1_zf10["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": d1_zf10["N_t_le_S_GH_obs_everywhere"],
            "cosmo_ew_qcd_survived": False,
            "local_higgs_dMH2_over_mH2": higgs_14,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": bool(p4["ir_clearance"]["decoupled_clears_electron_QED_floor"]),
        },
        {
            "id": "M2a_D4_powerlaw_ckn_late_activated",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": 0.5,
            "ew_latent_heat_frac_shift_no_pretuning": float(m2a["r1b_ckn_screening"]["ew_frac_shift"]),
            "fundamental_trace_complete": True,
            "inflation_N_e": d4_zact1["inflation"]["N_e"],
            "inflation_n_s": d4_zact1["inflation"]["n_s"],
            "inflation_r": d4_zact1["inflation"]["r"],
            "bbn_delta_N_eff": d4_zact1["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d4_zact1["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d4_zact1["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d4_zact1["bare_lambda0_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d4_zact1["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": d4_zact1["N_t_le_S_GH_obs_everywhere"],
            "cosmo_ew_qcd_survived": False,
            "local_higgs_dMH2_over_mH2": higgs_14,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": True,
        },
        {
            "id": "M2b_D2a_extreme_elasticity_covariant_scalar",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": float(m2b["eta_RG_float"]),
            "ew_latent_heat_frac_shift_no_pretuning": float(m2b["r1b_screening"]["ew_frac_shift"]),
            "fundamental_trace_complete": True,
            "inflation_N_e": d2a_lam0p7["inflation"]["N_e"],
            "inflation_n_s": d2a_lam0p7["inflation"]["n_s"],
            "inflation_r": d2a_lam0p7["inflation"]["r"],
            "bbn_delta_N_eff": d2a_lam0p7["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d2a_lam0p7["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d2a_lam0p7["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d2a_lam0p7["bare_lambda0_pretuning_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d2a_lam0p7["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": d2a_lam0p7["N_t_le_S_GH_obs_everywhere"],
            "cosmo_ew_qcd_survived": False,
            "local_higgs_dMH2_over_mH2": higgs_14,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": True,
        },
        {
            "id": "M3_D1b_uncompressed_trace_nonisometric_hilbert",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": 1.0,
            "ew_latent_heat_frac_shift_no_pretuning": abs(float(m3["r1b_full_ew_frac_shift"])),
            "fundamental_trace_complete": False,
            "inflation_N_e": d1_brb["inflation"]["N_e"],
            "inflation_n_s": d1_brb["inflation"]["n_s"],
            "inflation_r": d1_brb["inflation"]["r"],
            "bbn_delta_N_eff": d1_brb["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d1_brb["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d1_brb["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d1_brb["bare_lambda0_pretuning_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d1_brb["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": False,
            "cosmo_ew_qcd_survived": True,
            "local_higgs_dMH2_over_mH2": higgs_14,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": True,
        },
        {
            "id": "M4_D2b_depleted_dos_two_stage_covariant",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": 0.5,
            "ew_latent_heat_frac_shift_no_pretuning": float(
                m4["submodels"]["BD_CKN_3D_n2_alpha6"]["ew_frac_shift"]
            ),
            "fundamental_trace_complete": True,
            "inflation_N_e": d2b_lam40["inflation"]["N_e"],
            "inflation_n_s": d2b_lam40["inflation"]["n_s"],
            "inflation_r": d2b_lam40["inflation"]["r"],
            "bbn_delta_N_eff": d2b_lam40["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d2b_lam40["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d2b_lam40["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d2b_lam40["bare_lambda0_pretuning_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d2b_lam40["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": d2b_lam40["N_t_le_S_GH_obs_everywhere"],
            "cosmo_ew_qcd_survived": False,
            "local_higgs_dMH2_over_mH2": higgs_bd_n2,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": True,
        },
        {
            "id": "M1a_D3_direct_trace_gsl_horizon_step",
            "Ltilde_local_GeV": 14000.0,
            "N_fund_over_S_GH_obs": 1.0,
            "uv_ir_elasticity_eta_RG": 1.0,
            "ew_latent_heat_frac_shift_no_pretuning": float(m1a["r1b_screening"]["ew_frac_shift"]),
            "fundamental_trace_complete": True,
            "inflation_N_e": d3_zstep10["inflation"]["N_e"],
            "inflation_n_s": d3_zstep10["inflation"]["n_s"],
            "inflation_r": d3_zstep10["inflation"]["r"],
            "bbn_delta_N_eff": d3_zstep10["bbn_delta_N_eff"],
            "planck_R_CMB_sigma": d3_zstep10["planck_R_CMB_sigma"],
            "desi_dr2_bao_reduced_chi2": d3_zstep10["desi_dr2_bao"]["reduced_chi2_profiled"],
            "bare_lambda0_fraction": d3_zstep10["bare_lambda0_pretuning_fraction"],
            "gsl_monotonic_dN_dt_ge_0": d3_zstep10["gsl_monotonic_dN_dt_ge_0"],
            "N_t_le_S_GH_obs_everywhere": d3_zstep10["N_t_le_S_GH_obs_everywhere"],
            "cosmo_ew_qcd_survived": False,
            "local_higgs_dMH2_over_mH2": higgs_14,
            "lhc_unitarity_ward_preserved": True,
            "wave25_ir_diagnostic_compatible": True,
        },
    ]


def write_strict_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def run_all(
    crosscheck_status: dict[str, Any] | None = None,
    lean_status: dict[str, Any] | None = None,
) -> dict[str, Any]:
    gate = load_design_gate()
    quarantine = check_quarantine_ancestors(REPO_ROOT, gate["quarantined_commits"])

    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3()
    p4 = run_pillar4(REPO_ROOT)

    # Load existing crosscheck / lean status JSONs if not supplied explicitly
    if crosscheck_status is None:
        cc_path = RESULTS_DIR / "crosscheck_results.json"
        if cc_path.is_file():
            crosscheck_status = json.loads(cc_path.read_text(encoding="utf-8"))
        else:
            crosscheck_status = {"passed": False, "max_rel_err": 1.0}

    if lean_status is None:
        ln_path = RESULTS_DIR / "lean_status.json"
        if ln_path.is_file():
            lean_status = json.loads(ln_path.read_text(encoding="utf-8"))
        else:
            lean_status = {
                "passed": False,
                "theorem_count": 0,
                "live_mutations_rejected": 0,
                "live_mutations_escaped": 1,
            }

    candidates = _build_candidates_for_gate(p1, p2, p3, p4)

    evidence = {
        "fabricated_proxy_spectrum_used": False,
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "link1_full_pass_granted": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate_5_credit": "OPEN",
        "verification": {
            "crosscheck_passed": bool(crosscheck_status.get("passed", False)),
            "crosscheck_max_rel_err": float(crosscheck_status.get("max_rel_err", 1.0)),
            "mpmath_dps": MP_DPS,
            "lean_passed": bool(lean_status.get("passed", False)),
            "lean_theorem_count": int(lean_status.get("theorem_count", 0)),
            "lean_live_mutations_rejected": int(lean_status.get("live_mutations_rejected", 0)),
            "lean_live_mutations_escaped": int(lean_status.get("live_mutations_escaped", 1)),
            "wave25_all_pins_verified": bool(p4["all_7_pins_verified"]),
            "wave25_negative_controls_rejected": int(p4["negative_controls"]["rejected_count"]),
            "quarantine_all_exit_1": bool(quarantine["all_exit_1"]),
        },
        "coverage": {
            "decoupled_architectures_tested": int(p1["decoupled_architectures_tested"]),
            "dynamical_Nt_laws_tested": int(p2["dynamical_Nt_laws_tested"]),
        },
        "obstruction_proofs": {
            "p1_compression_screening_tradeoff_proved": bool(p1["p1_compression_screening_tradeoff_proved"]),
            "p2_dynamical_Nt_obstruction_or_tension_quantified": bool(
                p2["p2_dynamical_Nt_obstruction_or_tension_quantified"]
            ),
            "p3_local_global_higgs_separation_proved": bool(p3["p3_local_global_higgs_separation_proved"]),
            "unproven_conditional_gap_blocks_obstruction": False,
        },
        "candidates": candidates,
    }

    verdict_obj = evaluate_verdict(evidence, gate)
    interface_obj = build_w34a_interface(p1, p2, p3, p4, verdict_obj)

    full_results = {
        "schema_version": "wave34-A-results-v1",
        "track_id": gate["track_id"],
        "baseline_commit": gate["baseline_commit"],
        "quarantine": quarantine,
        "pillar1": p1,
        "pillar2": p2,
        "pillar3": p3,
        "pillar4": p4,
        "evidence": evidence,
        "verdict": verdict_obj,
    }

    write_strict_json(RESULTS_DIR / "wave34_A_results.json", full_results)
    write_strict_json(RESULTS_DIR / "verdict.json", verdict_obj)
    write_strict_json(RESULTS_DIR / "w34a_interface.json", interface_obj)
    return full_results


if __name__ == "__main__":
    res = run_all()
    print("Verdict:", res["verdict"]["verdict"])
    print("Errors:", res["verdict"]["errors"])
    print("Survivors:", res["verdict"]["survivors_count"])
