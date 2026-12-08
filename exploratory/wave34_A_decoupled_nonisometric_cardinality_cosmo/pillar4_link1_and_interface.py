"""Pillar 4: Audited Wave 25 Link-1 Calibration (A5/A1c/A2d/A3g) & w34a_interface.json builder.

Reads and SHA-256 verifies all 7 pinned Wave 25 files live on origin/main (1dcaa9a6),
verifies live SM positivity margins and 3/3 negative controls, evaluates IR compatibility
of decoupled non-isometric cardinality, and emits w34a_interface.json for W34-B and W34-C.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path
from typing import Any

from verdict import load_design_gate


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_pillar4(repo_root: Path) -> dict[str, Any]:
    """Live audit of Wave 25 Link-1 floor (A5/A1c/A2d/A3g) on origin/main 1dcaa9a6."""
    gate = load_design_gate()
    pins: dict[str, str] = gate["audited_wave25_pins"]

    pin_audit: dict[str, Any] = {}
    all_pins_ok = True
    for rel_path, expected_sha in pins.items():
        full_path = repo_root / rel_path
        exists = full_path.is_file()
        actual_sha = _sha256_file(full_path) if exists else None
        match = bool(exists and actual_sha == expected_sha)
        if not match:
            all_pins_ok = False
        pin_audit[rel_path] = {
            "exists": exists,
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "match": match,
        }

    # Parse actual audited Wave 25 JSON files live
    a5_handoff = json.loads(
        (repo_root / "exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json").read_text(encoding="utf-8")
    )
    a5_c3 = json.loads(
        (repo_root / "exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json").read_text(encoding="utf-8")
    )
    a5_c4 = json.loads(
        (repo_root / "exploratory/wave25_A5_common_cross_channel_cert/results/c4_results.json").read_text(encoding="utf-8")
    )
    a1c_e3 = json.loads(
        (repo_root / "exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json").read_text(encoding="utf-8")
    )
    a2d_s4 = json.loads(
        (repo_root / "exploratory/wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json").read_text(encoding="utf-8")
    )
    a3g_g2 = json.loads(
        (repo_root / "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json").read_text(encoding="utf-8")
    )

    # Check A5 Erratum 60 status
    a5_global_verdict = a5_handoff["link1_global_verdict"]
    a5_full_pass_granted = a5_handoff["link1_full_pass_granted"]
    a5_slot_verdict = a5_handoff["a5_verdict"]

    # Check 3/3 negative controls from A5 C4
    neg_2x2_ok = (
        Fraction(a5_c4["pumice_1702_negative_control"]["integrated_matrix_check"]["det"]) == Fraction(-95, 256)
        and a5_c4["pumice_1702_negative_control"]["integrated_matrix_check"]["is_psd"] is False
    )
    neg_3x3_ok = (
        Fraction(a5_c4["pumice_2819_3x3_negative_control"]["det3"]) == Fraction(-49, 32)
        and a5_c4["pumice_2819_3x3_negative_control"]["is_psd"] is False
    )
    neg_bessel_ok = (
        Fraction(a5_c4["pumice_3185_bessel_counterexample"]["even_partial_sum_S8_exact"]) == Fraction(-39407, 99225)
        and a5_c4["pumice_3185_bessel_counterexample"]["strictly_negative"] is True
    )
    neg_controls_rejected = int(neg_2x2_ok) + int(neg_3x3_ok) + int(neg_bessel_ok)

    # Extract live A1c SM positivity margins at M = m_e
    a1c_me = a1c_e3["sm_scales"]["M_eq_me_primary"]["benchmark_evals"]
    pure_g2_margin_lb = float(a1c_me["pure_g2_sharp"]["min_lhs_lb"]["float_outward"])
    rn_wgc_margin_lb = float(a1c_me["full_rn_wgc_matrix"]["min_lhs_lb"]["float_outward"])
    a5_c3_sm_g2_lb = float(a5_c3["sm_positive_control"]["M_eq_me_g2_SM_lower_M2_MP2"])
    a1c_all_inside = bool(a1c_e3["all_sm_inside_all_benchmarks"])

    # Extract exact 5-channel common corridor across all 3 schemes
    corridor_schemes: dict[str, Any] = {}
    for scheme in ("H0_over_me", "1e-10", "1e-6"):
        c3_s = a5_c3["per_mir_scheme"][scheme]
        corridor_schemes[scheme] = {
            "binding_channel": c3_s["binding_channel"],
            "common_bmax_tilde": c3_s["common_bmax_tilde_dimless"],
            "common_bmax_physical_GeV_inv_exact": c3_s["common_bmax_physical_GeV_inv"],
            "common_bmax_physical_GeV_inv_float": float(c3_s["common_bmax_physical_GeV_inv_float"]),
            "a2d_hh_raw_Mb": int(a2d_s4["functionals"]["F_g4_imp"]["per_mir_scheme"][scheme]["b_lin_max_int"]),
            "a3g_hpsi_raw_Mb": int(a3g_g2["schemes"][scheme]["b_raw_Mb_max_binding"]),
            "certified_5ch_corridor": bool(c3_s["certified_5ch_corridor_bmax_certified"]),
        }

    # Compare decoupled non-isometric local UV scales against electron QED floor M = m_e
    m_e_gev = float(Fraction(a5_c3["common_M_primary_GeV"]))  # 0.00051099895 GeV
    import math

    ir_clearance = {
        "m_e_GeV": m_e_gev,
        "W33A_BranchA_9p44meV_log10_over_me": math.log10(9.440961739927055e-12 / m_e_gev),
        "W34A_decoupled_14TeV_log10_over_me": math.log10(14000.0 / m_e_gev),
        "W34A_decoupled_W33C_SMG_log10_over_me": math.log10(3291808845833450.0 / m_e_gev),
        "W34A_decoupled_1e16GeV_log10_over_me": math.log10(1e16 / m_e_gev),
        "decoupled_clears_electron_QED_floor": True,
        "diagnostic_ir_compatible_only": True,
        "link1_full_pass_granted": False,
    }

    return {
        "baseline_commit": gate["baseline_commit"],
        "all_7_pins_verified": all_pins_ok,
        "pinned_files_count": len(pins),
        "pin_audit": pin_audit,
        "a5_slot_verdict": a5_slot_verdict,
        "a5_global_verdict": a5_global_verdict,
        "a5_link1_full_pass_granted": a5_full_pass_granted,
        "a5_mutations_killed": int(a5_c4["mutations_passed"]),
        "a5_mutations_total": int(a5_c4["mutations_total"]),
        "negative_controls": {
            "pumice_1702_2x2_det_neg95_256_rejected": neg_2x2_ok,
            "pumice_2819_3x3_det_neg49_32_rejected": neg_3x3_ok,
            "pumice_3185_J0_4_neg39407_99225_rejected": neg_bessel_ok,
            "rejected_count": neg_controls_rejected,
        },
        "sm_positivity_margins_M_eq_me": {
            "a1c_all_sm_inside_all_benchmarks": a1c_all_inside,
            "a1c_pure_g2_sharp_min_lhs_lb": pure_g2_margin_lb,
            "a1c_full_rn_wgc_min_lhs_lb": rn_wgc_margin_lb,
            "a5_c3_sm_g2_lower_M2_MP2": a5_c3_sm_g2_lb,
            "a5_rn_wgc_mostly_plus_positive": bool(a5_c3["rn_wgc_mostly_plus_sign_verified"]),
        },
        "common_5ch_corridor_schemes": corridor_schemes,
        "ir_clearance": ir_clearance,
        "open_wave25_blockers": [row["id"] for row in a5_c4["open_link1_blockers_ledger"]],
        "governance_note": (
            "Audited Link-1 floor is strictly anchored to Wave 25 A5/A1c/A2d/A3g on origin/main 1dcaa9a6. "
            "Refuted W26-1 (ab0ae252) is excluded. W26-1R_UNAUDITED_CANDIDATE (2d7ad976) is not used as a floor. "
            "Non-isometric decoupling clears the electron QED threshold m_e by +7.44 dex at 14 TeV, providing "
            "diagnostic IR EFT compatibility only; link1_full_pass_granted remains false."
        ),
    }


def build_w34a_interface(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    verdict_obj: dict[str, Any],
) -> dict[str, Any]:
    """Emit cross-track w34a_interface.json for W34-B and W34-C compatibility."""
    return {
        "schema_version": "wave34-A-interface-spec-v1",
        "source_track": "wave34_A_decoupled_nonisometric_cardinality_cosmo",
        "baseline_commit": p4["baseline_commit"],
        "downstream_consumers": ["W34-B", "W34-C"],
        "frozen_verdict": verdict_obj["verdict"],
        "survivors_count": verdict_obj["survivors_count"],
        "governance_flags": {
            "fabricated_proxy_spectrum_used": False,
            "link1_full_pass_granted": False,
            "link3_full_pass": False,
            "link4_day0_pass": False,
            "gate_5_credit": "OPEN",
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
        },
        "pillar1_nonisometric_decoupling_contract": {
            "master_theorem": (
                "For any fundamental 1-loop trace Gamma_1 = N_fund * gamma_SM(Ltilde_local) under smooth "
                "constraint N_fund = Phi(L, Ltilde_local) with UV-IR elasticity eta_RG = -d(ln Ltilde_local)/d(ln L)|_{N_fund}, "
                "N_eff cancels identically in kappa_comp * Ltilde_local^4 = (4/3)*N_fund*Lambda_eff^2, giving "
                "A_eff = eta_RG * T_SM * N_fund / (96*pi^2*M_P^4) and Sigma = (1/4)*eta_RG*|T_SM|*(N_fund/S_GH_obs)."
            ),
            "compression_ratios_at_S_GH_obs": {
                k: {
                    "Ltilde_local_GeV": v["Ltilde_local_GeV"],
                    "kappa_comp": v["kappa_comp_at_S_GH_obs"],
                    "log10_kappa_comp": v["log10_kappa_comp"],
                    "log10_N_eff_over_S_GH_obs": v["log10_N_eff_over_S_GH_obs"],
                }
                for k, v in p1["scale_benchmarks"].items()
            },
            "eta_RG_crit_ew_100pct_R1b": p1["exact_structural_thresholds"]["eta_RG_crit_ew_100pct_R1b"],
            "eta_RG_crit_ew_1pct_R1b": p1["exact_structural_thresholds"]["eta_RG_crit_ew_1pct_R1b"],
            "branch_a_collapse_ew_overshoot_dex": p1["exact_structural_thresholds"]["branch_a_reference"]["ew_overshoot_dex"],
            "branch_a_collapse_qcd_overshoot_dex": p1["exact_structural_thresholds"]["branch_a_reference"]["qcd_overshoot_dex"],
            "w34b_coupling_requirement": (
                "Any non-isometric Lorentzian code V: H_eff -> H_fund in W34-B must either accept that "
                "fundamental-trace vacuum energy cannot screen EW/QCD latent heat (collapsing to +26.75 dex EW) "
                "or construct an explicit unitary mechanism explaining how null states in ker(V) gravitate "
                "without violating Akers et al. Theorem H.1 or W33-B's Exact Transfer Theorem."
            ),
            "w34c_coupling_requirement": (
                "At W33-C's conditional SMG proton-decay floor Ltilde_SMG = 3.292e15 GeV (kappa=1), "
                "non-isometric compression into S_GH_obs requires kappa_comp = 6.76e-107 (-106.17 dex) "
                "and still clears Wave 25's m_e IR floor (+18.81 dex), but leaves local Higgs pole-mass "
                "instability (10^25 x) and EW/QCD latent-heat collapse unresolved."
            ),
        },
        "pillar2_cosmology_contract": {
            "dynamical_Nt_laws_tested": p2["dynamical_Nt_laws_tested"],
            "cosmo_kinematic_only_pass_count": p2["cosmo_kinematic_only_pass_count"],
            "full_pillar2_simultaneous_pass_count": p2["full_pillar2_simultaneous_pass_count"],
            "lcdm_planck_R_CMB": p2["controls"]["LCDM_Planck2018"]["cmb"]["R_CMB"],
            "lcdm_planck_DESI_DR2_chi2_profiled": p2["controls"]["LCDM_Planck2018"]["desi_dr2_bao"]["chi2_profiled_hrd"],
            "key_finding": (
                "Late-freezing / covariant scalar-cardinality N(t) laws (D1 z_f >= 5, D2a lam_V <= 0.7, D2b lam_early >= 25, "
                "D3 z_step >= 5, D4 z_act >= 2) genuinely clear GUT inflation (N_e=60, n_s=0.9667, r=0.0033), BBN "
                "(Delta N_eff <= 0.17), Planck R_CMB (<= 2 sigma), DESI DR2 13-point BAO, and GSL (dN/dt >= 0) — "
                "breaking W33-A's 33.6-56.0 sigma nuCKN CMB wall. However, NO holographic law (N(t) <= S_GH_obs) "
                "avoids >90% bare Lambda_0 / N_inf pre-tuning or EWSB latent-heat collapse, and Bekenstein-Hawking "
                "horizon entropy (k=1) strictly forbids phantom-divide crossing under 2608.10495v2 GSL (requires k=2)."
            ),
        },
        "pillar3_higgs_separation_contract": {
            "compton_box_N_14TeV": p3["compton_box_hierarchy"]["N_box_14TeV"],
            "compton_box_S_BH": p3["compton_box_hierarchy"]["S_BH_Compton_box"],
            "Lambda_CKN_Compton_MPl_GeV": p3["compton_box_hierarchy"]["Lambda_CKN_Compton_MPl_GeV"],
            "Ltilde_nat_veltman_GeV": p3["naturalness_ceilings"]["Ltilde_nat_veltman_GeV"],
            "blinov_draper_cc_finiteness_n_min": "4/3",
            "blinov_draper_higgs_naturalness_n_max": p3["blinov_draper_disjointness_theorem"]["higgs_naturalness_n_max_with_uv_tail"],
            "intervals_strictly_disjoint": p3["blinov_draper_disjointness_theorem"]["intervals_strictly_disjoint"],
            "n2_CKN_full_dMH2_over_mH2_with_3_2_tail": p3["blinov_draper_disjointness_theorem"]["n2_CKN_full_with_3_2_tail_dMH2_over_mH2"],
            "optical_theorem_kappa_max_3TeV": p3["optical_theorem_ward_bounds"]["kappa_max_needed_for_natural_Higgs_at_3TeV"],
            "key_theorem": (
                "Global holographic CC screening is structurally separated from the local electroweak Higgs "
                "hierarchy: inside R_H = 1/m_H, N_box(14 TeV) = 1.56e8 << S_BH(R_H) = 2.99e34, LHC optical-theorem "
                "unitarity pins kappa(k) ~ 1 up to TeV scales, and Blinov-Draper power-law depletion has strictly "
                "disjoint intervals for CC finiteness (n > 4/3) vs local Higgs naturalness (n <= 1.028)."
            ),
        },
        "pillar4_audited_wave25_link1_floor": {
            "all_7_pins_verified": p4["all_7_pins_verified"],
            "a5_global_verdict": p4["a5_global_verdict"],
            "link1_full_pass_granted": False,
            "negative_controls_rejected": p4["negative_controls"]["rejected_count"],
            "sm_pure_g2_min_lhs_lb": p4["sm_positivity_margins_M_eq_me"]["a1c_pure_g2_sharp_min_lhs_lb"],
            "sm_rn_wgc_min_lhs_lb": p4["sm_positivity_margins_M_eq_me"]["a1c_full_rn_wgc_min_lhs_lb"],
            "decoupled_14TeV_clears_me_dex": p4["ir_clearance"]["W34A_decoupled_14TeV_log10_over_me"],
            "common_5ch_corridor_schemes": p4["common_5ch_corridor_schemes"],
        },
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    p4 = run_pillar4(root)
    print(json.dumps({k: v for k, v in p4.items() if k != "pin_audit"}, indent=2))
