"""End-to-end verification tests for Wave 37 Track W37-A.

Tests all 4 pillars, AST zero-local-import cross-checker, Pure-Init Lean 4.36.0 certificate,
Arial-only PDF figures, frozen verdict classification, and strict hygiene invariants.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import re

from crosscheck_independent import audit_own_ast_zero_local_imports
from verdict import QUARANTINED_COMMITS, classify_verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
FIGURES_DIR = HERE / "figures"
BANNED_TOKEN_RE = re.compile("o" + "r" + "x", re.IGNORECASE)
HOME_PREFIX = "/" + "Users" + "/"


def _load(name: str) -> dict:
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"))


def test_p1_negative_shocks_otoc_and_repairs() -> None:
    p1 = _load("p1_results.json")
    assert p1["mpmath_dps"] >= 80
    sds = p1["sds4_shockwave"]
    assert abs(sds["w36c_zero_mode_green"]["theta_star_deg"] - 74.67813522940088) < 1e-12
    assert sds["w36c_zero_mode_green"]["zero_mode_integral_abs"] < 1e-75
    assert sds["max_hyp2f1_vs_kummer_legendre_rel_err"] < 1e-12
    assert sds["all_sub_nariai_l0_strictly_negative"] is True
    assert sds["all_sub_nariai_l1_strictly_positive"] is True
    assert sds["all_sub_nariai_h_avg_strictly_negative"] is True
    assert sds["small_m_recoil_dipole_coeff_err_vs_half"] < 2e-6

    otoc = p1["eikonal_otoc"]
    assert otoc["delta_0p5_closed_vs_contour_max_rel_err"] < 1e-70
    assert otoc["bh_strictly_le_1_all_z"] is True
    assert otoc["ds_positivity_violated_Favg_gt_1"] is True
    assert otoc["ds_cyclicity_violated_F12_ne_F14"] is True
    assert otoc["delta_0p5_peak_Favg"] > 1.47
    assert otoc["delta_1p0_peak_Favg"] > 2.37
    assert otoc["ds4_pure_recoil_cos2_avg_exact"] == "1/3"
    assert otoc["ds4_pure_recoil_lyapunov_over_H_exact"] == 2

    ck = p1["cui_kolchmeyer_non_traciality"]
    assert ck["hh_exact_trace_for_x_positive"] is True
    assert ck["hh_fails_cyclicity_for_x_negative"] is True
    assert ck["no_weight_rho_psi_restores_trace_for_x_negative"] is True
    assert abs(ck["contradiction_factor_at_same_E1_E4_exp_2pi"] - 535.4916555247647) < 1e-10

    rep = p1["candidate_repairs_audit"]
    assert rep["repair_1_stringy_regge_smearing"]["max_l0_spherical_avg_drift"] < 1e-70
    assert rep["repair_4_2612_04480_midpoint_screen_rules"]["valid_in_ds3_GN_zero_midpoint_scope"] is True
    assert rep["repair_4_2612_04480_midpoint_screen_rules"]["restores_4d_cyclicity_and_positivity"] is False
    assert rep["any_repair_restores_4d_gravitational_cyclicity_and_positivity"] is False

    flags = p1["summary_flags"]
    assert flags["p1_ds4_negative_shock_and_otoc_reproduced"] is True
    assert flags["p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity"] is False
    assert flags["p1_trace_positivity_and_non_traciality_obstructed_in_ds4"] is True


def test_p2_gravitons_self_energy_boost_and_phase() -> None:
    p2 = _load("p2_results.json")
    lin = p2["linearized_4d_gravitons"]
    assert lin["propagating_graviton_dof"] == 2
    assert lin["free_static_patch_2pt_ir_finite"] is True
    for row in lin["low_omega_mode_checks"]:
        assert abs(row["low_omega_scaling_exponent"] - 0.5) < 1e-8

    loop = p2["one_loop_self_energy_2611_02120"]
    assert Fraction(loop["gw_mode_1loop_single_log_coeff_exact"]) == Fraction(3041, 2304)
    assert Fraction(loop["gw_mode_finite_counterterm_coeff_exact"]) == Fraction(3041, 1536)
    assert loop["newton_potential_1loop_triple_log_Sds_coeff_exact"] == -8
    assert loop["grav_slip_1loop_double_log_Sds_coeff_exact"] == -16
    assert all(e["breaks_before_page_time_S_dS"] for e in loop["epochs"])

    boost = p2["subhorizon_boost_tradeoff_w34b"]
    assert boost["noncompact_so13_finite_dim_unitary_rep_exists"] is False
    assert boost["w34b_exact_rhs_fraction"] == "50/7"
    assert boost["w34b_exact_eps2_coeff_fraction"] == "137/252"
    assert boost["w34b_joint_vanishing_ruled_out"] is True
    assert boost["w34b_hard_edge_abs_err"] < 1e-14

    phase = p2["polchinski_sphere_phase_2511_01400"]
    assert phase["d4_pure_sphere_phase"] == -1
    assert phase["d4_with_observer_phase_universal"] == "-i"
    assert phase["d4_2511_01400_inverse_laplace_sign"] == 1
    assert phase["app_f_ds4_coeff_f14_exact"] == "-9/5"
    for row in phase["dimension_phase_table"]:
        assert row["with_observer_phase_re"] == 0 and row["with_observer_phase_im"] == -1
        assert row["count_density_2511_01400_phase_re"] == 1 and row["count_density_2511_01400_phase_im"] == 0


def test_p3_chiral_sm_and_flrw_cosmology() -> None:
    p3 = _load("p3_results.json")
    sm = p3["chiral_sm_and_scattering"]
    assert sm["n_weyl_fermions"] == 48
    assert sm["c_weyl_exact"] == "73/30"
    assert sm["a_euler_exact"] == "253/90"
    assert sm["str_a0_exact"] == -68

    cosmo = p3["flrw_cosmic_history"]
    hg = cosmo["horizon_entropy_growth"]
    assert hg["growth_dex_1e13_to_Planck18"] > 109.8
    assert hg["growth_dex_Starobinsky_to_Planck18"] > 110.1
    assert hg["S_rad_today_over_S_inf_dex"] > 75.5
    assert hg["S_SM_EWSB_over_S_inf_dex"] > 36.0

    vac = cosmo["ew_qcd_vacuum_energy_vs_fixed_H"]
    assert vac["DeltaV_EW_over_rho_Lambda_dex"] > 54.5
    assert vac["DeltaV_QCD_over_rho_Lambda_dex"] > 43.5

    obs = cosmo["algebraic_and_null_state_obstructions"]
    assert obs["clpw_type_ii1_survives_flrw_expansion"] is False
    assert obs["witten_2308_03663_unnormalizable_psi_hh_forces_type_ii_infty"] is True
    assert obs["avoids_w34a_Nt_and_null_state_paradox"] is False


def test_p4_wave25_link1_floor_crosscheck_lean_and_figures() -> None:
    p4 = _load("p4_wave25_link1_floor.json")
    assert p4["all_5_of_5_sha256_verified"] is True
    assert p4["all_3_schemes_exact_fraction_hierarchy_verified"] is True
    assert p4["p4_wave25_link1_floor_verified"] is True
    assert p4["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert p4["link1_full_pass"] is False
    assert p4["link3_full_pass"] is False
    assert p4["link4_day0_pass"] is False
    assert p4["gate5_credit"] == "OPEN"
    assert p4["fabricated_proxy_spectrum_used"] is False

    ast_res = audit_own_ast_zero_local_imports()
    assert ast_res["zero_local_imports_verified"] is True

    xc = _load("crosscheck_results.json")
    assert xc["all_checks_passed"] is True
    assert xc["checks_passed"] == xc["checks_total"] >= 20
    assert xc["max_rel_err"] < 1e-10

    lean = _load("lean_status.json")
    assert lean["lean_certificate_verified"] is True
    assert lean["lean_version_4_36_0"] is True
    assert lean["pure_init_zero_external_imports"] is True
    assert lean["public_theorem_count"] >= 10
    assert lean["mutations_rejected"] == lean["mutations_total"] >= 8
    assert lean["forbidden_axioms_found"] == []

    fa = _load("figure_audit.json")
    assert fa["figure_count"] >= 2
    assert fa["dpi"] == 300
    assert fa["font_family"] == "Arial"
    assert fa["palette"] == "Okabe-Ito"
    assert fa["all_pdfs_arial_embedded"] is True
    for entry in fa["figures"]:
        assert (HERE / entry["png"]).exists()
        assert (HERE / entry["pdf"]).exists()


def test_frozen_verdict_and_strict_hygiene() -> None:
    verdict_json = _load("verdict.json")
    assert verdict_json["verdict"] == "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH"
    assert len(verdict_json["obstruction_reasons"]) == 3
    recheck = classify_verdict(
        {"governance": verdict_json["governance"], **verdict_json["flags"]}
    )
    assert recheck == verdict_json
    for sha in QUARANTINED_COMMITS:
        assert verdict_json["governance"]["quarantine_exit_codes"][sha] == 1

    # Strict hygiene across all text files in track directory (no home paths, no banned token)
    for ext in ("*.py", "*.json", "*.lean", "*.md"):
        for fp in HERE.rglob(ext):
            text = fp.read_text(encoding="utf-8")
            assert HOME_PREFIX not in text, f"Home-path leak in {fp.name}"
            assert BANNED_TOKEN_RE.search(text) is None, f"Banned token in {fp.name}"
