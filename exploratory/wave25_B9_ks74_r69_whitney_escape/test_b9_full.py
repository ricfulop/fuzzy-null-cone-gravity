"""Comprehensive verification test suite for Wave 25 Lane B9 (W1..W6, Lean 4, AST zero-import, hygiene)."""

from __future__ import annotations

import subprocess
import sys
from fractions import Fraction
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b9_common import D00_FROZEN_SHAS, GATE_PATH, VERDICT_PATH, sha256_file, strict_load_json, verify_upstream_pins
from reproduce import check_banned_token_and_controls, check_every_leaf_tamper, check_w5a_ast_zero_import, run_check
from verdict import evaluate_b9_verdict


def test_d00_files_strictly_immutable() -> None:
    assert sha256_file(GATE_PATH) == D00_FROZEN_SHAS["design_gate.json"]
    assert sha256_file(VERDICT_PATH) == D00_FROZEN_SHAS["verdict.py"]


def test_all_9_upstream_pins_verified() -> None:
    audit = verify_upstream_pins()
    assert audit["all_upstream_pins_verified"] is True
    assert audit["upstream_pins_count"] == 9


def test_w1_whitney_factorization_nogo() -> None:
    w1 = strict_load_json(LANE_DIR / "results/w1_whitney_d96_audit.json")
    assert w1["classification"] == "FACTORIZED_INTO_BRANE_PAIRS"
    assert w1["all_degrees_strictly_Sym_k_U_W"] is True
    assert w1["all_other_77_active_rays_v0_le_0"] is True
    assert w1["chow_ring_cross_check_vs_b8a"]["b8a_kappa_entries_checked"] == 570
    assert w1["chow_ring_cross_check_vs_b8a"]["exact_match"] is True
    assert w1["nonlocal_all_bulk_o7_recombination_audit"]["all_16_bulk_o7_4D_section_count"] == 5
    assert w1["nonlocal_all_bulk_o7_recombination_audit"]["all_16_bulk_o7_6D_section_count"] == 7
    assert w1["w1_whitney_proper_nonfactorized"] is False
    assert w1["w1_split_brane_escape_viable"] is False
    assert w1["w1_whitney_escape_viable"] is False


def test_w2_nonambient_k3_primitivity_and_nikulin() -> None:
    w2 = strict_load_json(LANE_DIR / "results/w2_nonambient_k3_nikulin_audit.json")
    assert w2["blowup_pure_exceptional_nogo"]["proved"] is True
    assert w2["blowup_pure_exceptional_nogo"]["lifts_checked"] == 81
    assert w2["ambient_chirality_clean_nogo"]["proved"] is True
    assert w2["ambient_chirality_clean_nogo"]["d96_toric_curves_count"] == 19
    lat = w2["minimal_k3_ambient_lattice"]
    assert lat["rank"] == 12 and lat["det"] == -80 and lat["is_even"] is True
    assert lat["snf_invariant_factors"] == [1] * 10 + [2, 40]
    prim = w2["exact_primitivity_and_nikulin_gluing"]
    assert prim["total_elements_in_A_Lambda"] == 80
    assert prim["f_half_is_unique_nonzero_isotropic_element"] is True
    assert prim["lambda_amb_strictly_primitive_in_H2_K3"] is True
    assert prim["nikulin_primitivity_margin_rkT_minus_ellA"] == 8
    assert Fraction(w2["w2_min_tadpole_cost_quotient"]) == Fraction(4)
    assert Fraction(w2["w2_available_w2_margin_quotient"]) == Fraction(35, 2)
    assert w2["w2_nonambient_escape_viable"] is True


def test_w3_lefschetz_bijection_and_w2_action_barrier() -> None:
    w3 = strict_load_json(LANE_DIR / "results/w3_odd_flux_e3_audit.json")
    assert w3["total_O3_planes_verified"] == 34
    assert w3["total_rigid_E3_checked"] == 58
    assert w3["rigid_E3_with_h11_minus_eq_0_count"] == 54
    assert w3["rigid_E3_with_h11_minus_gt_0_rays"] == [2, 11, 62, 79]
    assert w3["exact_bijection_h11_minus_eq_1_iff_delta0_obstructed"] is True
    bar = w3["w2_action_barrier_analysis"]
    assert bar["exceeds_ln_inv_W0_before_divisor_volume"] is True
    assert bar["all_saddle_levels_exceed_ln_inv_W0"] is True
    assert bar["flux_action_penalty_pi_over_2gs"] > 13.1
    assert bar["ln_inv_W0"] < 8.1
    assert w3["w3_geometrically_admissible_at_delta0_per_2611_05480_thm2"] is True
    assert w3["w3_viable_at_O1_Pfaffians_on_w2"] is False
    assert w3["w3_odd_flux_escape_viable"] is False


def test_w4_r_star_farkas_walls_and_50dps_sugra_hessian() -> None:
    w4 = strict_load_json(LANE_DIR / "results/w4_full_rank_r69_w2_kahler_hessian.json")
    assert w4["r_star_primal_dual_audit"]["exact_R_star"] == "107/39"
    assert w4["r_star_primal_dual_audit"]["strong_duality_exact"] is True
    fw = w4["exact_farkas_stretched_cy3_walls"]
    assert fw["E_93_hirzebruch_F2"]["exact_tau_s_lower_bound_coeff_of_c_sq"] == "20"
    assert fw["E_85_hirzebruch_F2"]["exact_tau_s_lower_bound_coeff_of_c_sq"] == "17"
    assert fw["universal_c_eq_1_bounds_w2_5shell"]["E_93_log10_exp_2pi_tau_E_min"] > 456.0
    for key in ("cy3_stretched_tip", "cy3_slp_minimax"):
        pt = w4["live_sugra_points"][key]
        assert pt["passes_bbhl_0p05_control"] is True
        assert pt["K_metric_spd"] is True
        assert pt["tachyon_count_m2_le_0_of_146"] == 0
        assert pt["tachyon_count_below_BF_of_146"] == 0
        assert pt["no_scale_rel_diff"] < 1e-12
        fd = pt["mpmath_50dps_fd_audit"]
        assert fd["passes_1e_6_gate"] is True
        assert fd["passes_dw_1e_10_gate"] is True
        assert fd["max_fd_relative_error_overall"] < 1e-18
    assert w4["w4_full_rank_73_classification"] == "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME"
    assert w4["link4_day0_pass_claimed"] is False
    assert w4["fabricated_proxy_spectrum_used"] is False


def test_w5a_zero_import_crosscheck_and_ast() -> None:
    ast_res = check_w5a_ast_zero_import()
    assert ast_res["zero_local_or_peer_imports"] is True
    w5a = strict_load_json(LANE_DIR / "results/w5a_zero_import_crosscheck.json")
    assert w5a["all_crosschecks_passed"] is True
    assert w5a["w2_crosscheck"]["discriminant_group_size_checked"] == 80
    assert w5a["w2_crosscheck"]["unique_nonzero_isotropic_count"] == 1
    assert w5a["w3_crosscheck"]["exact_4_of_58_odd_e3_rays"] == [2, 11, 62, 79]
    assert w5a["w4_crosscheck"]["exact_E93_farkas_lb_20_verified"] is True
    assert w5a["w4_crosscheck"]["exact_E85_farkas_lb_17_verified"] is True


def test_w5b_lean_pure_init_and_mutants() -> None:
    w5b = strict_load_json(LANE_DIR / "results/w5b_lean_status.json")
    assert w5b["w5b_lean_pure_init_pass"] is True
    assert w5b["pure_init_zero_imports"] is True
    assert w5b["compile_returncode"] == 0
    assert w5b["compile_zero_warnings"] is True
    assert w5b["theorem_count"] >= 30
    assert w5b["uses_classical_choice"] is False
    assert w5b["mutants_killed"] == w5b["mutants_total"] >= 12


def test_w6_handoff_verdict_and_tamper() -> None:
    handoff = strict_load_json(LANE_DIR / "wave25_handoff.json")
    ve = evaluate_b9_verdict(handoff["verdict_summary_inputs"])
    assert ve["valid"] is True
    assert ve["verdict"] == "B9-CONDITIONAL-NONAMBIENT-OR-WHITNEY-ESCAPE"
    assert ve["viable_escape_routes"] == ["W2_NONAMBIENT_K3_FLUX"]
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_day0_pass_claimed"] is False
    tamper = check_every_leaf_tamper(handoff)
    assert tamper["tamper_coverage_pct"] == 100.0


def test_figure_pdf_arial_only_fonts() -> None:
    pdf_path = LANE_DIR / "figures/b9_ks74_r69_escape_audit.pdf"
    assert pdf_path.exists() and pdf_path.stat().st_size > 10_000
    proc = subprocess.run(["pdffonts", str(pdf_path)], capture_output=True, text=True, check=True)
    lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        font_name = ln.split()[0]
        assert "Arial" in font_name, f"Non-Arial font embedded in PDF: {font_name}"


def test_hygiene_and_reproduce_check() -> None:
    hyg = check_banned_token_and_controls()
    assert hyg["clean"] is True
    res = run_check()
    assert res["check_passed"] is True
