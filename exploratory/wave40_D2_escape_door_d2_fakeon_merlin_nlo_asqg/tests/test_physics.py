"""Comprehensive physics, formal-verification, figure, and governance test suite for W40-D2."""

from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

TRACK_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
ARTIFACT_DIR = REPO_ROOT / "artifacts" / "wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07"


def _load_strict(name: str) -> dict[str, Any]:
    def _reject(tok: str) -> Any:
        raise ValueError(f"Non-RFC-8259 token {tok}")
    return json.loads((RESULTS_DIR / name).read_text(encoding="utf-8"), parse_constant=_reject)


def test_p1_sm48_heat_kernel_and_width() -> None:
    p1 = _load_strict("p1_fakeon_merlin_sm48.json")
    hk = p1["sm48_heat_kernel"]
    assert hk["n_real_scalars"] == 4
    assert hk["n_weyl_fermions"] == 48
    assert hk["n_gauge_vectors"] == 12
    assert Fraction(hk["c_weyl_48"]) == Fraction(73, 30)
    assert Fraction(hk["a_euler_48"]) == Fraction(253, 90)
    assert hk["str_a0_48"] == -68
    assert Fraction(hk["str_k1_fermion_plus_vector"]) == 0
    assert Fraction(hk["str_k1_minimal"]) == Fraction(2, 3)
    assert Fraction(hk["str_k1_conformal"]) == 0
    assert Fraction(hk["width_coeff_over_pi_sm48"]) == Fraction(73, 240)
    assert Fraction(hk["width_coeff_over_pi_gsf"]) == Fraction(293, 960)
    assert Fraction(hk["a1c_pure_g2_slope"]) == Fraction(-3243, 125)
    assert Fraction(hk["a1c_breach_ratio_sq"]) == Fraction(3243, 250)
    assert math.isclose(hk["a1c_breach_M_over_M2"], math.sqrt(3243 / 250), rel_tol=1e-12)


def test_p1_kubo_kugo_anti_instability_and_matsui_trilemma() -> None:
    p1 = _load_strict("p1_fakeon_merlin_sm48.json")
    kk = p1["kubo_kugo_sweep_summary"]
    assert kk["all_points_anti_unstable"] is True
    assert kk["max_sum_rule_defect"] < 1e-49
    assert kk["min_Z_plus_Zstar"] > 1.7
    b7 = p1["merlin_exact_first_sheet_sweep"][7]
    assert b7["kubo_kugo_sum_rule_defect"] < 1e-56
    assert math.isclose(b7["m2_over_mp"], 0.720906, rel_tol=1e-6)
    assert math.isclose(b7["Z_plus_Zstar"], 1.968546, rel_tol=1e-5)
    assert math.isclose(b7["continuum_C"], 0.968546, rel_tol=1e-5)
    assert b7["dt_merlin_over_dt_fakeon_tree"] > 15.0

    fk = p1["fakeon_cutkosky_and_peak_uncertainty"]
    assert fk["tree_fakeon_cut_vanishes_identically"] is True
    assert fk["dE_min_over_m2"] > 0.02

    mt = p1["matsui_interferometric_trilemma"]
    assert mt["uv_cancellation_sum"] == "1 - 4/3 + 1/3 = 0"
    assert mt["max_fakeon_acausal_advanced_shift"] > 0.022
    assert len(p1["held_lim_bh_instability"]) == 5


def test_p2_hidden_partner_and_pt_qg_obstructions() -> None:
    p2 = _load_strict("p2_partner_pt_dualiho_cc.json")
    bp = p2["buoninfante_hidden_partner"]
    assert len(bp["benchmarks"]) >= 3
    for row in bp["benchmarks"]:
        assert row["Z_plus_Zstar_anti_instability"] > 1.7
        assert row["negative_norm_one_particle_state_persists"] is True
        assert row["observable_negative_probabilities_ruled_out"] is False
        assert row["curved_non_asymptotically_flat_extension_proved"] is False

    pt = p2["kuntz_pt_qg"]
    assert pt["free_theory_eta_equals_identity"] is True
    assert pt["sm48_interaction_hermitian"] is False
    assert pt["sm48_coupling_factor_squared"] == -1
    assert pt["reproduces_stelle_static_weakening_via_i_squared"] is True
    assert pt["triggers_matsui_trilemma"] is True
    assert pt["nonperturbative_eta_constructed_for_interacting_qg_sm48"] is False


def test_p2_dual_iho_four_obstructions_and_cc_vise() -> None:
    p2 = _load_strict("p2_partner_pt_dualiho_cc.json")
    diho = p2["kumar_marto_dual_iho"]
    for row in diho["pv_3d_fourier_verification"]:
        assert row["rel_err"] < 1e-44
    for row in diho["physical_t_channel_poles"]:
        assert -1.0 < row["cos_theta_pole"] < 1.0
        assert row["pole_inside_physical_scattering_region"] is True
    lp = diho["uv_landau_pole_sm48"]
    assert Fraction(lp["sm48_acceleration_ratio"]) == Fraction(545, 399)
    assert math.isclose(lp["table"][4]["mu_landau_over_MP_sm48_if_lt_1e12"], 17.571374, rel_tol=1e-5)
    assert diho["jodlowski_local_hermitian_pvp_realizable"] is False
    assert diho["euclidean_action_bounded_below"] is False

    cc = p2["cc_vise_and_pure_r_plus_r2"]
    assert cc["str_a0_sm48"] == -68
    assert cc["str_a0_sm48_plus_full_qg_bosons"] == -60
    assert cc["ew_overshoot_dex"] > 54.0
    assert cc["qcd_overshoot_dex"] > 43.0
    assert cc["dynamical_cc_screening_dex_branch_a"] == 0.0
    assert cc["quartic_proper_time_overshoots"][0]["overshoot_dex_sm48"] > 62.0
    assert cc["quartic_proper_time_overshoots"][-1]["overshoot_dex_sm48"] > 121.0


def test_p3_nlo_yukawa_and_lorentzian_spectral_sm48() -> None:
    p3 = _load_strict("p3_lorentzian_nlo_asqg_sm48.json")
    ny = p3["nlo_yukawa_sm48"]
    assert ny["nlo_fp_survives_sm48_euclidean"] is True
    assert ny["unified_lorentzian_nlo_flow_solved"] is False
    ev48 = ny["evaluations"]["SM48_at_g0p17"]
    ev45 = ny["evaluations"]["SM45_at_g0p17"]
    assert ev48["theta_y_NLO_7x7"] > ev45["theta_y_NLO_7x7"] > 0.85
    assert ev48["nnlo_frac_positive"] == 1.0

    ls = p3["lorentzian_spectral_sm48"]
    assert Fraction(ls["exact_ir_boost"]["pi_A_TT_total"]) == Fraction(69, 20)
    assert Fraction(ls["exact_uv_ghost_threshold_eta_TT"]) == Fraction(10, 11)
    assert ls["harmonic_gauge_spectral_sm48"]["all_rho_TT_positive"] is True
    assert ls["harmonic_gauge_spectral_sm48"]["uhp_pole_free_certified"] is True
    assert ls["harmonic_gauge_spectral_sm48"]["herglotz_uhp_min_im"] > 0.25
    assert ls["knorr_phase_wrapping_sm48"]["knorr_propagator_normalizable"] is False
    assert math.isclose(ls["knorr_phase_wrapping_sm48"]["g_wrap_beta_p1_float"], 96 * math.pi / 395, rel_tol=1e-12)


def test_p3_gauge_positivity_clash_and_cc_vise() -> None:
    p3 = _load_strict("p3_lorentzian_nlo_asqg_sm48.json")
    pg = p3["positivity_gauge_clash_and_vertices"]
    eps = pg["eichhorn_pedersen_schiffer_2405_08862"]
    assert eps["fp_published_Lambda0p05"]["both_positivity_bounds_hold"] is True
    assert eps["ir_endpoint_positivity_holds_at_beta_m_inf"] is True
    assert eps["gauge_positivity_clash"]["de_donder_gauge_convention_identical"] is True
    assert eps["gauge_positivity_clash"]["simultaneous_lorentzian_spectral_and_4photon_positivity_gauge_overlap_empty"] is True
    mv = pg["minimal_vertex_nonlocal_fy_theorem"]
    assert Fraction(mv["eta_flip_exact"]) == Fraction(28, 13)
    assert mv["strictly_above_eta_2_wall"] is True

    cc = p3["asqg_cc_vise"]
    assert cc["dynamical_ew_qcd_screening_dex"] == 0.0
    assert cc["lambda_ir_zero_imposed_by_hand_in_lorentzian_flows"] is True
    assert cc["ew_overshoot_dex"] > 54.0
    assert cc["qcd_overshoot_dex"] > 43.0


def test_p4_lean_crosscheck_figures_and_frozen_verdict() -> None:
    ln = _load_strict("lean_verification.json")
    assert ln["lean_passed"] is True
    assert ln["pure_init_no_mathlib"] is True
    assert ln["zero_warnings"] is True
    assert ln["forbidden_token_hits"] == {}
    assert ln["forbidden_axioms_found"] == []
    assert ln["theorem_count"] == 16
    assert ln["mutations_killed"] == 12
    assert ln["mutations_total"] == 12

    cc = _load_strict("crosscheck_independent.json")
    assert cc["crosscheck_passed"] is True
    assert cc["ast_audit"]["ast_verified_zero_local_imports"] is True
    assert cc["crosscheck_count"] == 15
    assert cc["crosscheck_passed_count"] == 15

    fa = _load_strict("figure_audit.json")
    assert fa["figure_count"] == 2
    assert fa["all_pdfs_arial_only_embedded"] is True

    p4 = _load_strict("p4_wave25_and_verdict.json")
    assert p4["wave25_live_replay"]["pinned_files_verified_count"] == 5
    assert all(p4["wave25_live_replay"]["assertions"].values())
    assert p4["git_and_task0_governance"]["quarantined_non_ancestors_verified"] is True
    assert p4["git_and_task0_governance"]["task0_immutable_verified"] is True
    assert p4["git_and_task0_governance"]["task0_git_diff_bytes"] == 0

    vo = p4["frozen_verdict_output"]
    assert vo["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert vo["integrity_passed"] is True
    assert vo["breaching_schemes"] == []
    assert vo["branch_a_all_obstructed"] is True
    assert vo["branch_b_all_obstructed"] is False
    assert vo["all_cc_obstructed"] is True
    assert vo["unclosed_open_gap_schemes"] == ["B1_lorentzian_nlo_asqg_sm48"]


def test_hygiene_zero_banned_acronym_and_zero_home_leaks() -> None:
    banned_re = re.compile(chr(111) + chr(114) + chr(120), flags=re.IGNORECASE)
    home_prefix = "/" + "Users" + "/"
    for root_dir in (TRACK_DIR, ARTIFACT_DIR):
        if not root_dir.exists():
            continue
        for fpath in root_dir.rglob("*"):
            if not fpath.is_file():
                continue
            parts = fpath.relative_to(root_dir).parts
            if ".lake" in parts or "__pycache__" in parts or ".pytest_cache" in parts:
                continue
            if fpath.suffix.lower() not in {".py", ".json", ".md", ".lean", ".toml", ".txt", ""}:
                continue
            txt = fpath.read_text(encoding="utf-8", errors="ignore")
            assert not banned_re.search(txt), f"Banned acronym in {fpath}"
            assert home_prefix not in txt, f"Home path leak in {fpath}"
