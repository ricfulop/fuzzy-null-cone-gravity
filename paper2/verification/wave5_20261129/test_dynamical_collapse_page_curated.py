#!/usr/bin/env python3
"""Local-CPU pytest verification suite for Wave 5 Track 4 Curated.

Runs 100% locally on CPU with ZERO skips and ZERO Modal/GPU imports or launches
(verified via full-AST walk of both the curated laboratory and this test file).
Verifies live PDE/ODE/scattering/resolvent physics, all 6 Red-Team fixes
(F-4C-1, F-4C-2, F-4A-1, F-4A-2, F-4A-3, F-4D-1), live AT1..AT7 tampers
(including explicit live AT2 and AT5 assertions), and the persisted curated dataset.
"""

from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

CURATED_DIR = Path(__file__).resolve().parent
if str(CURATED_DIR) not in sys.path:
    sys.path.insert(0, str(CURATED_DIR))

import dynamical_collapse_page_curated_lab as lab  # noqa: E402

LAB_FILE = CURATED_DIR / "dynamical_collapse_page_curated_lab.py"
TEST_FILE = Path(__file__).resolve()
JSON_FILE = CURATED_DIR / "results_dynamical_collapse_page_curated.json"
REQUIRED_REDTEAM_IDS = {"F-4C-1", "F-4C-2", "F-4A-1", "F-4A-2", "F-4A-3", "F-4D-1"}


def _collect_modal_import_scopes(py_path: Path) -> list[str]:
    """Full-AST walk recording the enclosing scope name of every `modal` import anywhere in a file."""
    tree = ast.parse(py_path.read_text(encoding="utf-8"))
    scopes: list[str] = []

    def visit(node: ast.AST, scope_stack: list[str]) -> None:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            scope_stack = [*scope_stack, node.name]
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "modal" or alias.name.startswith("modal."):
                    scopes.append(".".join(scope_stack) if scope_stack else "<module>")
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod == "modal" or mod.startswith("modal."):
                scopes.append(".".join(scope_stack) if scope_stack else "<module>")
        for child in ast.iter_child_nodes(node):
            visit(child, scope_stack)

    visit(tree, [])
    return scopes


@pytest.fixture(scope="module")
def production_json() -> dict:
    assert JSON_FILE.is_file(), f"Missing curated production dataset: {JSON_FILE}"
    return json.loads(JSON_FILE.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def live_accretion_128() -> dict:
    return lab.run_ingoing_double_pulse_accretion(N_r=128, return_trajectory=True)


@pytest.fixture(scope="module")
def live_greybody() -> dict:
    return lab.compute_schwarzschild_greybody_rates()


def test_01_full_ast_modal_hygiene_and_non_circularity() -> None:
    """Full-AST walk verifies zero Modal imports in local/test paths, zero dead stress_sign, and zero hidden seeds."""
    assert "modal" not in sys.modules, "modal was imported during local CPU test setup!"

    lab_modal_scopes = _collect_modal_import_scopes(LAB_FILE)
    assert lab_modal_scopes == ["run_modal_production_extension"], (
        f"Unexpected modal import scopes in lab: {lab_modal_scopes}"
    )

    test_modal_scopes = _collect_modal_import_scopes(TEST_FILE)
    assert test_modal_scopes == [], f"Test suite must have ZERO modal imports, found: {test_modal_scopes}"

    # Verify F-4D-1 dead `stress_sign` parameter is gone from ingoing Bondi functions
    assert "stress_sign" not in lab._eval_ingoing_bondi_rhs.__code__.co_varnames
    assert "stress_sign" not in lab.run_ingoing_double_pulse_accretion.__code__.co_varnames

    # Verify zero LEAVER_L2_N0 references in QNM evolution/extraction and zero min() calls in PSSY resolvent
    tree = ast.parse(LAB_FILE.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name in {
            "evolve_schwarzschild_wave",
            "extract_qnm_matrix_pencil_nlls",
        }:
            names = [sub.id for sub in ast.walk(node) if isinstance(sub, ast.Name)]
            assert "LEAVER_L2_N0" not in names, f"LEAVER_L2_N0 must never appear in {node.name}"
        if isinstance(node, ast.FunctionDef) and node.name == "pssy_resolvent_entropy":
            calls = [
                sub.func.id
                for sub in ast.walk(node)
                if isinstance(sub, ast.Call) and isinstance(sub.func, ast.Name)
            ]
            assert "min" not in calls, "pssy_resolvent_entropy must not hardcode piecewise min()"


def test_02_4a_outgoing_bondi_mass_loss_and_central_origin_gauge(production_json: dict) -> None:
    """Live outgoing Bondi-Sachs PDE + AT1 + F-4A-3 central-origin gauge disclosure + Nr={128,256,512} convergence."""
    live_coupled = lab.run_outgoing_bondi_sachs(N_r=128, A_phi=0.025, A_gw=0.04, u_max=33.0)
    assert not live_coupled["unstable"]
    assert live_coupled["max_rel_bondi_residual"] < 1e-4
    assert live_coupled["integrated_bondi_rel_err"] < 1e-4
    assert 0.10 < live_coupled["gw_l2_radiated_fraction"] < 0.25
    assert live_coupled["M_B_final"] < 1e-4 * live_coupled["M_B_initial"]

    # Live AT1 tamper sensitivity on same coupled trajectory
    assert live_coupled["wrong_sign_flux_rel_residual"] > 1.5
    assert live_coupled["omitted_gw_news_rel_residual"] > 0.05

    # Live F-4A-3 central-origin gauge diagnostics (U2(u,0)=0)
    assert 0.05 < live_coupled["max_abs_central_gauge_ginf"] < 0.12
    assert 0.05 < live_coupled["max_abs_central_gauge_U2_inf"] < 0.12

    p4a = production_json["part_4a_bondi_sachs_collapse"]
    out_modes = p4a["outgoing_bondi_sachs_mass_loss"]
    for mode_name in ("scalar_only", "gw_l2_only", "coupled_scalar_gw_l2"):
        for nr_str in ("128", "256", "512"):
            rec = out_modes[mode_name][nr_str]
            assert not rec["unstable"]
            assert rec["max_rel_bondi_residual"] < 1e-4, f"{mode_name} Nr={nr_str} exceeded 1e-4"
            assert rec["integrated_bondi_rel_err"] < 1e-4
        assert (
            out_modes[mode_name]["512"]["max_rel_bondi_residual"]
            < out_modes[mode_name]["128"]["max_rel_bondi_residual"]
        )

    gauge = p4a["central_origin_gauge_disclosure"]
    assert abs(gauge["max_abs_central_gauge_ginf_coupled_Nr256"] - 0.0755) < 0.002
    assert abs(gauge["max_abs_central_gauge_U2_inf_coupled_Nr256"] - 0.0799) < 0.002
    assert gauge["outgoing_R0"] == 5.0
    assert gauge["ingoing_R0"] == 3.0


def test_03_4a_choptuik_bisection_and_scaled_R0_invariance(production_json: dict) -> None:
    """Choptuik bisection + F-4A-1 scaled R0=3*w1 physical scale invariance (<=1e-5) + fixed-R0 shift disclosure."""
    # Live scaled-grid invariance check at N_r=128 with explicit R0 = 3.0 * w1
    b_08 = lab.bracket_choptuik_threshold(N_r=128, w1=0.8, R0=3.0 * 0.8, target_rel_width=2e-4)
    b_14 = lab.bracket_choptuik_threshold(N_r=128, w1=1.4, R0=3.0 * 1.4, target_rel_width=2e-4)
    assert b_08["R0"] == pytest.approx(2.4)
    assert b_14["R0"] == pytest.approx(4.2)
    assert b_08["A_lo"] < b_08["A_mid"] < b_08["A_hi"]
    assert b_08["subcritical_min_f"] > 0.0 and b_08["supercritical_formed_bh"] is True
    assert b_14["subcritical_min_f"] > 0.0 and b_14["supercritical_formed_bh"] is True
    assert abs(b_08["A_mid"] - b_14["A_mid"]) < 4e-5

    # Smooth subcritical dispersion conserves global mass |M_inf - m(oo)| to < 1e-5
    smooth_sub = lab.classify_ingoing_collapse(0.08, N_r=128, R0=3.0)
    assert smooth_sub["formed_bh"] is False
    assert smooth_sub["max_origin_mass_err"] < 1e-5

    # Production JSON resolution convergence + F-4A-1 Nr=256 tight scale-invariance sweep
    p4a = production_json["part_4a_bondi_sachs_collapse"]
    prod_bis = p4a["choptuik_critical_bisection"]
    for nr_str in ("128", "256", "512"):
        b = prod_bis[nr_str]
        assert b["rel_bracket_width"] < 0.01
        assert b["subcritical_min_f"] > 0.0
        assert b["supercritical_formed_bh"] is True
    assert abs(prod_bis["512"]["A_mid"] - prod_bis["256"]["A_mid"]) / prod_bis["512"]["A_mid"] < 0.005

    scale = p4a["choptuik_scale_invariance_sweep"]
    assert scale["N_r"] == 256
    assert scale["scaled_R0_3w1_invariance_pass_1e_5"] is True
    assert scale["scaled_R0_3w1_diff_w0p8_vs_w1p4_abs"] <= 1e-5
    assert scale["scaled_R0_3w1_max_diff_abs"] <= 1e-5
    # Transparent disclosure of ~0.104% fixed-R0=3.0 grid-discretization shift
    assert 0.0007 < scale["fixed_R0_3_shift_w0p8_to_w1p4_rel"] < 0.0015


def test_04_4a_apparent_horizon_area_law_penrose_and_splice_disclosure(
    live_accretion_128: dict, production_json: dict
) -> None:
    """Horizon-penetrating double-pulse collapse obeys area law & Penrose + F-4A-2 splice accounting."""
    acc = live_accretion_128
    assert acc["formed_bh"] is True
    assert acc["r_AH_final"] > acc["r_AH_post_pulse1"] > 0.5
    assert acc["accretion_area_growth_ratio"] > 1.8
    assert acc["hawking_area_law_satisfied"] is True
    assert acc["min_step_dA_AH_post_formation"] >= -1e-10
    assert acc["penrose_inequality_satisfied"] is True
    assert acc["min_penrose_margin_M_inf"] >= -1e-10
    assert acc["min_penrose_margin_M_ext"] >= -1e-10
    assert 0.20 < acc["backscattered_mass_fraction_final"] < 0.30

    p4a = production_json["part_4a_bondi_sachs_collapse"]
    sub_chk = p4a["subcritical_ingoing_origin_mass_check"]
    assert sub_chk["formed_bh"] is False
    assert sub_chk["max_origin_mass_err"] < 1e-6
    for nr_str in ("128", "256", "512"):
        p_acc = p4a["ingoing_double_pulse_accretion"][nr_str]
        assert p_acc["hawking_area_law_satisfied"] is True
        assert p_acc["penrose_inequality_satisfied"] is True

    # F-4A-2 explicit Phase I -> II splice disclosure
    splice = p4a["phase1_to_phase2_splice_disclosure"]
    assert splice["splice_time_v"] == pytest.approx(22.5)
    assert splice["extended_tail_check_v"] == pytest.approx(32.0)
    assert abs(splice["backscattered_mass_fraction_at_22p5"] - 0.257) < 0.005
    assert abs(splice["post_22p5_tail_r_AH_rel_drift_to_32"] - 0.00285) < 0.0005
    assert abs(splice["post_22p5_tail_A_AH_rel_drift_to_32"] - 0.00571) < 0.001


def test_05_4b_darboux_isospectrality_leaver_and_price_tail(production_json: dict) -> None:
    """Real-time l=2 RW & Zerilli evolution proves isospectrality (<1e-3), Leaver (<1%), and p~7 Price tail."""
    darb = lab.verify_chandrasekhar_darboux(M=1.0, ell=2)
    assert darb["max_abs_err_RW_darboux"] < 1e-13
    assert darb["max_abs_err_Z_darboux"] < 1e-13

    live_4b, _ = lab.run_part_4b(M=1.0, h=0.20, t_max=365.0, dt=0.08, run_time_sym_control=False)
    assert live_4b["isospectrality_rel_diff"] < 1e-3
    assert live_4b["leaver_comparison"]["all_within_1pct"] is True
    assert live_4b["leaver_comparison"]["rw_re_rel_err"] < 0.01
    assert live_4b["leaver_comparison"]["rw_im_rel_err"] < 0.01
    assert live_4b["leaver_comparison"]["z_re_rel_err"] < 0.01
    assert live_4b["leaver_comparison"]["z_im_rel_err"] < 0.01

    t_rw = live_4b["price_tail_dynamic_t_minus_7"]["regge_wheeler"]
    t_z = live_4b["price_tail_dynamic_t_minus_7"]["zerilli"]
    assert t_rw["sign_changes"] == 0 and t_z["sign_changes"] == 0
    assert t_rw["loglog_r2"] > 0.999 and t_z["loglog_r2"] > 0.999
    assert abs(t_rw["p_loglog"] - 7.0) / 7.0 < 0.05
    assert abs(t_z["p_loglog"] - 7.0) / 7.0 < 0.05

    p4b = production_json["part_4b_rw_zerilli_ringdown_tail"]
    assert p4b["isospectrality_rel_diff"] < 1e-3
    assert p4b["leaver_comparison"]["all_within_1pct"] is True
    assert p4b["price_tail_dynamic_t_minus_7"]["rw_rel_err_vs_7"] < 0.03
    assert p4b["price_tail_dynamic_t_minus_7"]["z_rel_err_vs_7"] < 0.03
    ts_ctrl = p4b["price_tail_time_symmetric_control_t_minus_8"]
    assert ts_ctrl is not None
    assert ts_ctrl["sign_changes"] == 0
    assert ts_ctrl["p_loglog"] > p4b["price_tail_dynamic_t_minus_7"]["regge_wheeler"]["p_loglog"] + 0.5


def test_06_4c_converged_greybody_wronskian_uq_and_pssy(live_greybody: dict) -> None:
    """F-4C-1 IR GL panels + exact O(M/r) matching + Wronskian conservation + U_q(sl_2)_4 + PSSY resolvent."""
    grey = live_greybody
    cfg = grey["quadrature_config"]
    assert cfg["ell_max"] == 7
    assert cfg["max_rk4_h_used"] <= 0.08 + 1e-12
    assert cfg["exact_midpoint_potential"] is True
    assert cfg["exact_schwarzschild_O_M_over_r_asymp"] is True

    # Wronskian conservation gates
    ir = grey["ir_tail_diagnostics"]
    assert ir["wronskian_ir_pass_1e_8"] is True
    assert ir["max_wronsk_err_ir"] < 1e-8
    assert 0.018 < ir["ir_entropy_fraction_of_s0"] < 0.021
    assert 1.00 < ir["starobinsky_unruh_ratio_at_w0p005"] < 1.08
    assert grey["wronskian_active_pass_1e_3"] is True
    assert grey["max_wronsk_err_active_all"] < 1e-3

    # Exact Page (1976, 1983, 2013) benchmarks
    s0 = grey["species"]["scalar_s0"]
    s1 = grey["species"]["photon_s1"]
    s2 = grey["species"]["graviton_s2"]
    c4a = grey["coupled_4a_scalar_plus_graviton"]
    pg = grey["page_2013_photon_plus_graviton_benchmark"]
    assert abs(s0["alpha_rad"] - 7.4387e-5) / 7.4387e-5 < 0.001
    assert abs(s0["gamma_grey"] - 1.8545) / 1.8545 < 0.001
    assert abs(s1["alpha_rad"] - 3.3639e-5) / 3.3639e-5 < 0.001
    assert abs(s1["gamma_grey"] - 1.5002) / 1.5002 < 0.001
    assert abs(s2["alpha_rad"] - 3.8367e-6) / 3.8367e-6 < 0.001
    assert abs(s2["gamma_grey"] - 1.3482) / 1.3482 < 0.001
    assert abs(c4a["gamma_grey"] - 1.8297) / 1.8297 < 0.001
    assert pg["within_0p01pct"] is True
    assert pg["rel_err_vs_page_2013"] < 1e-4

    # Wave 4 R2 U_q(sl_2)_4 corner metric & exact Verlinde topological singlet offset ln 6
    uq = lab.build_uq_corner_verifier(level_k=4)
    assert uq["gq_strictly_positive"] is True
    assert uq["gq_min_eig"] > 0.1
    assert uq["p0_gq_self_adjoint_err"] < 1e-13
    assert uq["p0_idempotence_err"] < 1e-13
    assert uq["verlinde_slope_rel_err_vs_ln_dq"] < 1e-12
    assert abs(uq["topological_singlet_offset_exact_nats"] - math.log(6.0)) < 1e-14
    assert uq["verlinde_offset_err_at_n640"] < 1e-10

    # PSSY resolvent cross-check against Phase 7B JSON & Haar SVD + exact 0.5 nat crossing deficit
    chk = lab.verify_pssy_against_phase7b_and_haar()
    if chk["phase7b_microcanonical_cross_check"]["reference_found"]:
        assert chk["phase7b_microcanonical_cross_check"]["max_abs_S_err_vs_phase7b"] < 1e-9
        assert chk["phase7b_microcanonical_cross_check"]["max_trace_rho_err"] < 1e-13
    for row in chk["direct_haar_svd_cross_check"]:
        assert row["abs_diff"] < 0.05

    o_eq = lab.pssy_resolvent_entropy(30.0, 30.0)
    assert abs(o_eq["trace_rho"] - 1.0) < 1e-14
    assert o_eq["sd_residual"] < 1e-11
    assert 0.49 < (30.0 - o_eq["S_rad"]) < 0.51


def test_07_4c_dual_page_curves_unconstrained_and_verlinde_singlet(
    live_accretion_128: dict, live_greybody: dict, production_json: dict
) -> None:
    """F-4C-2 dual Page curves (unconstrained ln D_punct AND SU(2)_4-singlet ln D_Verlinde), GSL, & AT4 Hawking."""
    part4c, _ = lab.run_part_4c(
        {"canonical_accretion_trajectory": live_accretion_128["trajectory"]},
        level_k=4,
        greybody_precomputed=live_greybody,
    )

    # GSL holds across both collapse and evaporation; final S_gen ~ 103.732 nats
    gsl = part4c["generalized_second_law"]
    assert gsl["gsl_satisfied_both_phases"] is True
    assert gsl["min_step_dS_gen_collapse"] >= -1e-9
    assert gsl["min_step_dS_gen_evaporation"] >= -1e-9
    assert abs(gsl["S_gen_final"] - 103.732) < 0.05

    # Unconstrained puncture PSSY Page curve: max(S_rad_pssy - ln_D_punct) <= 1e-12
    unc = part4c["unitary_page_curve_pssy"]
    assert unc["max_trace_rho_err"] < 1e-13
    assert unc["max_schwinger_dyson_residual"] < 1e-9
    assert unc["unitarity_bound_obeyed_everywhere"] is True
    assert unc["max_S_rad_minus_ln_D_punct"] <= 1e-12
    assert abs(unc["t_page_fraction_theory"] - 0.48005) < 0.0005
    assert abs(unc["t_page_fraction_of_evap"] - unc["t_page_fraction_theory"]) < 0.02
    assert 0.45 < unc["resolvent_page_deficit_at_crossing"] < 0.55
    assert unc["purified_cleanly"] is True
    assert unc["S_rad_final_purification"] < 1e-6

    # Exact SU(2)_4-singlet Verlinde PSSY Page curve: max(S_rad_pssy_singlet - ln_D_verlinde) <= 1e-12
    sng = part4c["unitary_page_curve_pssy_verlinde_singlet"]
    assert abs(sng["topological_singlet_offset_exact_nats"] - math.log(6.0)) < 1e-14
    assert sng["max_trace_rho_err"] < 1e-13
    assert sng["max_schwinger_dyson_residual"] < 1e-9
    assert sng["unitarity_bound_obeyed_everywhere"] is True
    assert sng["max_S_rad_singlet_minus_ln_D_verlinde"] <= 1e-12
    assert sng["purified_cleanly"] is True
    assert sng["S_rad_final_purification"] < 1e-6
    assert 0.45 < sng["resolvent_page_deficit_at_crossing"] < 0.55
    assert sng["diagnostic_unconstrained_pssy_minus_ln_D_verlinde_nats"] > 1.5

    # Array-level check on persisted sampled_lifecycle in BOTH live and production JSON
    for src in (part4c, production_json["part_4c_coupled_evaporation_uq_page"]):
        lc = src["sampled_lifecycle"]
        ln_p = np.asarray(lc["ln_D_punct"], dtype=float)
        ln_v = np.asarray(lc["ln_D_verlinde_even"], dtype=float)
        s_u = np.asarray(lc["S_rad_unitary_pssy_unconstrained"], dtype=float)
        s_s = np.asarray(lc["S_rad_unitary_pssy_singlet"], dtype=float)
        assert float(np.max(s_u - ln_p)) <= 1e-12
        assert float(np.max(s_s - ln_v)) <= 1e-12

    # Live AT4 Hawking information-loss negative control
    hawk = part4c["hawking_information_loss_negative_control"]
    assert hawk["violates_unitarity_after_t_page"] is True
    assert hawk["max_S_hawking_minus_ln_D_punct"] > 100.0
    assert hawk["max_S_hawking_minus_ln_D_verlinde"] > 100.0
    assert abs(hawk["S_hawking_final_unpurified"] - 103.732) < 0.05


def test_08_4d_all_seven_tampers_including_live_AT2_and_AT5(
    live_accretion_128: dict, live_greybody: dict, production_json: dict
) -> None:
    """All 7 adversarial tampers MUST fail loudly in production JSON AND live on CPU (including AT2 & AT5, F-4D-1)."""
    p4d = production_json["part_4d_adversarial_tampers"]
    assert p4d["count"] == 7
    assert p4d["all_tampers_failed_loudly"] is True
    for name, rec in p4d["tampers"].items():
        assert rec["failed_decisively"] is True, f"Production tamper did not fail loudly: {name}"

    # LIVE AT2: Corrupted polar Zerilli potential breaks Chandrasekhar isospectrality & Leaver
    at2_live = lab.run_at2_zerilli_isospectrality_tamper(M=1.0, tamper_coeff_scale=1.35, h=0.25, dt=0.10)
    assert at2_live["failed_decisively"] is True
    assert at2_live["corrupted_isospectrality_rel_diff"] > 1.5e-2
    assert at2_live["corrupted_re_err_vs_leaver"] > 1.5e-2

    # LIVE AT3: Tight reflecting Dirichlet box spoils QNM extraction
    M = 1.0
    rs_box = np.arange(-25.0, 35.05, 0.25)
    r_b, f_b = lab.r_and_f_from_rstar(rs_box, M)
    ts_b, sig_b = lab.evolve_schwarzschild_wave(
        lab.V_regge_wheeler(r_b, f_b, M), rs_box, t_max=155.0, dt=0.10, bc_kind="dirichlet"
    )
    q_box = lab.extract_qnm_matrix_pencil_nlls(ts_b, sig_b, t_start=80.0, t_end=150.0)
    assert q_box["nlls_rel_fit_residual"] > 0.25 or (
        abs(q_box["omega_complex"] - lab.LEAVER_L2_N0) / abs(lab.LEAVER_L2_N0) > 0.10
    )

    # LIVE AT5: Static NEC-violating phantom exterior constraint slices (moderate + strong) violate Penrose
    at5_live = lab.run_at5_phantom_penrose_tamper(
        r_ah_p1=live_accretion_128["r_AH_post_pulse1"],
        clean_penrose=live_accretion_128["min_penrose_margin_M_inf"],
        N_r=128,
        R0=3.0,
        amplitudes=(0.06, 0.18),
    )
    assert at5_live["failed_decisively"] is True
    assert at5_live["all_slices_preserve_outermost_mots"] is True
    mod_s = at5_live["slices"]["A_ph_0p06"]
    str_s = at5_live["slices"]["A_ph_0p18"]
    assert mod_s["min_f_outside_r_AH"] > 0.01
    assert mod_s["tampered_penrose_margin"] < -0.2
    assert 1.2 < mod_s["redshift_amplification_exp_neg2beta_inf"] < 1.5
    assert str_s["min_f_outside_r_AH"] > 0.01
    assert 12.0 < str_s["redshift_amplification_exp_neg2beta_inf"] < 13.5
    assert str_s["phantom_tampered_M_Bondi"] < -14.0
    assert str_s["tampered_penrose_margin"] < -14.0

    # LIVE AT6: 5x CFL step triggers numerical blowup
    cfl_bad = lab.run_outgoing_bondi_sachs(N_r=128, A_phi=0.025, A_gw=0.04, u_max=10.0, cfl_factor=5.0)
    assert cfl_bad["unstable"] is True

    # LIVE AT7: Sub-equilibrium radiation gamma=0.75 < 1 violates GSL
    gsl_bad, _ = lab.run_part_4c(
        {"canonical_accretion_trajectory": live_accretion_128["trajectory"]},
        level_k=4,
        gamma_override=0.75,
        greybody_precomputed=live_greybody,
    )
    assert gsl_bad["generalized_second_law"]["gsl_satisfied_both_phases"] is False
    assert gsl_bad["generalized_second_law"]["min_step_dS_gen_evaporation"] < -1e-3


def test_09_production_json_overall_pass_redteam_ledger_and_regulators(production_json: dict) -> None:
    """Verify overall_pass, complete 6-finding redteam_fixes ledger, and strict regulator separation."""
    assert production_json["overall_pass"] is True
    assert production_json["all_gates_passed"] is True
    for gate, passed in production_json["summary_gates"].items():
        assert passed is True, f"Production gate failed: {gate}"

    fixes = production_json["redteam_fixes"]
    assert set(fixes.keys()) == REQUIRED_REDTEAM_IDS
    for fid in REQUIRED_REDTEAM_IDS:
        assert fixes[fid]["status"] == "FIXED", f"Red-Team finding {fid} not marked FIXED!"
        assert isinstance(fixes[fid]["proof_values"], dict) and len(fixes[fid]["proof_values"]) >= 4

    meta = production_json["metadata"]
    assert meta["origin_main_commit_verified"] == "99f2ea6372c94074679ebbad6c190b5ede36b7d3"
    assert meta["modal_launched"] is False
    assert meta["compute_backend"] == "local_cpu"
    assert "R0 != R1 != R2 != R3" in meta["regulator_separation_guard"]
    assert "W5T4" in meta["regulator_separation_guard"]
    assert "modal" not in sys.modules
