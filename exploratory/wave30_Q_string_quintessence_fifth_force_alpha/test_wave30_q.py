"""End-to-end physics, formal-proof, and hygiene test suite for Wave 30 Track W30-Q."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

import verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


def test_pillar1_slopes_and_light_volume_vise() -> None:
    p1 = verdict.load_strict_json(RESULTS_DIR / "p1_string_slopes.json")
    assert p1["completed"] is True
    assert p1["asymptotic_regimes"]["euler_no_scale_residual"] < 1e-100
    assert p1["asymptotic_regimes"]["all_no_higher_d_ds_asymptotics_ge_sqrt_2"] is True
    assert p1["fibred_cy3_regimes"]["canonical_2field_metric_error"] < 1e-100
    assert p1["fibred_cy3_regimes"]["full_3field_kahler_metric_pd_at_V5000"] is True
    assert p1["fibred_cy3_regimes"]["orthogonal_lvs_hessian_tachyon_free"] is True
    assert p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["vise_closed"] is True
    assert p1["fibred_cy3_regimes"]["light_volume_and_kl_vise"]["loop_vs_ISL_gap_dex"] > 120.0
    assert p1["fibred_cy3_regimes"]["f_term_problem_1909_08625"]["log10_overshoot_orders_of_magnitude"] > 55.0
    assert p1["hyperbolic_multifield"]["all_controlled_string_cases_fail_acceleration"] is True
    assert p1["hilltop_and_sdual"]["lvs_axion_hilltop_2112_10783"][0]["violates_bbn_inflation_floor"] is True


def test_pillar2_fifth_force_and_alpha_guillotine() -> None:
    p2 = verdict.load_strict_json(RESULTS_DIR / "p2_fifth_force_alpha_audit.json")
    assert p2["completed"] is True
    ceilings = p2["experimental_coupling_ceilings"]
    assert ceilings["microscope_2sigma"]["beta_m_max"] < 1.05e-6
    assert ceilings["cassini_ppn"]["beta_m_max"] < 2.5e-3
    assert ceilings["kinematic_alpha_ceilings_by_slope"]["route2_n5b_witness_0p85"]["beta_alpha_max_atomic_clock_2sig"] < 2.1e-8

    smap = {s["scenario_id"]: s for s in p2["scenarios"]}
    for sid in (
        "S1_overall_volume_modulus_weyl_and_kl_anomaly",
        "S2_axio_dilaton_or_sdual_dilaton",
        "S3_fibre_modulus_d7_on_fibre",
        "S4_fibre_modulus_sequestered_d7_on_blowup_V5000",
        "S5_fibre_modulus_sequestered_d3_singularity_1loop_thresh",
        "S6a_fibre_d3_singularity_local_n4_s_tau2_mixing_V5000",
    ):
        assert smap[sid]["passes_all_pillar2_bounds"] is False
        assert smap[sid]["max_violation_factor"] > 1e3
    assert smap["S6b_fibre_d3_singularity_local_n4_s_tau2_mixing_V1e8"]["passes_all_pillar2_bounds"] is True
    assert smap["S7_non_qcd_cp_odd_axion_hilltop"]["passes_all_pillar2_bounds"] is True


def test_pillar3_direct_desi_dr2_ebao_and_cosmology() -> None:
    p3 = verdict.load_strict_json(RESULTS_DIR / "p3_coupled_ebao_cosmology.json")
    assert p3["precision_digits"] == 120
    assert p3["lcdm_calibration_check"]["calibration_passed"] is True
    assert p3["lcdm_calibration_check"]["abs_diff"] < 1e-5
    assert 1.41 < p3["lambda_crit_ebao_95cl_exact"] < 1.45

    bmap = {b["benchmark_id"]: b for b in p3["benchmarks_120digit"]}
    assert bmap["route2_n5b_witness_0p85"]["direct_ebao_95cl_pass"] is True
    assert bmap["fibre_kk2_f4_2_over_sqrt3"]["direct_ebao_95cl_pass"] is True
    assert bmap["iia_hktt_sqrt_54_13"]["direct_ebao_95cl_pass"] is False
    assert bmap["iib_tree_flux_sqrt_6"]["direct_ebao_95cl_pass"] is False
    assert bmap["route2_n5b_witness_0p85"]["kinematic_identity_residual"] < 1e-45
    assert p3["dark_radiation_and_bhsr"]["fibred_cy3_fails_act_dr6_even_at_Z2"] is True
    assert p3["dark_radiation_and_bhsr"]["quintessence_inside_smbh_bhsr"] is False


def test_pillar4_link1_verdict_and_x26_1_containment() -> None:
    p4 = verdict.load_strict_json(RESULTS_DIR / "p4_link1_and_verdict.json")
    assert p4["provenance"]["quarantine_clean"] is True
    assert p4["provenance"]["audited_wave25_pins_verified"] is True
    assert p4["pillar4_link1_scoring"]["w26_1_used"] is False
    assert p4["pillar4_link1_scoring"]["wave25_a5_link1_full_pass_granted"] is False
    assert p4["link_claims"]["link3_full_pass_claimed"] is False
    assert p4["link_claims"]["link4_day0_pass_claimed"] is False
    assert p4["link_claims"]["gate_5_credit"] == "OPEN"
    vr = p4["verdict_record"]
    assert vr["verdict"] == verdict.VERDICT_OBSTRUCTION
    assert vr["all_gates_ok"] is True
    assert vr["unified_survivor_count"] == 0
    assert vr["obstructed_family_count"] == 11


def test_crosscheck_lean_and_figures_certified() -> None:
    xc = verdict.load_strict_json(RESULTS_DIR / "v1a_independent_crosscheck.json")
    assert xc["zero_local_imports"] is True
    assert xc["all_passed"] is True
    assert xc["checks_passed"] == xc["checks_total"] == 16
    assert xc["max_rel_err"] <= 1e-9

    ln = verdict.load_strict_json(RESULTS_DIR / "v1b_lean_status.json")
    assert ln["build_succeeded"] is True
    assert "4.36.0" in ln["lean_version"]
    assert ln["external_import_count"] == 0
    assert ln["classical_choice_count"] == 0
    assert ln["native_decide_count"] == 0
    assert ln["sorry_count"] == 0
    assert ln["warning_count"] == 0
    assert ln["theorem_count"] == 18
    assert ln["mutations_killed"] == 10
    assert ln["mutations_escaped"] == 0

    fg = verdict.load_strict_json(RESULTS_DIR / "v2_figures_status.json")
    assert fg["arial_only_verified"] is True
    assert fg["dpi_300_verified"] is True
    assert fg["figure_count"] == 2
