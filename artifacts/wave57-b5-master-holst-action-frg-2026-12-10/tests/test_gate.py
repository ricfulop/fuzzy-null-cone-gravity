"""Frozen Task-0 fail-closed negative tamper and verdict-tier test suite for Wave 57 Track 2."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys

import pytest

LANE = Path(__file__).resolve().parents[1]
REPO = LANE.parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

from verdict import (
    DESIGN,
    INVALID,
    OBSTRUCTED,
    PARTIAL,
    VERIFIED,
    classify,
)


def make_clean_verified_doc() -> dict:
    """Synthetic clean fixture satisfying all criteria for MASTER_HOLST_R3_R4_BRIDGE_VERIFIED."""
    schemes = [
        {
            "name": "pure_gravity_litim_control",
            "cutoff": "litim",
            "matter_regime": "pure_gravity",
            "B_tot_uv": -46.0,
            "uv_fp_exists": True,
            "g_star": 0.82,
            "lambda_star": 0.19,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "pure_gravity_exp_control",
            "cutoff": "exponential",
            "matter_regime": "pure_gravity",
            "B_tot_uv": -46.0,
            "uv_fp_exists": True,
            "g_star": 0.71,
            "lambda_star": 0.18,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "sm48_litim_type_ii",
            "cutoff": "litim",
            "matter_regime": "sm48",
            "B_tot_uv": -42.0,
            "uv_fp_exists": True,
            "g_star": 0.90,
            "lambda_star": -0.50,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "c1a_n1_litim_minimal",
            "cutoff": "litim",
            "matter_regime": "c1a_n1_minimal",
            "B_tot_uv": -10.0,
            "uv_fp_exists": True,
            "g_star": 0.95,
            "lambda_star": -1.20,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "c1a_n1_exp_minimal",
            "cutoff": "exponential",
            "matter_regime": "c1a_n1_minimal",
            "B_tot_uv": -10.0,
            "uv_fp_exists": True,
            "g_star": 0.85,
            "lambda_star": -1.10,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "c1a_n1_litim_nonminimal",
            "cutoff": "litim",
            "matter_regime": "c1a_n1_nonminimal",
            "B_tot_uv": -224.8,
            "uv_fp_exists": True,
            "g_star": 0.17,
            "lambda_star": -0.45,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "c1a_n1_exp_nonminimal",
            "cutoff": "exponential",
            "matter_regime": "c1a_n1_nonminimal",
            "B_tot_uv": -224.8,
            "uv_fp_exists": True,
            "g_star": 0.15,
            "lambda_star": -0.42,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "holst_daum_reuter_pure",
            "cutoff": "proper_time",
            "matter_regime": "pure_gravity",
            "B_tot_uv": -11.2,
            "uv_fp_exists": True,
            "g_star": 3.37,
            "lambda_star": -6.78,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "holst_harst_reuter_b1_pure",
            "cutoff": "sharp_wh",
            "matter_regime": "pure_gravity",
            "B_tot_uv": -3.375,
            "uv_fp_exists": True,
            "g_star": 1.525,
            "lambda_star": 0.573,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
        {
            "name": "holst_benedetti_speziale_fermion",
            "cutoff": "proper_time",
            "matter_regime": "single_fermion_bs",
            "B_tot_uv": -33.0,
            "uv_fp_exists": True,
            "g_star": 1.1424,
            "lambda_star": 0.0,
            "gamma_fp_class": "finite_uv_attractive",
            "gamma_star": 0.274,
            "beta_gamma_sign_at_gamma0": -1,
        },
    ]
    events = [
        {
            "event": "GW150914",
            "M_source_Msun": 62.0,
            "spin_chi": 0.67,
            "area_ellP2": 1.40501868e81,
            "f_220_source_Hz": 272.4,
            "tau_220_source_ms": 3.7,
            "kerr_dev_bound_frac": 0.10,
            "omega_c_over_omega_220_natural": 2.15e39,
            "omega_c_over_omega_220_nonextensive_control": 0.14,
            "gamma_eta1_min_band": 2.2e-79,
            "gamma_eta1_min_unit_transfer": 2.2e-78,
            "kerr_baseline_consistent": True,
            "transfer_map_explicitly_separated": True,
        },
        {
            "event": "GW190521",
            "M_source_Msun": 142.0,
            "spin_chi": 0.72,
            "area_ellP2": 7.16545872e81,
            "f_220_source_Hz": 124.5,
            "tau_220_source_ms": 8.9,
            "kerr_dev_bound_frac": 0.20,
            "omega_c_over_omega_220_natural": 4.71e39,
            "omega_c_over_omega_220_nonextensive_control": 0.14,
            "gamma_eta1_min_band": 4.5e-80,
            "gamma_eta1_min_unit_transfer": 2.3e-79,
            "kerr_baseline_consistent": True,
            "transfer_map_explicitly_separated": True,
        },
        {
            "event": "GW250114",
            "M_source_Msun": 62.8665,
            "spin_chi": 0.67874,
            "area_ellP2": 1.437e81,
            "f_220_source_Hz": 270.8,
            "tau_220_source_ms": 3.8,
            "kerr_dev_bound_frac": 0.05,
            "omega_c_over_omega_220_natural": 2.17e39,
            "omega_c_over_omega_220_nonextensive_control": 0.14,
            "gamma_eta1_min_band": 2.1e-79,
            "gamma_eta1_min_unit_transfer": 4.2e-78,
            "kerr_baseline_consistent": True,
            "transfer_map_explicitly_separated": True,
        },
    ]
    return {
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": dict(DESIGN["pinned_baseline_inputs"]),
        "m1_action_bridge": {
            "N_S": 15,
            "N_W": 84,
            "N_D": 42,
            "N_V": 12,
            "B": 39,
            "F": 168,
            "W": 411,
            "gstar_UV": 186.0,
            "supertrace_UV": -129,
            "SM48_W": 292,
            "holst_det_identity_zero": True,
            "symplectic_cs_level_identity_zero": True,
            "area_gap_large_k_limit_zero": True,
            "torsion_elimination_identity_zero": True,
            "minimal_limit_identity_zero": True,
            "einstein_cartan_limit_identity_zero": True,
            "self_dual_pole_verified": True,
            "nieh_yan_cancellation_identity_zero": True,
            "omega_c_radius_invariance_zero": True,
            "symbolic_bridge_exact": True,
            "gamma_0_U1": 0.23753295796592,
            "gamma_0_SU2": 0.27406739773282,
            "a_half_over_ellP2_U1": 5.170,
            "a_half_over_ellP2_SU2": 5.965,
        },
        "m2_frg_flow": {
            "pure_gravity_control_pass": True,
            "schemes": schemes,
            "any_c1a_n1_uv_fp_exists": True,
            "minimal_c1a_n1_uv_fp_exists": True,
            "nonminimal_c1a_n1_uv_fp_exists": True,
            "frg_finite_gamma_fp_scheme_robust": True,
            "frg_no_scheme_breakdown": True,
            "frg_uniquely_fixes_ir_gamma0": True,
            "ir_gamma0_unique_prediction_ok": True,
            "lambda_sp_W411_GeV": 3.9890272957e16,
            "A_min_W411_ellP2": 1177177.74987,
        },
        "m3_observational_bounds": {
            "lhc_lambda_aa_bound_TeV": 40.0,
            "ewpo_lambda_bound_TeV": 15.0,
            "min_lambda_aa_minimal_TeV": 9.969e15,
            "lambda_aa_gamma_U1_TeV": 4.313e16,
            "lambda_aa_gamma_SU2_TeV": 3.771e16,
            "excluded_alpha_H_min_at_gamma_SU2": 9.4e14,
            "excluded_M_eff_max_TeV_at_gamma_SU2": 2.58,
            "lhc_minimal_canonical_pass": True,
            "lvk_events": events,
            "lvk_canonical_natural_pass": True,
            "nonextensive_control_enters_band": True,
        },
        "r1_r4_separation": {
            "mass_dim_R1": 0,
            "mass_dim_R2": 0,
            "mass_dim_R3": 1,
            "mass_dim_R4": 0,
            "slope_R1": 0,
            "slope_R2": 0,
            "slope_R3": 1,
            "slope_R4": -2,
            "running_G_gamma_preserves_r4_slope": True,
            "r1_r4_non_conflation_preserved": True,
        },
        "m4_proofs_and_figures": {
            "lean_version": "4.36.0",
            "lean_theorems": 28,
            "lean_axioms": 0,
            "lean_sorry": 0,
            "lean_warnings": 0,
            "lean_external_imports": 0,
            "lean_mutations_killed": 28,
            "lean_all_parametric": True,
            "gigalean_pins": 4,
            "gigalean_declarations": 100,
            "gigalean_sorry": 0,
            "gigalean_axioms": 0,
            "gigalean_vbm_writes": 0,
            "tamper_kills": 24,
            "paid_usd": 0,
            "spark_launches": 0,
            "figures_count": 3,
            "figures_arial_only": True,
            "figures_zero_raster": True,
            "figures_300dpi": True,
            "figures_svg_present": True,
            "figures_visually_inspected": True,
        },
    }


def _mutate_path(doc: dict, path: tuple, value) -> dict:
    cloned = copy.deepcopy(doc)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value
    return cloned


TAMPER_MUTATIONS = [
    ("T01_bool_as_int_theorems", ("m4_proofs_and_figures", "lean_axioms"), False),
    ("T02_bool_as_float_gamma_u1", ("m1_action_bridge", "gamma_0_U1"), True),
    ("T03_float_as_exact_int_pins", ("m4_proofs_and_figures", "gigalean_pins"), 4.0),
    ("T04_float_as_exact_int_W", ("m1_action_bridge", "W"), 411.0),
    ("T05_negative_count_tamper", ("m4_proofs_and_figures", "tamper_kills"), -1),
    ("T06_negative_scale_lhc", ("m3_observational_bounds", "min_lambda_aa_minimal_TeV"), -10.0),
    ("T07_negative_norm_area", ("m3_observational_bounds", "lvk_events", 0, "area_ellP2"), -1.0),
    ("T08_undeclared_top_key", ("extra_top_key",), 1),
    ("T09_undeclared_nested_m1", ("m1_action_bridge", "injected"), True),
    ("T10_undeclared_nested_scheme", ("m2_frg_flow", "schemes", 0, "injected"), 0),
    ("T11_undeclared_nested_lvk", ("m3_observational_bounds", "lvk_events", 0, "injected"), 0),
    ("T12_nonzero_lean_axioms", ("m4_proofs_and_figures", "lean_axioms"), 1),
    ("T13_surviving_lean_mutation", ("m4_proofs_and_figures", "lean_mutations_killed"), 27),
    ("T14_nonzero_vbm_writes", ("m4_proofs_and_figures", "gigalean_vbm_writes"), 1),
    ("T15_nonzero_paid_spend", ("m4_proofs_and_figures", "paid_usd"), 1),
    ("T16_tampered_source_digest", ("source_digests", "exploratory/unified_cavity_ii1/report.md"), "0" * 64),
    ("T17_forged_m1_bridge_flag", ("m1_action_bridge", "holst_det_identity_zero"), False),
    ("T18_forged_m2_robust_flag", ("m2_frg_flow", "schemes", 7, "gamma_fp_class"), "zero_and_infinity"),
    ("T19_forged_lhc_pass_flag", ("m3_observational_bounds", "min_lambda_aa_minimal_TeV"), 10.0),
    ("T20_bad_spin_ge_one", ("m3_observational_bounds", "lvk_events", 2, "spin_chi"), 1.0),
    ("T21_bad_species_W", ("m1_action_bridge", "W"), 410),
    ("T22_forged_r_sep_flag", ("r1_r4_separation", "slope_R4"), 2),
    ("T23_null_gstar_with_fp_true", ("m2_frg_flow", "schemes", 0, "g_star"), None),
    ("T24_nonparametric_lean", ("m4_proofs_and_figures", "lean_all_parametric"), False),
]


@pytest.mark.parametrize(("label", "path", "value"), TAMPER_MUTATIONS, ids=[x[0] for x in TAMPER_MUTATIONS])
def test_fail_closed_tamper_mutations(label, path, value):
    doc = _mutate_path(make_clean_verified_doc(), path, value)
    if label == "T18_forged_m2_robust_flag":
        doc["m2_frg_flow"]["schemes"][7]["gamma_star"] = None
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == INVALID, f"{label} was not rejected: {res}"


@pytest.mark.parametrize("raw_bad", [
    '{"lane":"a","lane":"b"}',
    '{"x": NaN}',
    '{"x": Infinity}',
    '{"x": -Infinity}',
    '{"x": 1e999}',
    '\ufeff{"lane":"a"}',
    '{"\u00e9": 1}',
    '[1, 2, 3]',
    'not valid json',
])
def test_fail_closed_raw_json_hygiene(raw_bad):
    res = classify(raw_bad, repo_root=REPO)
    assert res["verdict"] == INVALID and "error" in res


def test_missing_nested_key_fails_closed():
    doc = make_clean_verified_doc()
    del doc["m4_proofs_and_figures"]["lean_warnings"]
    assert classify(json.dumps(doc), repo_root=REPO)["verdict"] == INVALID


def test_negative_underflow_decimal_fails_closed():
    raw = json.dumps(make_clean_verified_doc()).replace('"area_ellP2": 1.40501868e+81', '"area_ellP2": -1e-400', 1)
    assert "-1e-400" in raw
    assert classify(raw, repo_root=REPO)["verdict"] == INVALID


def test_verdict_tier_verified():
    res = classify(json.dumps(make_clean_verified_doc()), repo_root=REPO)
    assert res["verdict"] == VERIFIED


def test_verdict_tier_partial():
    doc = make_clean_verified_doc()
    doc["m2_frg_flow"]["schemes"][3]["uv_fp_exists"] = False
    doc["m2_frg_flow"]["schemes"][3]["g_star"] = None
    doc["m2_frg_flow"]["schemes"][3]["lambda_star"] = None
    doc["m2_frg_flow"]["schemes"][3]["gamma_fp_class"] = "destabilized_none"
    doc["m2_frg_flow"]["schemes"][3]["gamma_star"] = None
    doc["m2_frg_flow"]["schemes"][4]["uv_fp_exists"] = False
    doc["m2_frg_flow"]["schemes"][4]["g_star"] = None
    doc["m2_frg_flow"]["schemes"][4]["lambda_star"] = None
    doc["m2_frg_flow"]["schemes"][4]["gamma_fp_class"] = "destabilized_none"
    doc["m2_frg_flow"]["schemes"][4]["gamma_star"] = None
    doc["m2_frg_flow"]["schemes"][7]["gamma_fp_class"] = "zero_and_infinity"
    doc["m2_frg_flow"]["schemes"][7]["gamma_star"] = None
    doc["m2_frg_flow"]["minimal_c1a_n1_uv_fp_exists"] = False
    doc["m2_frg_flow"]["frg_finite_gamma_fp_scheme_robust"] = False
    doc["m2_frg_flow"]["frg_no_scheme_breakdown"] = False
    doc["m2_frg_flow"]["frg_uniquely_fixes_ir_gamma0"] = False
    doc["m2_frg_flow"]["ir_gamma0_unique_prediction_ok"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == PARTIAL


def test_verdict_tier_obstructed_all_c1a_destabilized():
    doc = make_clean_verified_doc()
    for row in doc["m2_frg_flow"]["schemes"]:
        if row["matter_regime"] in ("c1a_n1_minimal", "c1a_n1_nonminimal"):
            row["uv_fp_exists"] = False
            row["g_star"] = None
            row["lambda_star"] = None
            row["gamma_fp_class"] = "destabilized_none"
            row["gamma_star"] = None
    doc["m2_frg_flow"]["any_c1a_n1_uv_fp_exists"] = False
    doc["m2_frg_flow"]["minimal_c1a_n1_uv_fp_exists"] = False
    doc["m2_frg_flow"]["nonminimal_c1a_n1_uv_fp_exists"] = False
    doc["m2_frg_flow"]["frg_finite_gamma_fp_scheme_robust"] = False
    doc["m2_frg_flow"]["frg_no_scheme_breakdown"] = False
    doc["m2_frg_flow"]["frg_uniquely_fixes_ir_gamma0"] = False
    doc["m2_frg_flow"]["ir_gamma0_unique_prediction_ok"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED


def test_verdict_tier_obstructed_r3_r4_conflation():
    doc = make_clean_verified_doc()
    doc["r1_r4_separation"]["slope_R4"] = 1
    doc["r1_r4_separation"]["r1_r4_non_conflation_preserved"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED
