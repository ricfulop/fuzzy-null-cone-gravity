"""Frozen Task-0 fail-closed tamper and verdict-tier test suite for Wave 58 Track 2."""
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
    """Synthetic clean fixture satisfying all criteria for EINSTEIN_1LOOP_CAUSAL_UV_VERIFIED."""
    return {
        "schema_version": 1,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": dict(DESIGN["pinned_baseline_inputs"]),
        "l1_kernel_and_klt": {
            "sinpi_eg_forward_rel_diff_alpha316": 3.49e-10,
            "sinpi_yg_buggy_forward_rel_diff_alpha316": 1.305e-5,
            "hh_pp_2j0_alpha1000_deficit": -238671.85392503,
            "hh_pp_2j0_lvl1_lvl2_err": 2.50e-9,
            "hh_pp_2j0_buggy_lvl1_lvl2_err": 5.1223,
            "hg_pp_2j2_alpha1000_deficit": -238667.081418617,
            "bare_v_theta_symmetry_max_err": 1.2e-15,
            "gamma_reflection_probes_count": 26,
            "gamma_reflection_max_rel_err": 3.5e-14,
            "klt_crossed_channels_count": 6,
            "klt_kinematic_configs_per_channel": 12,
            "klt_gauge_ward_max_rel_err": 1.5e-15,
            "klt_soft_weinberg_max_rel_err": 4.2e-15,
            "klt_crossing_s_u_max_rel_err": 2.1e-15,
            "klt_little_group_scaling_max_rel_err": 8.0e-16,
            "l1_kernel_fix_pass": True,
            "l1_klt_crossing_pass": True,
        },
        "l2_dispersion_lensing_causality": {
            "theta_1pm_solar_limb_arcsec": 1.7512,
            "theta_1pm_equivalence_max_rel_diff": 0.0,
            "theta_2pm_coeff_geodesic": 11.780972450961723,
            "theta_2pm_coeff_fourier": 11.780972450955833,
            "theta_2pm_solar_limb_uas": 10.94,
            "shapiro_cassini_delay_us": 248.5,
            "cassini_gamma_minus_1_sigma": 0.913,
            "vlbi_gamma_minus_1_sigma": 0.667,
            "uv_suppression_solar_ratio": 1.0e-80,
            "ir_lensing_benchmark_pass": True,
            "analyticity_strip_iff_verified": True,
            "compact_bump_disp_max_rel_err": 5.55e-16,
            "heavy_regge_slope_q2_0p25": 1.7087,
            "heavy_regge_max_slope_on_strip": 1.92,
            "heavy_regge_disp_quad_max_drift": 4.29e-7,
            "heavy_uv_grid_alphas_count": 11,
            "heavy_uv_grid_max_alpha": 1000.0,
            "heavy_uv_grid_impacts_count": 4,
            "heavy_uv_grid_points_total": 44,
            "heavy_uv_c2_sensitivity_max_rel": 0.55,
            "heavy_uv_dispersion_converged_pass": True,
            "ews_blocks_evaluated": 44,
            "ews_elastic_norm_max": 1.0,
            "ews_unitarity_err_max": 2.0e-15,
            "ews_optical_err_max": 1.5e-15,
            "ews_projected_elastic_min_delay": 0.015,
            "ews_projected_elastic_shift_min": 0.0,
            "ews_one_sided_ws_min_delay": 0.015,
            "ews_one_sided_ws_shift_min": 0.0,
            "ews_two_sided_artifact_min_eig": -11.529,
            "ews_delta_sq_identity_max_err": 7.08e-17,
            "ews_causal_observables_pass": True,
            "c2_uniquely_fixed": True,
            "massless_2grav_nonfactorized_closed": True,
        },
        "l3_boundary_ledger": {
            "mass_dim_R1": 0,
            "mass_dim_R2": 0,
            "mass_dim_R3": 1,
            "mass_dim_R4": 0,
            "slope_R1": 0,
            "slope_R2": 0,
            "slope_R3": 1,
            "slope_R4": -2,
            "r1_r4_non_conflation_preserved": True,
            "boundary_open_items_tracked": True,
            "lean_version": "4.36.0",
            "lean_theorems": 26,
            "lean_mutations_killed": 26,
            "lean_axioms": 0,
            "lean_sorry": 0,
            "lean_warnings": 0,
            "lean_imports": 0,
            "lean_ground_filler": 0,
            "lean_all_parametric": True,
            "gigalean_pins": 5,
            "gigalean_declarations": 295,
            "gigalean_sorry": 0,
            "gigalean_axioms": 0,
            "gigalean_vbm_writes": 0,
            "tamper_kills": 26,
            "paid_usd": 0,
            "spark_launches": 0,
            "figures_count": 2,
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
    ("T01_bool_as_int_lean_axioms", ("l3_boundary_ledger", "lean_axioms"), False),
    ("T02_bool_as_int_paid_usd", ("l3_boundary_ledger", "paid_usd"), False),
    ("T03_bool_as_float_ward_err", ("l1_kernel_and_klt", "klt_gauge_ward_max_rel_err"), False),
    ("T04_bool_as_float_elastic_norm", ("l2_dispersion_lensing_causality", "ews_elastic_norm_max"), True),
    ("T05_float_as_exact_int_pins", ("l3_boundary_ledger", "gigalean_pins"), 5.0),
    ("T06_float_as_exact_int_theorems", ("l3_boundary_ledger", "lean_theorems"), 26.0),
    ("T07_negative_count_tamper_kills", ("l3_boundary_ledger", "tamper_kills"), -1),
    ("T08_negative_error_ward", ("l1_kernel_and_klt", "klt_gauge_ward_max_rel_err"), -1e-16),
    ("T09_negative_elastic_norm", ("l2_dispersion_lensing_causality", "ews_elastic_norm_max"), -0.5),
    ("T10_unitarity_bypass_999_forged_flag", ("l2_dispersion_lensing_causality", "ews_elastic_norm_max"), 999.0),
    ("T11_undeclared_top_key", ("extra_top_key",), 1),
    ("T12_undeclared_nested_l1", ("l1_kernel_and_klt", "injected"), True),
    ("T13_undeclared_nested_l2", ("l2_dispersion_lensing_causality", "injected"), 0),
    ("T14_undeclared_nested_l3", ("l3_boundary_ledger", "injected"), 0),
    ("T15_nonzero_lean_axioms", ("l3_boundary_ledger", "lean_axioms"), 1),
    ("T16_surviving_lean_mutation", ("l3_boundary_ledger", "lean_mutations_killed"), 25),
    ("T17_nonzero_lean_filler", ("l3_boundary_ledger", "lean_ground_filler"), 1),
    ("T18_nonzero_vbm_writes", ("l3_boundary_ledger", "gigalean_vbm_writes"), 1),
    ("T19_nonzero_paid_spend", ("l3_boundary_ledger", "paid_usd"), 1),
    ("T20_nonzero_spark_launches", ("l3_boundary_ledger", "spark_launches"), 1),
    ("T21_tampered_source_digest", ("source_digests", "exploratory/wave56_b3_1loop_crossed_inelastic_cuts/kernel.py"), "0" * 64),
    ("T22_forged_l1_klt_flag", ("l1_kernel_and_klt", "klt_crossing_s_u_max_rel_err"), 1e-6),
    ("T23_forged_l2_ews_delay_flag", ("l2_dispersion_lensing_causality", "ews_projected_elastic_min_delay"), -0.5),
    ("T24_forged_l2_disp_slope_flag", ("l2_dispersion_lensing_causality", "heavy_regge_slope_q2_0p25"), 2.1),
    ("T25_forged_r_sep_flag", ("l3_boundary_ledger", "slope_R4"), 2),
    ("T26_wrong_figure_count", ("l3_boundary_ledger", "figures_count"), 1),
]


@pytest.mark.parametrize(("label", "path", "value"), TAMPER_MUTATIONS, ids=[x[0] for x in TAMPER_MUTATIONS])
def test_fail_closed_tamper_mutations(label, path, value):
    doc = _mutate_path(make_clean_verified_doc(), path, value)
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
    del doc["l3_boundary_ledger"]["lean_warnings"]
    assert classify(json.dumps(doc), repo_root=REPO)["verdict"] == INVALID


def test_negative_underflow_decimal_fails_closed():
    raw = json.dumps(make_clean_verified_doc()).replace('"theta_1pm_solar_limb_arcsec": 1.7512', '"theta_1pm_solar_limb_arcsec": -1e-400', 1)
    assert "-1e-400" in raw
    assert classify(raw, repo_root=REPO)["verdict"] == INVALID


def test_verdict_tier_verified():
    res = classify(json.dumps(make_clean_verified_doc()), repo_root=REPO)
    assert res["verdict"] == VERIFIED


def test_verdict_tier_partially_closed_open_c2_and_massless_2grav():
    doc = make_clean_verified_doc()
    doc["l2_dispersion_lensing_causality"]["c2_uniquely_fixed"] = False
    doc["l2_dispersion_lensing_causality"]["massless_2grav_nonfactorized_closed"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == PARTIAL


def test_verdict_tier_obstructed_ews_negative_delay():
    doc = make_clean_verified_doc()
    doc["l2_dispersion_lensing_causality"]["ews_projected_elastic_min_delay"] = -0.25
    doc["l2_dispersion_lensing_causality"]["ews_causal_observables_pass"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED


def test_verdict_tier_obstructed_unitarity_violation():
    doc = make_clean_verified_doc()
    doc["l2_dispersion_lensing_causality"]["ews_elastic_norm_max"] = 1.05
    doc["l2_dispersion_lensing_causality"]["ews_causal_observables_pass"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED


def test_verdict_tier_obstructed_r_conflation():
    doc = make_clean_verified_doc()
    doc["l3_boundary_ledger"]["slope_R4"] = 1
    doc["l3_boundary_ledger"]["r1_r4_non_conflation_preserved"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == OBSTRUCTED
