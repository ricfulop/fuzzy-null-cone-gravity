"""Frozen Task-0 AST zero-import hygiene, dynamic tamper-kill, and verdict-tier test suite for Wave 59 Track 4."""
from __future__ import annotations

import ast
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
    CONSISTENT,
    DESIGN,
    EMPTY,
    INVALID,
    TENSIONED,
    classify,
)

ALLOWED_VERDICT_IMPORTS = {
    "__future__",
    "argparse",
    "decimal",
    "hashlib",
    "json",
    "math",
    "pathlib",
    "re",
}
FORBIDDEN_VERDICT_CALLS = {"__import__", "eval", "exec", "compile", "open"}


def make_clean_consistent_doc() -> dict:
    """Synthetic clean fixture satisfying all criteria for THREE_PILLAR_INTERSECTION_CONSISTENT."""
    return {
        "schema_version": 1,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": dict(DESIGN["pinned_baseline_inputs"]),
        "g1_global_intersection": {
            "scan_points_total": 50000,
            "w_fixed": 411,
            "lambda_sp_w48_gev": 3.9890272957e16,
            "lambda_sp_cinf_gev": 4.0121936412e16,
            "a_min_w411_ellp2": 1177177.74987,
            "k_min_codressed_floor": 128,
            "epsilon_l_codressed_k128": 1.3682e-6,
            "epsilon_l_codressed_full_dw_k128": 1.48564e-6,
            "epsilon_l_faithful_k128": 5.0e-7,
            "epsilon_l_operator_norm_k256": 5.0e-7,
            "epsilon_l_q_nonneg_projected": 5.0e-7,
            "weyl_kasner_o_l4_vanishes": True,
            "regge_max_slope_strip": 1.939078,
            "regge_6pt_max_slope": 1.999090,
            "heavy_uv_c2_width_alpha1000": 0.25,
            "rg_mu_central_gev": 1.678874e16,
            "rg_min_lambda_h_3sigma": 0.004311,
            "rg_grid_pass_fraction": 1.0,
            "inflation_ns_central": 0.964896,
            "inflation_r_central": 0.003567,
            "inflation_lambda_uni_vac_gev": 7.100175e16,
            "xi_inf_canonical": -2.0,
            "xi_inf_as_critical_max": -1.5,
            "frg_b_mat_canonical": 39.0,
            "frg_b_tot_canonical": -7.0,
            "frg_as_1loop_roots_plateau": 1,
            "sum_m_nu_no_floor_ev": 0.058784,
            "sum_m_nu_lcdm_upper_ev": 0.0642,
            "sum_m_nu_w0wa_upper_ev": 0.163,
            "cassini_unscreened_gamma_abs": 8.159e-6,
            "llr_unscreened_gdot_per_yr": 1.0e-13,
            "desy5_lcdm_delta_chi2_rdom": 14.138,
            "desy5_lcdm_delta_chi2_theta": 15.421,
            "desy5_unscreened_gap_rdom": 0.5,
            "desy5_unscreened_gap_theta": 0.8,
            "desy5_screened_cassini_ratio": 0.5,
            "desy5_screened_llr_ratio": 0.5,
            "surviving_fraction_regge_core": 0.12,
            "surviving_fraction_regge_lcdm": 0.01,
            "surviving_fraction_with_1loop_as": 0.05,
            "surviving_fraction_unscreened_desy5_close": 0.04,
            "surviving_fraction_uncodressed_lorentz": 0.08,
            "core_p1_horizon_pass": True,
            "core_p2_regge_pass": True,
            "core_p3_rg_cosmo_pass": True,
            "as_1loop_obstructed": False,
            "desy5_unscreened_tensioned": False,
            "lorentz_codressed_conditional": False,
            "c2_and_2grav_open": False,
            "cc_radiative_obstructed": False,
        },
        "g2_4d_anomaly_spectrum": {
            "sm48_weyl_count": 48,
            "sm48_str_m0": -68,
            "c1a_n1_str_m0": -129,
            "orbifold_10d_s3_a0": 349,
            "orbifold_10d_gap_to_target": 478,
            "candidate_families_enumerated": 64,
            "anomaly_free_families_count": 48,
            "perturbative_stable_s3_families_count": 24,
            "chiral_diophantine_solutions_checked": 16,
            "all_six_anomalies_exact_zero": True,
            "witten_su2_parity_even_verified": True,
            "odd_real_scalar_parity_theorem_verified": True,
            "minimal_4d_str_zero_from_sm48_delta_ns": 68,
            "minimal_4d_str_zero_from_c1a_n1_delta_ns": 129,
            "minimal_4d_str_zero_max_alpha_lambda_sp": 0.032,
            "minimal_4d_str_zero_min_lambda_h": 0.0144,
            "veltman_quad_cancellation_achievable_1loop": True,
            "finite_4d_reproduces_misaligned_susy_tower": True,
            "g2_spectrum_census_pass": True,
        },
        "g3_2030_forecast_scorecard": {
            "observatories_count": 10,
            "timeline_years_count": 5,
            "competitor_frameworks_count": 4,
            "comparison_observables_count": 12,
            "roman_2026_commissioning_only_disclosed": True,
            "roman_2026_sigma_cosmology": 0.0,
            "legend_nexo_io_falsification_sigma_2030": 6.2,
            "so_neff_3gen_sigma_2030": 2.77,
            "so_r_sigma_2030": 1.19,
            "litebird_r_sigma_post2030": 3.57,
            "desi_y5_lcdm_tension_sigma_2030": 4.8,
            "hllhc_torsion_sigma_2030": 0.0,
            "belle2_charm_fcnc_sigma_2030": 0.0,
            "cited_primary_references_count": 18,
            "g3_forecast_pass": True,
        },
        "verification_ledger": {
            "mass_dim_R1": 0,
            "mass_dim_R2": 0,
            "mass_dim_R3": 1,
            "mass_dim_R4": 0,
            "slope_R1": 0,
            "slope_R2": 0,
            "slope_R3": 1,
            "slope_R4": -2,
            "r1_r4_non_conflation_preserved": True,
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
            "gigalean_declarations": 200,
            "gigalean_sorry": 0,
            "gigalean_axioms": 0,
            "gigalean_vbm_writes": 0,
            "counterfactuals_verified": 6,
            "tamper_kills": 32,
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


def make_clean_tensioned_doc() -> dict:
    """Synthetic clean fixture satisfying all criteria for THREE_PILLAR_INTERSECTION_TENSIONED."""
    doc = make_clean_consistent_doc()
    g1 = doc["g1_global_intersection"]
    g1["epsilon_l_faithful_k128"] = 205959.074
    g1["epsilon_l_operator_norm_k256"] = 8.194e9
    g1["epsilon_l_q_nonneg_projected"] = 1.046e6
    g1["heavy_uv_c2_width_alpha1000"] = 8.916195
    g1["xi_inf_canonical"] = 38.3
    g1["frg_b_mat_canonical"] = 280.8
    g1["frg_b_tot_canonical"] = 234.8
    g1["frg_as_1loop_roots_plateau"] = 0
    g1["desy5_unscreened_gap_rdom"] = 3.083
    g1["desy5_unscreened_gap_theta"] = 5.509
    g1["desy5_screened_cassini_ratio"] = 85.5
    g1["desy5_screened_llr_ratio"] = 15.6
    g1["surviving_fraction_with_1loop_as"] = 0.0
    g1["surviving_fraction_unscreened_desy5_close"] = 0.0
    g1["surviving_fraction_uncodressed_lorentz"] = 0.0
    g1["as_1loop_obstructed"] = True
    g1["desy5_unscreened_tensioned"] = True
    g1["lorentz_codressed_conditional"] = True
    g1["c2_and_2grav_open"] = True
    g1["cc_radiative_obstructed"] = True
    doc["g2_4d_anomaly_spectrum"]["finite_4d_reproduces_misaligned_susy_tower"] = False
    return doc


def _mutate_path(doc: dict, path: tuple, value) -> dict:
    cloned = copy.deepcopy(doc)
    cur = cloned
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value
    return cloned


def test_verdict_ast_standalone_stdlib_only():
    """AST zero-import hygiene gate ensuring verdict.py stays pure standalone stdlib."""
    src = (LANE / "verdict.py").read_text(encoding="utf-8")
    tree = ast.parse(src, filename="verdict.py")
    imported: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.add(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            assert node.level == 0, "relative imports disallowed in verdict.py"
            assert node.module is not None
            imported.add(node.module.split(".")[0])
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name):
                assert node.func.id not in FORBIDDEN_VERDICT_CALLS, f"forbidden call {node.func.id} in verdict.py"
            elif isinstance(node.func, ast.Attribute):
                assert node.func.attr != "import_module", "dynamic import disallowed in verdict.py"
    disallowed = imported - ALLOWED_VERDICT_IMPORTS
    assert not disallowed, f"disallowed imports in verdict.py: {sorted(disallowed)}"


TAMPER_MUTATIONS = [
    ("T01_bool_as_int_lean_axioms", ("verification_ledger", "lean_axioms"), False),
    ("T02_bool_as_int_paid_usd", ("verification_ledger", "paid_usd"), False),
    ("T03_bool_as_int_w_fixed", ("g1_global_intersection", "w_fixed"), True),
    ("T04_bool_as_float_ns", ("g1_global_intersection", "inflation_ns_central"), True),
    ("T05_bool_as_float_roman_sigma", ("g3_2030_forecast_scorecard", "roman_2026_sigma_cosmology"), False),
    ("T06_float_as_exact_int_pins", ("verification_ledger", "gigalean_pins"), 5.0),
    ("T07_float_as_exact_int_theorems", ("verification_ledger", "lean_theorems"), 26.0),
    ("T08_float_as_exact_int_sm48_str", ("g2_4d_anomaly_spectrum", "sm48_str_m0"), -68.0),
    ("T09_negative_tamper_kills", ("verification_ledger", "tamper_kills"), -1),
    ("T10_negative_surviving_fraction", ("g1_global_intersection", "surviving_fraction_regge_core"), -0.01),
    ("T11_fraction_exceeds_one", ("g1_global_intersection", "surviving_fraction_regge_core"), 1.05),
    ("T12_subset_fraction_exceeds_core", ("g1_global_intersection", "surviving_fraction_regge_lcdm"), 0.5),
    ("T13_undeclared_top_key", ("extra_top_key",), 1),
    ("T14_undeclared_nested_g1", ("g1_global_intersection", "injected"), True),
    ("T15_undeclared_nested_g2", ("g2_4d_anomaly_spectrum", "injected"), 0),
    ("T16_undeclared_nested_g3", ("g3_2030_forecast_scorecard", "injected"), 0),
    ("T17_undeclared_nested_ledger", ("verification_ledger", "injected"), 0),
    ("T18_nonzero_lean_axioms", ("verification_ledger", "lean_axioms"), 1),
    ("T19_surviving_lean_mutation", ("verification_ledger", "lean_mutations_killed"), 25),
    ("T20_nonzero_lean_filler", ("verification_ledger", "lean_ground_filler"), 1),
    ("T21_insufficient_gigalean_pins", ("verification_ledger", "gigalean_pins"), 3),
    ("T22_nonzero_vbm_writes", ("verification_ledger", "gigalean_vbm_writes"), 1),
    ("T23_nonzero_paid_spend", ("verification_ledger", "paid_usd"), 1),
    ("T24_nonzero_spark_launches", ("verification_ledger", "spark_launches"), 1),
    ("T25_tampered_source_digest", ("source_digests", "paper5/paper5_ncqg.tex"), "0" * 64),
    ("T26_forged_b_tot_arithmetic", ("g1_global_intersection", "frg_b_tot_canonical"), -9.0),
    ("T27_forged_as_obstructed_flag", ("g1_global_intersection", "as_1loop_obstructed"), True),
    ("T28_forged_p2_regge_flag", ("g1_global_intersection", "regge_max_slope_strip"), 2.15),
    ("T29_forged_g2_orbifold_gap", ("g2_4d_anomaly_spectrum", "orbifold_10d_gap_to_target"), 477),
    ("T30_forged_g2_landau_pole", ("g2_4d_anomaly_spectrum", "minimal_4d_str_zero_max_alpha_lambda_sp"), 1.25),
    ("T31_forged_g3_roman_2026_sigma", ("g3_2030_forecast_scorecard", "roman_2026_sigma_cosmology"), 2.5),
    ("T32_forged_g3_hllhc_torsion_sigma", ("g3_2030_forecast_scorecard", "hllhc_torsion_sigma_2030"), 1.0),
    ("T33_forged_r_sep_flag", ("verification_ledger", "slope_R4"), 2),
    ("T34_insufficient_figures", ("verification_ledger", "figures_count"), 1),
    ("T35_forged_lorentz_opnorm_flag", ("g1_global_intersection", "epsilon_l_operator_norm_k256"), 8.194e9),
    ("T36_forged_weyl_kasner_flag", ("g1_global_intersection", "weyl_kasner_o_l4_vanishes"), False),
]


@pytest.mark.parametrize(("label", "path", "value"), TAMPER_MUTATIONS, ids=[x[0] for x in TAMPER_MUTATIONS])
def test_fail_closed_tamper_mutations(label, path, value):
    doc = _mutate_path(make_clean_consistent_doc(), path, value)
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
    doc = make_clean_consistent_doc()
    del doc["verification_ledger"]["lean_warnings"]
    assert classify(json.dumps(doc), repo_root=REPO)["verdict"] == INVALID


def test_negative_underflow_decimal_fails_closed():
    raw = json.dumps(make_clean_consistent_doc()).replace(
        '"inflation_ns_central": 0.964896',
        '"inflation_ns_central": -1e-400',
        1,
    )
    assert "-1e-400" in raw
    assert classify(raw, repo_root=REPO)["verdict"] == INVALID


def test_verdict_tier_consistent():
    res = classify(json.dumps(make_clean_consistent_doc()), repo_root=REPO)
    assert res["verdict"] == CONSISTENT


def test_verdict_tier_tensioned():
    res = classify(json.dumps(make_clean_tensioned_doc()), repo_root=REPO)
    assert res["verdict"] == TENSIONED


def test_verdict_tier_empty_zero_core_volume():
    doc = make_clean_tensioned_doc()
    doc["g1_global_intersection"]["surviving_fraction_regge_core"] = 0.0
    doc["g1_global_intersection"]["surviving_fraction_regge_lcdm"] = 0.0
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == EMPTY


def test_verdict_tier_empty_higgs_instability():
    doc = make_clean_tensioned_doc()
    doc["g1_global_intersection"]["rg_min_lambda_h_3sigma"] = -0.005
    doc["g1_global_intersection"]["core_p3_rg_cosmo_pass"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == EMPTY


def test_verdict_tier_empty_r1_r4_conflation():
    doc = make_clean_tensioned_doc()
    doc["verification_ledger"]["slope_R4"] = 1
    doc["verification_ledger"]["r1_r4_non_conflation_preserved"] = False
    res = classify(json.dumps(doc), repo_root=REPO)
    assert res["verdict"] == EMPTY
