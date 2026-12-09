"""Frozen controls for evidence-bound Wave 49 Track 3 verdict logic."""
from copy import deepcopy
import importlib.util
from pathlib import Path

import pytest


spec = importlib.util.spec_from_file_location(
    "wave49_verdict", Path(__file__).resolve().parents[1] / "verdict.py"
)
verdict = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verdict)


@pytest.fixture
def evidence():
    c1, c2 = verdict.DESIGN["e1"], verdict.DESIGN["e2"]
    channels = c2["channels"]
    nmode = len(channels) + 1
    e1 = {
        "kernel": {
            "support": list(c1["support"]),
            "norm_error": 1e-15,
            "interior_min": 1e-12,
            "endpoint_left_val": 1e-150,
            "endpoint_right_val": 1e-150,
            "hilbert_max_rel_err": 1e-14,
            "residue_factorial_max_rel_err": 1e-65,
            "taylor_max_scaled_err": 1e-60,
            "c_hh_strict": 0.0,
            "c_R2": 0.0,
            "a2d_g0_R4": 0.54,
            "a2d_g2_over_g0": 0.37,
            "a2d_g3_over_g0": 0.36,
        },
        "weyl_crossing_regge": {
            "weyl_magnitude_max_residual": 0.0,
            "fermi_pp_residual": 0.0,
            "fermi_pm_residual": 0.0,
            "crossing_gpsi_residual": 0.0,
            "crossing_hpsi_residual": 0.0,
            "annihilation_rank": 1,
            "annihilation_signed_cycle": -36.0,
            "annihilation_trace": -16.0,
            "regge_exponents_by_channel": {ch: 1.5 for ch in channels},
            "contact_regge_exponent": 0.0,
        },
        "linear_pw": {
            "alpha_count": 160,
            "alpha_min": 0.0001,
            "alpha_max": 100.5,
            "max_integer_j": 60,
            "max_half_two_j": 79,
            "entries_checked": 60000,
            "resolved_linear_negatives": 0,
            "min_eigenvalue_plus_10err": 0.0,
        },
        "species": {
            "horizons": {
                h: {
                    "root_gev_250": 5e16,
                    "root_gev_125": 5.02e16,
                    "lower_sign": 1,
                    "upper_sign": 1,
                    "rel_truncation_shift": 0.004,
                }
                for h in c1["species_horizons"]
            }
        },
    }
    e2 = {
        "grid": {
            "size": 30000,
            "near_horizon": 100,
            "alpha_min": c2["alpha_range"][0],
            "alpha_max": c2["alpha_range"][1],
            "energy_min": c2["energy_range_reduced_planck"][0],
            "energy_max": c2["energy_range_reduced_planck"][1],
            "min_b_over_rs": 1.0,
            "max_b_over_rs": 10.0,
            "channels": list(channels),
            "block_size": 3,
            "mass_rungs_over_mp": list(c2["sub_ceiling_masses_over_mp"]) + list(c2["heavy_masses_over_mp"]),
            "max_singular_excess_by_mode": [0.0] * nmode,
            "min_absorption_scaled": 0.0,
            "sub_ceiling_min_delay_by_mode": [0.01] * nmode,
            "sub_ceiling_min_delay_minus_fd_error": 0.009,
            "heavy_rungs_min_delay_by_mode": [0.05] * nmode,
            "heavy_rungs_min_delay_minus_fd_error": 0.049,
        },
        "transplanckian_sub_ceiling": {
            "mass_over_mp": 0.01943270798886,
            "energy_max": 20.0,
            "alpha_max": 1059170.0,
            "points": 640,
            "min_delay_by_mode": [0.5] * nmode,
            "min_delay_minus_fd_error": 0.49,
            "max_singular_excess_by_mode": [0.0] * nmode,
            "min_absorption_scaled": 0.0,
            "voronoi_regge_overlap_alpha1000": 1e-13,
        },
        "boundary": [
            {
                "alpha": a,
                "points": 64,
                "phase_gap_scaled": 1e-4,
                "one_sided_slope_gap_1st_fine": 2e-5,
                "one_sided_slope_gap_2nd": 1e-8,
                "slope_halving_ratio": 0.50,
            }
            for a in c2["boundary_alphas"]
        ],
        "spin_anchor": {
            "alpha": 32.0,
            "two_j": 104,
            "b_over_rs": 2e7,
            "born_min": -4e-13,
            "born_quadrature_error": 1e-21,
            "eikonal_max_singular_excess": 0.0,
            "phase_matching_error": 5e-5,
        },
        "quadrature_errors": [1e-9, 5e-9],
        "pm": {
            "scaled_errors": [3e-7, 2e-7, 2e-7],
            "theta_3pm_coeff": 4.0 / 3.0,
            "theta_3pm_rel_err": 1e-6,
            "hankel_3pm_identity_rel_err": 1e-13,
        },
        "control": {
            "frequency_step": 1e-5,
            "original_delay": 0.1,
            "injected_delay": -5.0,
        },
    }
    units_ok = {u: {"status": "ADMISSIBLE", "c_hh": 0.0, "c_R2": 0.0, "min_margin": 100.0} for u in c1["eft_units"]}
    eft = {
        "sha256": c1["bounds_sha256"],
        "admissible_rungs": [
            {"mass_gev": 3.29e15, "units": deepcopy(units_ok)},
            {"mass_gev": 4.73e16, "units": deepcopy(units_ok)},
            {"mass_gev": 4.76e16, "units": deepcopy(units_ok)},
        ],
        "rejected_rungs": [
            {"mass_gev": verdict.MP_GEV // 2, "units": {"dimensionless_M": {"status": "FAIL_CLOSED_INVALID"}}},
            {"mass_gev": int(0.632455532 * verdict.MP_GEV), "units": {"dimensionless_M": {"status": "FAIL_CLOSED_INVALID"}}},
        ],
    }
    return e1, e2, eft


def test_full_verified(evidence):
    res = verdict.evaluate(*evidence)
    assert res["verdict"] == "UNIFIED_EIKONAL_CINF_3PM_VERIFIED"
    assert res["failed"] == []


def test_partial_sub_ceiling_only(evidence):
    evidence[1]["grid"]["heavy_rungs_min_delay_by_mode"][0] = -1.0
    res = verdict.evaluate(*evidence)
    assert res["verdict"] == "PARTIAL_SUB_CEILING_ONLY"
    assert res["failed"] == ["e2_causal_delay_heavy_rungs"]


@pytest.mark.parametrize(("index", "path", "value", "flag"), [
    (0, ("kernel", "endpoint_left_val"), 1e-5, "e1_cinf_kernel"),
    (0, ("kernel", "c_hh_strict"), 1e-30, "e1_cinf_kernel"),
    (0, ("weyl_crossing_regge", "annihilation_signed_cycle"), 36.0, "e1_weyl_crossing_regge"),
    (0, ("weyl_crossing_regge", "regge_exponents_by_channel", "hh_pp"), 2.05, "e1_weyl_crossing_regge"),
    (0, ("linear_pw", "resolved_linear_negatives"), 1, "e1_linear_pw_positivity"),
    (0, ("species", "horizons", "100.5", "root_gev_250"), 2e18, "e1_live_amd01_and_species"),
    (2, ("admissible_rungs", 0, "units", "physical_GeV", "c_R2"), 1e-40, "e1_live_amd01_and_species"),
    (2, ("rejected_rungs", 1, "units", "dimensionless_M", "status"), "ADMISSIBLE", "e1_live_amd01_and_species"),
    (1, ("grid", "size"), 24999, "e2_grid"),
    (1, ("grid", "max_singular_excess_by_mode", 12), 1e-8, "e2_contraction"),
    (1, ("spin_anchor", "born_min"), -1e-22, "e2_spin_overlap"),
    (1, ("boundary", 0, "one_sided_slope_gap_1st_fine"), 2e-4, "e2_c1_boundaries"),
    (1, ("boundary", 0, "slope_halving_ratio"), 0.85, "e2_c1_boundaries"),
    (1, ("grid", "sub_ceiling_min_delay_by_mode", 2), -0.01, "e2_causal_delay_sub_ceiling"),
    (1, ("transplanckian_sub_ceiling", "energy_max"), 10.0, "e2_causal_delay_sub_ceiling"),
    (1, ("control", "injected_delay"), 0.05, "e2_mixed_curvature_negative_control"),
    (1, ("quadrature_errors",), [0.005], "e2_quadrature"),
    (1, ("pm", "scaled_errors", 2), 0.001, "e2_pm_matching"),
    (1, ("pm", "theta_3pm_rel_err"), 0.001, "e2_pm_matching"),
    (1, ("transplanckian_sub_ceiling", "voronoi_regge_overlap_alpha1000"), 1e-6, "e2_pm_matching"),
])
def test_gate_rejects_failure(evidence, index, path, value, flag):
    target = evidence[index]
    for key in path[:-1]:
        target = target[key]
    target[path[-1]] = value
    res = verdict.evaluate(*evidence)
    assert flag in res["failed"]
    assert res["verdict"] == "CINF_EIKONAL_3PM_NOT_VERIFIED"
