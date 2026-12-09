"""Reduce measured Pillar E1, Pillar E2, and live EFT evidence to the frozen verdict."""
import json
from math import isclose, isfinite
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
MP_GEV = 2435360000000000000
M_SMG_GEV = 3290000000000000


def number(x):
    return type(x) in (int, float) and isfinite(x)


def strict_pos(x):
    return number(x) and x > 0


def bounded(xs, limit):
    return bool(xs) and all(number(x) and abs(x) <= limit for x in xs)


def near(x, y, tol=1e-11):
    return number(x) and isclose(x, y, rel_tol=tol, abs_tol=tol)


def evaluate(e1, e2, eft):
    c1, c2 = DESIGN["e1"], DESIGN["e2"]
    channels = c2["channels"]
    nmode = len(channels) + 1

    kern = e1["kernel"]
    wcr = e1["weyl_crossing_regge"]
    lpw = e1["linear_pw"]
    sp = e1["species"]

    grid = e2["grid"]
    tp = e2["transplanckian_sub_ceiling"]
    boundary = e2["boundary"]
    anch = e2["spin_anchor"]
    pm = e2["pm"]
    ctrl = e2["control"]

    e1_cinf_kernel = (
        kern["support"] == c1["support"]
        and bounded([kern["norm_error"]], c1["norm_tol"])
        and strict_pos(kern["interior_min"])
        and number(kern["endpoint_left_val"]) and 0 <= kern["endpoint_left_val"] <= c1["endpoint_vanishing_tol"]
        and number(kern["endpoint_right_val"]) and 0 <= kern["endpoint_right_val"] <= c1["endpoint_vanishing_tol"]
        and bounded([kern["hilbert_max_rel_err"]], c1["hilbert_rel_tol"])
        and bounded([kern["residue_factorial_max_rel_err"]], c1["residue_factorial_rel_tol"])
        and bounded([kern["taylor_max_scaled_err"]], c1["taylor_scaled_tol"])
        and near(kern["c_hh_strict"], 0) and kern["c_hh_strict"] == 0
        and near(kern["c_R2"], 0) and kern["c_R2"] == 0
        and strict_pos(kern["a2d_g0_R4"])
        and strict_pos(kern["a2d_g2_over_g0"]) and kern["a2d_g2_over_g0"] < 1.0
        and strict_pos(kern["a2d_g3_over_g0"]) and kern["a2d_g3_over_g0"] < 1.0
    )

    regge_map = wcr["regge_exponents_by_channel"]
    e1_weyl_crossing_regge = (
        bounded([
            wcr["weyl_magnitude_max_residual"],
            wcr["fermi_pp_residual"],
            wcr["fermi_pm_residual"],
            wcr["crossing_gpsi_residual"],
            wcr["crossing_hpsi_residual"],
        ], c1["weyl_residual_tol"])
        and wcr["annihilation_rank"] == 1
        and near(wcr["annihilation_signed_cycle"], -36.0, 1e-10)
        and near(wcr["annihilation_trace"], -16.0, 1e-10)
        and set(regge_map.keys()) == set(channels)
        and all(number(regge_map[ch]) and regge_map[ch] <= c1["regge_exponent_max"] for ch in channels)
        and number(wcr["contact_regge_exponent"])
        and wcr["contact_regge_exponent"] <= c1["contact_regge_exponent_max"]
    )

    e1_linear_pw_positivity = (
        isinstance(lpw["alpha_count"], int) and lpw["alpha_count"] >= c1["linear_pw_min_alphas"]
        and number(lpw["alpha_min"]) and lpw["alpha_min"] <= c1["linear_pw_alpha_range"][0] * (1 + 1e-9)
        and number(lpw["alpha_max"]) and lpw["alpha_max"] >= c1["linear_pw_alpha_range"][1] * (1 - 1e-9)
        and isinstance(lpw["max_integer_j"], int) and lpw["max_integer_j"] >= c1["linear_pw_max_integer_j"]
        and isinstance(lpw["max_half_two_j"], int) and lpw["max_half_two_j"] >= c1["linear_pw_max_half_two_j"]
        and isinstance(lpw["entries_checked"], int) and lpw["entries_checked"] >= c1["linear_pw_min_entries"]
        and lpw["resolved_linear_negatives"] == 0
        and number(lpw["min_eigenvalue_plus_10err"]) and lpw["min_eigenvalue_plus_10err"] >= 0.0
    )

    sp_h = sp["horizons"]
    species_ok = (
        all(h in sp_h for h in c1["species_horizons"])
        and all(
            number(sp_h[h]["root_gev_250"])
            and M_SMG_GEV < sp_h[h]["root_gev_250"] < MP_GEV / 2
            and number(sp_h[h]["root_gev_125"])
            and sp_h[h]["lower_sign"] == 1 and sp_h[h]["upper_sign"] == 1
            and bounded([sp_h[h]["rel_truncation_shift"]], c1["species_truncation_rel_tol"])
            for h in c1["species_horizons"]
        )
    )
    eft_ok = (
        eft["sha256"] == c1["bounds_sha256"]
        and len(eft["admissible_rungs"]) >= 3
        and all(
            number(r["mass_gev"]) and 0 < r["mass_gev"] < MP_GEV / 2
            and sorted(r["units"]) == sorted(c1["eft_units"])
            and all(
                v["status"] == "ADMISSIBLE"
                and near(v["c_hh"], 0) and near(v["c_R2"], 0)
                and v["c_hh"] == 0 and v["c_R2"] == 0
                and strict_pos(v["min_margin"])
                for v in r["units"].values()
            )
            for r in eft["admissible_rungs"]
        )
        and len(eft["rejected_rungs"]) >= 2
        and all(
            number(r["mass_gev"]) and r["mass_gev"] >= MP_GEV / 2
            and r["units"]["dimensionless_M"]["status"] == "FAIL_CLOSED_INVALID"
            for r in eft["rejected_rungs"]
        )
    )
    e1_live_amd01_and_species = species_ok and eft_ok

    expected_masses = sorted(c2["sub_ceiling_masses_over_mp"] + c2["heavy_masses_over_mp"])
    got_masses = sorted(grid["mass_rungs_over_mp"]) if isinstance(grid["mass_rungs_over_mp"], list) else []
    e2_grid = (
        isinstance(grid["size"], int) and grid["size"] >= c2["min_points"]
        and isinstance(grid["near_horizon"], int) and grid["near_horizon"] >= c2["min_near_horizon"]
        and near(grid["alpha_min"], c2["alpha_range"][0])
        and near(grid["alpha_max"], c2["alpha_range"][1])
        and near(grid["energy_min"], c2["energy_range_reduced_planck"][0])
        and near(grid["energy_max"], c2["energy_range_reduced_planck"][1])
        and near(grid["min_b_over_rs"], 1.0)
        and number(grid["max_b_over_rs"]) and grid["max_b_over_rs"] >= c2["min_ratio_max"]
        and grid["channels"] == channels
        and grid["block_size"] == 3
        and len(got_masses) == len(expected_masses)
        and all(near(a, b, 1e-9) for a, b in zip(got_masses, expected_masses))
    )

    e2_contraction = (
        len(grid["max_singular_excess_by_mode"]) == nmode
        and all(number(x) and x <= c2["contraction_abs_tol"] for x in grid["max_singular_excess_by_mode"])
        and number(grid["min_absorption_scaled"])
        and grid["min_absorption_scaled"] >= -c2["absorption_scaled_tol"]
        and len(tp["max_singular_excess_by_mode"]) == nmode
        and all(number(x) and x <= c2["contraction_abs_tol"] for x in tp["max_singular_excess_by_mode"])
        and number(tp["min_absorption_scaled"])
        and tp["min_absorption_scaled"] >= -c2["absorption_scaled_tol"]
    )

    e2_spin_overlap = (
        anch["two_j"] == c2["breakdown_two_j"]
        and near(anch["alpha"], c2["breakdown_alpha"])
        and number(anch["born_min"]) and number(anch["born_quadrature_error"])
        and anch["born_min"] < -10.0 * abs(anch["born_quadrature_error"])
        and number(anch["b_over_rs"]) and anch["b_over_rs"] >= 1.0
        and number(anch["eikonal_max_singular_excess"])
        and anch["eikonal_max_singular_excess"] <= c2["contraction_abs_tol"]
        and number(anch["phase_matching_error"])
        and abs(anch["phase_matching_error"]) <= c2["quadrature_scaled_tol"]
    )

    e2_c1_boundaries = (
        sorted(r["alpha"] for r in boundary) == sorted(c2["boundary_alphas"])
        and all(
            isinstance(r["points"], int) and r["points"] >= c2["min_impact_ratios_per_boundary"]
            and bounded([r["phase_gap_scaled"]], c2["phase_gap_scaled_tol"])
            and bounded([r["one_sided_slope_gap_1st_fine"], r["one_sided_slope_gap_2nd"]], c2["slope_gap_scaled_tol"])
            and number(r["slope_halving_ratio"])
            and 0.0 <= r["slope_halving_ratio"] <= c2["slope_halving_ratio_max"]
            for r in boundary
        )
    )

    e2_causal_delay_sub_ceiling = (
        len(grid["sub_ceiling_min_delay_by_mode"]) == nmode
        and all(strict_pos(x) for x in grid["sub_ceiling_min_delay_by_mode"])
        and strict_pos(grid["sub_ceiling_min_delay_minus_fd_error"])
        and number(tp["mass_over_mp"]) and tp["mass_over_mp"] <= 0.02
        and number(tp["energy_max"]) and tp["energy_max"] >= c2["energy_range_reduced_planck"][1] * (1 - 1e-12)
        and number(tp["alpha_max"]) and tp["alpha_max"] > c2["alpha_range"][1]
        and isinstance(tp["points"], int) and tp["points"] >= c2["transplanckian_min_points"]
        and len(tp["min_delay_by_mode"]) == nmode
        and all(strict_pos(x) for x in tp["min_delay_by_mode"])
        and strict_pos(tp["min_delay_minus_fd_error"])
    )

    e2_causal_delay_heavy_rungs = (
        len(grid["heavy_rungs_min_delay_by_mode"]) == nmode
        and all(strict_pos(x) for x in grid["heavy_rungs_min_delay_by_mode"])
        and strict_pos(grid["heavy_rungs_min_delay_minus_fd_error"])
    )

    e2_mixed_curvature_negative_control = (
        strict_pos(ctrl["frequency_step"])
        and strict_pos(ctrl["original_delay"])
        and strict_pos(-ctrl["injected_delay"])
    )

    e2_quadrature = bounded(e2["quadrature_errors"], c2["quadrature_scaled_tol"])

    e2_pm_matching = (
        len(pm["scaled_errors"]) == 3
        and bounded(pm["scaled_errors"], c2["pm_scaled_tol"])
        and number(pm["theta_3pm_coeff"])
        and bounded([pm["theta_3pm_rel_err"]], c2["pm_scaled_tol"])
        and bounded([pm["hankel_3pm_identity_rel_err"]], c2["hankel_3pm_identity_rel_tol"])
        and bounded([tp["voronoi_regge_overlap_alpha1000"]], c2["voronoi_regge_overlap_tol"])
    )

    flags = {
        "e1_cinf_kernel": e1_cinf_kernel,
        "e1_weyl_crossing_regge": e1_weyl_crossing_regge,
        "e1_linear_pw_positivity": e1_linear_pw_positivity,
        "e1_live_amd01_and_species": e1_live_amd01_and_species,
        "e2_grid": e2_grid,
        "e2_contraction": e2_contraction,
        "e2_spin_overlap": e2_spin_overlap,
        "e2_c1_boundaries": e2_c1_boundaries,
        "e2_causal_delay_sub_ceiling": e2_causal_delay_sub_ceiling,
        "e2_causal_delay_heavy_rungs": e2_causal_delay_heavy_rungs,
        "e2_mixed_curvature_negative_control": e2_mixed_curvature_negative_control,
        "e2_quadrature": e2_quadrature,
        "e2_pm_matching": e2_pm_matching,
    }

    core_sub_ceiling = all(v for k, v in flags.items() if k != "e2_causal_delay_heavy_rungs")
    if core_sub_ceiling and flags["e2_causal_delay_heavy_rungs"]:
        label = "UNIFIED_EIKONAL_CINF_3PM_VERIFIED"
    elif core_sub_ceiling:
        label = "PARTIAL_SUB_CEILING_ONLY"
    else:
        label = "CINF_EIKONAL_3PM_NOT_VERIFIED"

    return {
        "verdict": label,
        "flags": flags,
        "failed": [name for name, passed in flags.items() if not passed],
    }
