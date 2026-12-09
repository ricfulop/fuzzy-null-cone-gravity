"""Reduce measured margins, coverage and model controls to the frozen verdict."""
import json
from math import isclose, isfinite, pi
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def number(x):
    return type(x) in (int, float) and isfinite(x)


def strict_margin(x):
    return number(x) and x > 0


def bounded(xs, limit):
    return bool(xs) and all(number(x) and abs(x) <= limit for x in xs)


def near(x, y):
    return number(x) and isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)


def evaluate(eikonal, horizon, eft):
    u1, u2 = DESIGN["u1"], DESIGN["u2"]
    grid = eikonal["grid"]
    boundary = eikonal["boundary"]
    control = eikonal["control"]
    anch = eikonal["spin_anchor"]
    area_rows = {row["area"]: row for row in horizon["compression"]}
    above_ceiling = [r for r in area_rows.values() if r["area"] >= horizon["minimum_area"]]
    small = horizon["dense_comparison"]
    counts = {r["area"]: r for r in horizon["counting"]}
    top_count = counts.get(2**u2["counting_dyadic_max_power"], {})
    nmode = len(u1["channels"]) + 1
    flags = {
        "grid": (
            grid["size"] >= u1["min_points"] and grid["near_horizon"] >= 32
            and near(grid["alpha_min"], u1["alpha_range"][0])
            and near(grid["alpha_max"], u1["alpha_range"][1])
            and near(grid["energy_min"], u1["energy_range_reduced_planck"][0])
            and near(grid["energy_max"], u1["energy_range_reduced_planck"][1])
            and near(grid["min_b_over_rs"], 1)
            and grid["max_b_over_rs"] >= u1["min_ratio_max"]
            and grid["channels"] == u1["channels"]
            and grid["block_size"] == 3
        ),
        "c1_boundaries": (
            sorted(r["alpha"] for r in boundary) == u1["boundary_alphas"]
            and all(r["points"] >= u1["min_impact_ratios_per_boundary"]
                    and bounded([r["phase_gap_scaled"], r["one_sided_slope_gap_scaled"]],
                                u1["continuity_scaled_tol"])
                    for r in boundary)
        ),
        "causal_delay": (
            len(grid["min_delay_by_mode"]) == nmode
            and all(strict_margin(x) for x in grid["min_delay_by_mode"])
            and strict_margin(grid["min_delay_minus_fd_error"])
        ),
        "contraction": (
            len(grid["max_singular_excess_by_mode"]) == nmode
            and all(number(x) and x <= u1["contraction_abs_tol"]
                    for x in grid["max_singular_excess_by_mode"])
            and number(grid["min_absorption_scaled"])
            and grid["min_absorption_scaled"] >= -u1["absorption_scaled_tol"]
        ),
        "quadrature": bounded(eikonal["quadrature_errors"], u1["quadrature_scaled_tol"]),
        "spin_overlap": (
            anch["two_j"] == u1["breakdown_two_j"] and near(anch["alpha"], 32.0)
            and number(anch["born_min"]) and anch["born_min"] < -10 * abs(anch["born_quadrature_error"])
            and anch["b_over_rs"] >= 1
            and number(anch["eikonal_max_singular_excess"])
            and anch["eikonal_max_singular_excess"] <= u1["contraction_abs_tol"]
            and number(anch["phase_matching_error"])
            and abs(anch["phase_matching_error"]) <= u1["quadrature_scaled_tol"]
        ),
        "pm_matching": (
            len(eikonal["pm_scaled_errors"]) == 3
            and bounded(eikonal["pm_scaled_errors"], u1["pm_scaled_tol"])
        ),
        "mixed_curvature_negative_control": (
            number(control["frequency_step"]) and control["frequency_step"] > 0
            and strict_margin(control["original_delay"])
            and strict_margin(-control["injected_delay"])
        ),
        "live_amd01": (
            eft["sha256"] == u1["bounds_sha256"]
            and len(eft["rungs"]) >= 2
            and all(sorted(r["units"]) == sorted(u1["eft_units"])
                    and all(v["status"] == "ADMISSIBLE"
                            and near(v["c_hh"], 0) and near(v["c_R2"], 0)
                            and v["c_hh"] == v["c_R2"] == 0
                            and strict_margin(v["min_margin"])
                            for v in r["units"].values())
                    for r in eft["rungs"])
        ),
        "horizon_coverage": (
            all(a in area_rows for a in u2["high_areas"])
            and all(r["single_pairs"] == r["two_pairs"] == 15
                    and r["single_ir_columns"] > 0 and r["two_ir_columns"] > 0
                    for r in above_ceiling)
            and {2**20, 2**21}.issubset({r["area"] for r in above_ceiling})
        ),
        "dense_validation": (
            sorted(r["area"] for r in small) == u2["small_area_controls"]
            and all(r["observables"] >= 30
                    and bounded([r["error"]], u2["max_dense_comparison_error"])
                    for r in small)
        ),
        "ir_subdominance": (
            {2**20, 2**21}.issubset({r["area"] for r in above_ceiling})
            and all(strict_margin(r["single_ir"]) and r["single_ir"] < 4*pi/r["area"]
                    and strict_margin(r["two_ir"]) and r["two_ir"] < 4*pi/r["area"]
                    for r in above_ceiling)
        ),
        "ir_hermiticity": (
            {2**20, 2**21}.issubset({r["area"] for r in above_ceiling})
            and bounded([r["ir_hermiticity"] for r in above_ceiling],
                        u2["max_ir_hermiticity_error"])
        ),
        "hopf_exchange": (
            {2**20, 2**21}.issubset({r["area"] for r in above_ceiling})
            and bounded([r["hopf_closure"] for r in above_ceiling], u2["max_hopf_closure_error"])
            and bounded([r["exchange_unitarity"] for r in above_ceiling], u2["max_exchange_unitarity_error"])
        ),
        "finite_entropy_exponent": (
            all(2**k in counts for k in range(u2["counting_dyadic_min_power"],
                                               u2["counting_dyadic_max_power"] + 1))
            and bounded([top_count.get("alpha_dyadic_gap")], u2["max_finite_exponent_gap"])
        ),
    }
    complete = all(flags.values())
    return {
        "verdict": "FINITE_GRID_BRIDGE_PASSED" if complete else "FULL_BRIDGE_NOT_VERIFIED",
        "flags": flags,
        "failed": [name for name, passed in flags.items() if not passed],
    }
