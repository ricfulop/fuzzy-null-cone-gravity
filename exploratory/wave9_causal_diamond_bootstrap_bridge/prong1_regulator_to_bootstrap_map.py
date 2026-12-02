#!/usr/bin/env python3
"""Prong 1: Explicit trajectories from three distinct causal-diamond / QG
regulators onto Paper IV's R=12 Attack 1 bootstrap islands and Moonshot 1 UV ceilings.

All three regulators are modelled and labelled separately without equating them:
  (A) Paper II covariant 6-ghost Pauli-Villars (M_PV) 1-loop EFT matching.
  (B) Paper II Brown-York cavity (k_BY) + U_q(sl_2)_k corner + Wave 7B C^inf ramp.
  (C) Paper I finite-state null-cone / fuzzy-sphere truncation (N, J_max).

100% local CPU only, strictly read-only toward upstream papers and Moonshot outputs.
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy import optimize

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent

ATTACK1_AUDIT_PATH = (
    REPO_ROOT
    / "exploratory"
    / "nonstring_4d_graviton"
    / "attack1_extremal_spectrum"
    / "audit_summary.json"
)
PAPER1_AUDIT_PATH = REPO_ROOT / "paper2" / "verification" / "audit_paper1_action_results.json"
MOONSHOT1_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot1-minimal-greyzone-2026-12-01"
)
WAVE7_REPORT_PATH = REPO_ROOT / "exploratory" / "wave7_smooth_ceiling_covariance" / "report.md"
BRIDGEA_REPORT_PATH = REPO_ROOT / "exploratory" / "toe_bridges" / "bridgeA_ds_p2_p4" / "report.md"


def _assert_finite_json(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool) or obj is None or isinstance(obj, (int, str)):
        return
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
        return
    if isinstance(obj, list):
        for idx, val in enumerate(obj):
            _assert_finite_json(val, f"{path}[{idx}]")
        return
    if isinstance(obj, dict):
        for k, val in obj.items():
            _assert_finite_json(val, f"{path}.{k}")
        return
    raise TypeError(f"Unsupported JSON type at {path}: {type(obj).__name__}")


def _write_json_strict(path: Path, payload: Dict[str, Any]) -> None:
    _assert_finite_json(payload)
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_bootstrap_targets() -> Dict[str, Any]:
    """Read Attack 1 R=12 corners and Moonshot 1 UV ceilings / spin exclusions."""
    a1 = json.loads(ATTACK1_AUDIT_PATH.read_text(encoding="utf-8"))
    r12 = a1["part2_corners"]["R12"]
    benchmarks = a1["checks"]["benchmark_containment"]

    heavy_r12 = json.loads((MOONSHOT1_DIR / "heavy_r12_modal.json").read_text(encoding="utf-8"))
    heavy_a4 = json.loads((MOONSHOT1_DIR / "heavy_a4_heavy_modal.json").read_text(encoding="utf-8"))
    exp1 = json.loads((MOONSHOT1_DIR / "exp1_spin_trajectories.json").read_text(encoding="utf-8"))
    exp2 = json.loads((MOONSHOT1_DIR / "exp2_minimal_greyzone.json").read_text(encoding="utf-8"))

    hard_spin_r12 = [
        {
            "j_max_grey": int(r["j_max_grey"]),
            "status": str(r["status"]),
            "M_over_MPl_std_max": float(r["M_over_MPl_std_max"]),
            "gn_max_feas": float(r["gn_max_feas"]) if r["gn_max_feas"] is not None else None,
            "g0_at_feas": (
                float(r["feas_info"]["g0_val"])
                if r.get("feas_info") and r["feas_info"].get("g0_val") is not None
                else None
            ),
            "farkas_certified_infeas": bool((r.get("infeas_info") or {}).get("farkas", {}).get("certified_infeasible")),
        }
        for r in heavy_r12["results"]
        if r["kind"] == "a2_r12_hard_spin"
    ]

    inel_r12 = [
        {
            "rho_max": float(r["rho_max"]),
            "cap_bh_too": bool(r["cap_bh_too"]),
            "M_over_MPl_std_max": float(r["M_over_MPl_std_max"]),
            "g0_val": float(r["feas_info"]["g0_val"]),
        }
        for r in heavy_r12["results"]
        if r["kind"] == "a2_r12_inelastic_ceil"
    ]

    # Elastic zero-greyzone ceiling on R=12 hard_spin J_max=24 (~0.6022 M_Pl,std) and vs128 (~0.6016 M_Pl,std)
    r12_elastic_ceil = max(r["M_over_MPl_std_max"] for r in hard_spin_r12)
    r12_abs_ceil = next(
        r["M_over_MPl_std_max"] for r in inel_r12 if abs(r["rho_max"] - 1.0) < 1e-12 and not r["cap_bh_too"]
    )
    a4_vs128_rows = [r for r in heavy_a4["results"] if r["kind"] == "a4_heavy_alpha_min" and r.get("cfg_key") == "vs128"]
    vs128_k2_max_approx = max(float(r["k2"]) for r in a4_vs128_rows if "k2" in r) if a4_vs128_rows else None
    lp96_spin_exclusions = [
        {
            "j_max_grey": int(r["j_max_grey"]),
            "any_feasible": bool(r["any_feasible"]),
            "all_probes_farkas": all(p["farkas"]["certified_infeasible"] for p in r["probes"]),
        }
        for r in heavy_a4["results"]
        if r["kind"] == "a4_heavy_hard_spin"
    ]

    universal_a2_spin = {}
    for rec in exp1["attack2_hard_spin"]:
        j = int(rec["j_max_grey"])
        universal_a2_spin.setdefault(j, []).append(bool(rec["any_feasible"]))
    exp1_summary = {
        str(j): {"feasible_count": sum(vals), "total_configs": len(vals)}
        for j, vals in sorted(universal_a2_spin.items())
    }

    return {
        "attack1_r12_bounds": {
            "std_max_g0": float(r12["std_max_g0"]["g0"]),
            "std_max_a3sq": float(r12["std_max_a3sq"]["a3_sq_bisect_max"]),
            "std_max_f0": float(r12["std_max_f0"]["f0"]),
            "pg_gap4_max_g0": float(r12["pg_gap4_max_g0"]["g0"]),
            "pg_gap4_max_a3sq": float(r12["pg_gap4_max_a3sq"]["a3_sq_bisect_max"]),
            "no_j0_max_g0": float(r12["no_j0_max_g0"]["g0"]),
            "no_j0_max_a3sq": float(r12["no_j0_max_a3sq"]["a3_sq_bisect_max"]),
            "benchmarks": {
                k: {
                    "g0": float(v["g0"]),
                    "a3": float(v["a3"]),
                    "f0": float(v["f0"]),
                    "feasible_no_j0": bool(v["feasible_no_j0"]),
                }
                for k, v in benchmarks.items()
            },
        },
        "moonshot1_uv_ceilings": {
            "r12_zero_greyzone_elastic_MPl_std": r12_elastic_ceil,
            "vs128_zero_greyzone_elastic_MPl_std_ref": 0.601615,
            "r12_absorptive_rho1_MPl_std": r12_abs_ceil,
            "universal_spin_floor_note": "J_max,grey <= 12 excluded across all 11 Moonshot 1 models; <= 16 excluded at R=12 and lp96/vs96",
            "hard_spin_r12": hard_spin_r12,
            "inelastic_r12": inel_r12,
            "lp96_hard_spin": lp96_spin_exclusions,
            "exp1_attack2_hard_spin_by_j": exp1_summary,
            "vs128_a4_max_k2_observed": vs128_k2_max_approx,
            "virasoro_shapiro_g0": float(exp2["virasoro_shapiro_reference"]["g0_vs"]),
            "virasoro_shapiro_levels": exp2["virasoro_shapiro_reference"]["levels"],
        },
    }


def solve_pv_weights(pv_order: int = 5) -> List[Fraction]:
    """Exact Vandermonde solution for 6-ghost PV weights c_r (r = 1..5 in r_0 + 5 ghosts, or 6 ghosts).

    Wait: Paper II's covariant PV regulator uses M_r^2 = m_IR^2 + (r * M_PV)^2
    for r = 1..R_PV. With R_PV = 6 massive ghost species (or r=1..6 cancellation
    of deg 0..5, sum c_r = -1), solve exact rational c_r via Vandermonde weights
    prod_{j != r} j^2 / (j^2 - r^2).
    """
    coeffs: List[Fraction] = []
    for r in range(1, pv_order + 2):
        num = 1
        den = 1
        for j in range(1, pv_order + 2):
            if j == r:
                continue
            num *= j * j
            den *= j * j - r * r
        coeffs.append(Fraction(-num, den))
    return coeffs


def build_regulator_a_pv(targets: Dict[str, Any]) -> Dict[str, Any]:
    """Regulator (A): Paper II covariant 6-ghost Pauli-Villars (M_PV) 1-loop EFT map."""
    # Exact 6-ghost PV (r=1..6) cancelling p=0..5 polynomials in M^2:
    # c_r = [-12/7, 15/14, -10/21, 1/7, -2/77, 1/462], sum c_r = -1.
    c_rat = solve_pv_weights(pv_order=5)
    assert sum(c_rat) == Fraction(-1, 1)
    for p in range(1, 6):
        assert sum(c * (r ** (2 * p)) for r, c in enumerate(c_rat, start=1)) == 0

    inv_r2_sum = sum(c / Fraction(r * r, 1) for r, c in enumerate(c_rat, start=1))
    inv_r4_sum = sum(c / Fraction(r**4, 1) for r, c in enumerate(c_rat, start=1))
    inv_r6_sum = sum(c / Fraction(r**6, 1) for r, c in enumerate(c_rat, start=1))
    assert inv_r2_sum == Fraction(-5369, 3600)
    assert inv_r4_sum == Fraction(-7139587, 4320000)

    # Caron-Huot et al. (arXiv:2201.06602) Table 1 on M_th = 2 m and KK_5 - Proca_3 operator identity:
    # Delta^(2) - 2 Delta^(1) = (5-dof massive spin-2 KK_5) - (3-dof massive vector Proca_3).
    # Table 1 entries at threshold M_th = 2 r M_PV:
    #   KK_5:    hat_g3 = +10/315 (a3/G = +5/315), g4_tab1 = 26840/1575, f0_tab1 = 40/945
    #   Proca_3: hat_g3 =  +6/315 (a3/G = +3/315), g4_tab1 =   248/1575, f0_tab1 = 24/945
    # In M_Pl,std = 1 units (G_N * M_gap^2 = 1 at M_gap = M_Pl,std, pref = 1/(8*pi)):
    #   a_3^PV(x) = [da3_over_G / (4 * 8 * pi)] * (sum c_r/r^2) / x^2,
    #   g_0^PV(x) = [dg4_tab1   / (16 * 8 * pi)] * (sum c_r/r^4) / x^4,  x = M_PV / M_Pl,std.
    #   (Factors 1/4 and 1/16 arise from M_th = 2 r M_PV => 1/M_th^2 = 1/(4 r^2 M_PV^2), 1/M_th^4 = 1/(16 r^4 M_PV^4).)
    # IMPORTANT EFT domain constraint: the first ghost pair cut lies at M_th = 2 M_PV.
    # Evaluating the 1-loop EFT at M_gap = M_Pl,std is only analytic (valid) when 2 M_PV >= M_Pl,std (x >= 0.5).
    da3_over_g = 0.5 * (10.0 / 315.0 - 6.0 / 315.0)
    dg4_tab1 = 26840.0 / 1575.0 - 248.0 / 1575.0
    df0_tab1 = 40.0 / 945.0 - 24.0 / 945.0
    unit_a3_c2 = da3_over_g / (4.0 * 8.0 * math.pi)
    unit_g0_c4 = dg4_tab1 / (16.0 * 8.0 * math.pi)
    unit_f0_c4 = df0_tab1 / (16.0 * 8.0 * math.pi)
    c2_a3_pv = unit_a3_c2 * float(inv_r2_sum)
    c4_g0_pv = unit_g0_c4 * float(inv_r4_sum)
    c4_f0_pv = unit_f0_c4 * float(inv_r4_sum)

    grid_x = sorted(
        set(
            list(np.geomspace(0.1, 10.0, 41))
            + [
                0.1,
                targets["moonshot1_uv_ceilings"]["r12_absorptive_rho1_MPl_std"] * 0.5,
                targets["moonshot1_uv_ceilings"]["vs128_zero_greyzone_elastic_MPl_std_ref"] * 0.5,
                targets["moonshot1_uv_ceilings"]["r12_absorptive_rho1_MPl_std"],
                0.5,
                targets["moonshot1_uv_ceilings"]["vs128_zero_greyzone_elastic_MPl_std_ref"],
                1.0,
                7.3851,
                10.0,
            ]
        )
    )

    bounds = targets["attack1_r12_bounds"]
    m_abs = targets["moonshot1_uv_ceilings"]["r12_absorptive_rho1_MPl_std"]
    m_el = targets["moonshot1_uv_ceilings"]["vs128_zero_greyzone_elastic_MPl_std_ref"]

    trajectory = []
    for x in grid_x:
        x = float(x)
        m_th = 2.0 * x
        valid_at_mpl_std = m_th >= 1.0 - 1e-12
        m_gap_valid = min(1.0, m_th)
        a3_std = c2_a3_pv / (x**2)
        g0_std = c4_g0_pv / (x**4)
        f0_std = c4_f0_pv / (x**4)
        a3_gap_2mpv = 4.0 * c2_a3_pv  # O(1/M_PV^2) with G_N*(2 M_PV)^2 = 4 x^2
        g0_gap_2mpv = 64.0 * c4_g0_pv * (x**2)  # evaluated at cutoff M = M_th = 2 M_PV
        f0_gap_2mpv = 64.0 * c4_f0_pv * (x**2)
        a3_valid_min = a3_std if valid_at_mpl_std else a3_gap_2mpv
        g0_valid_min = g0_std if valid_at_mpl_std else g0_gap_2mpv
        f0_valid_min = f0_std if valid_at_mpl_std else f0_gap_2mpv
        g0_pos_counterpart = unit_g0_c4 / (x**4)
        trajectory.append(
            {
                "M_PV_over_MPl_std": x,
                "M_th_1_over_MPl_std": m_th,
                "valid_eft_at_MPl_std": valid_at_mpl_std,
                "M_gap_valid_MPl_std": m_gap_valid,
                "a3_fixed_MPl_std_extrapolated": a3_std,
                "a3_valid_at_MPl_std": a3_std if valid_at_mpl_std else None,
                "a3_gap_at_2M_PV": a3_gap_2mpv,
                "a3_valid_domain_M_gap_min": a3_valid_min,
                "g0_fixed_MPl_std_extrapolated": g0_std,
                "g0_valid_at_MPl_std": g0_std if valid_at_mpl_std else None,
                "f0_fixed_MPl_std_extrapolated": f0_std,
                "f0_valid_at_MPl_std": f0_std if valid_at_mpl_std else None,
                "g0_gap_at_2M_PV": g0_gap_2mpv,
                "f0_gap_at_2M_PV": f0_gap_2mpv,
                "g0_valid_domain_M_gap_min": g0_valid_min,
                "f0_valid_domain_M_gap_min": f0_valid_min,
                "g0_positive_norm_counterpart_extrapolated": g0_pos_counterpart,
                "abs_f0_le_abs_g0": abs(f0_valid_min) <= abs(g0_valid_min),
                "mag_inside_std_g0_valid_domain": abs(g0_valid_min) <= bounds["std_max_g0"],
                "mag_inside_pg_gap4_g0_valid_domain": abs(g0_valid_min) <= bounds["pg_gap4_max_g0"],
                "mag_inside_no_j0_g0_valid_domain": abs(g0_valid_min) <= bounds["no_j0_max_g0"],
                "signed_positivity_pass": g0_valid_min >= 0.0,
                "first_ghost_below_elastic_ceil": m_th <= m_el,
                "first_ghost_below_absorptive_ceil": m_th <= m_abs,
            }
        )

    invalid_extrapolated_crossings = {
        name: float((abs(c4_g0_pv) / gmax) ** 0.25)
        for name, gmax in (
            ("std", bounds["std_max_g0"]),
            ("pg_gap4", bounds["pg_gap4_max_g0"]),
            ("no_j0", bounds["no_j0_max_g0"]),
        )
    }
    pos_norm_invalid_extrapolated_crossings = {
        name: float((unit_g0_c4 / gmax) ** 0.25)
        for name, gmax in (
            ("std", bounds["std_max_g0"]),
            ("pg_gap4", bounds["pg_gap4_max_g0"]),
            ("no_j0", bounds["no_j0_max_g0"]),
        )
    }
    max_abs_g0_valid = abs(c4_g0_pv) / (0.5**4)
    max_abs_a3_valid = abs(c2_a3_pv) / (0.5**2)

    return {
        "regulator_label": "Paper II Covariant 6-Ghost Pauli-Villars (M_PV)",
        "pv_order": 5,
        "n_massive_ghost_species": 6,
        "c_r_exact": [str(c) for c in c_rat],
        "c_r_float": [float(c) for c in c_rat],
        "sum_c_r": -1,
        "sum_c_r_over_r2_exact": str(inv_r2_sum),
        "sum_c_r_over_r4_exact": str(inv_r4_sum),
        "sum_c_r_over_r6_exact": str(inv_r6_sum),
        "sum_c_r_over_r2_float": float(inv_r2_sum),
        "sum_c_r_over_r4_float": float(inv_r4_sum),
        "c2_a3_PV": c2_a3_pv,
        "a3_gap_at_2M_PV_constant": 4.0 * c2_a3_pv,
        "c4_g0_PV": c4_g0_pv,
        "c4_f0_PV": c4_f0_pv,
        "c4_g0_positive_norm_unitary": unit_g0_c4,
        "c4_f0_positive_norm_unitary": unit_f0_c4,
        "helicity_ratio_abs_f0_over_abs_g0": abs(c4_f0_pv / c4_g0_pv),
        "valid_fixed_MPl_std_domain_x_min": 0.5,
        "max_abs_g0_on_valid_eft_domain": max_abs_g0_valid,
        "max_abs_a3_on_valid_eft_domain": max_abs_a3_valid,
        "valid_domain_never_crosses_attack1_mag_bounds": max_abs_g0_valid < bounds["no_j0_max_g0"],
        "invalid_above_cut_extrapolation_crossings_M_PV_over_MPl_std": invalid_extrapolated_crossings,
        "invalid_above_cut_pos_norm_crossings_M_PV_over_MPl_std": pos_norm_invalid_extrapolated_crossings,
        "eft_domain_audit_note": (
            "Naive c4_g0_PV / x^4 crossings at x in [0.2115, 0.3344] lie in x < 0.5 where the first ghost "
            "cut 2 M_PV < M_Pl,std invalidates the EFT expansion at M_Pl,std. On the valid domain "
            "M_gap = min(M_Pl,std, 2 M_PV), |g_0^PV| peaks at 1.1102 (at x=0.5) < 5.5492 (no_j0) and never "
            "crosses Attack 1 magnitude bounds. Leading R^3 coupling a_3 ~ c2_a3_PV / x^2 is nonzero at O(1/M_PV^2)."
        ),
        "sub_ceiling_ghost_threshold_M_PV_max": {
            "elastic_0p6016": 0.5 * m_el,
            "absorptive_0p3565": 0.5 * m_abs,
        },
        "wrong_sign_residue_audit": {
            "first_ghost_weight_c1": float(c_rat[0]),
            "first_ghost_threshold_s": "4 M_PV^2",
            "sign_of_g0_all_M_PV": "strictly_negative",
            "sign_of_a3_all_M_PV": "strictly_negative",
            "optical_cut_sign_above_4M_PV_sq": "negative_indefinite_metric_ghost",
            "compatible_with_unitary_bootstrap_island": False,
            "caveat": (
                "Covariant PV regulates QFT loop divergences cleanly on IR observables, "
                "but c_1 = -12/7 < 0 injects wrong-sign optical cuts above s = 4 M_PV^2 "
                "and reverses g_0 < 0, outside 0 <= g_0 and 0 <= Im a_J unitarity."
            ),
        },
        "trajectory": trajectory,
    }


def solve_gamma_su2_inf() -> float:
    """Solve asymptotic SU(2) U_q(sl_2) Barbero-Immirzi parameter from state counting."""
    def fn(gamma: float) -> float:
        total = 0.0
        for two_j in range(1, 140):
            j = 0.5 * two_j
            total += (two_j + 1.0) * math.exp(-2.0 * math.pi * gamma * math.sqrt(j * (j + 1.0)))
        return total - 1.0

    return float(optimize.brentq(fn, 0.05, 1.0, xtol=1e-15))


def solve_hp_correspondence(g_gap: float, alpha_slope: float, c_eff: float, gamma0: float) -> Dict[str, float]:
    """Exact Bridge A Horowitz-Polchinski correspondence point with c_log = -3/2."""
    beta_hat = (2.0 * math.pi / g_gap) * math.sqrt((c_eff / 3.0) * alpha_slope)
    x0 = beta_hat / (4.0 * math.pi)
    c_log = -1.5

    def _f(x: float) -> float:
        area = 16.0 * math.pi * (x * x)
        return (area / 4.0 + c_log * math.log(area)) - beta_hat * x

    x_min = math.sqrt((-4.0 * c_log) / (16.0 * math.pi))
    lo = max(x_min, 0.5 * x0)
    while _f(lo) > 0.0 and lo > x_min * (1.0 + 1e-12):
        lo = max(x_min, lo * 0.9)
    hi = max(2.0 * x0, lo + 2.0)
    while _f(hi) < 0.0:
        hi *= 1.5
    x_p2 = float(optimize.brentq(_f, lo, hi, xtol=1e-13))
    a_p2 = 16.0 * math.pi * (x_p2 * x_p2)
    s_p2 = a_p2 / 4.0 + c_log * math.log(a_p2)
    k_by = s_p2 / (math.pi * gamma0)
    return {
        "M_corr0_MPl_std": x0,
        "M_corr_P2_MPl_std": x_p2,
        "S_corr_P2_nats": s_p2,
        "k_BY_P2": k_by,
        "r_corr_over_ell_s": math.sqrt(c_eff / 6.0),
    }


def smooth_bump_weights(energies: np.ndarray, cap: float, width: float) -> np.ndarray:
    """Wave 7B C^infty monotonic bump ceiling weight W(E) in [0, 1]."""
    e = np.asarray(energies, dtype=np.float64)
    if width <= 0.0:
        return (e <= cap + 1e-12).astype(np.float64)
    t = np.clip((e - (cap - width)) / width, 0.0, 1.0)
    w = np.ones_like(e)
    mid = (t > 0.0) & (t < 1.0)
    tm = t[mid]
    a = np.exp(-1.0 / tm)
    b = np.exp(-1.0 / (1.0 - tm))
    w[mid] = b / (a + b)
    w[t >= 1.0] = 0.0
    return w


def build_regulator_b_bridge_a_smooth(targets: Dict[str, Any]) -> Dict[str, Any]:
    """Regulator (B): Paper II Brown-York cavity + U_q(sl_2)_k + Wave 7B C^inf ramp."""
    gamma0 = solve_gamma_su2_inf()
    # Bridge A baseline vs128 VS-crossing: g_gap = 0.19487 M_Pl,std, alpha_slope = 2.0, vs_g0 = 2.4041138
    g_vs = 0.19487
    alpha_vs = 2.0
    g0_vs = targets["moonshot1_uv_ceilings"]["virasoro_shapiro_g0"]
    g_abs = targets["moonshot1_uv_ceilings"]["r12_absorptive_rho1_MPl_std"]
    g_el = targets["moonshot1_uv_ceilings"]["vs128_zero_greyzone_elastic_MPl_std_ref"]

    # Wave 7B Nariai smooth ceiling parameters: E_Nariai = 16*pi, Delta >= 12
    e_nariai = 16.0 * math.pi
    ramp_deltas = [0.0, 12.0, 16.0, 24.0]
    energies_uniform = np.linspace(0.0, e_nariai, 2001)
    ramp_summaries = []
    for delta in ramp_deltas:
        w = smooth_bump_weights(energies_uniform, e_nariai, delta)
        avg_weight = float(np.trapezoid(w, energies_uniform) / e_nariai)
        effective_ceiling_ratio = 1.0 - delta / (2.0 * e_nariai)
        ramp_summaries.append(
            {
                "Delta": delta,
                "ramp_fraction_Delta_over_E_Nariai": delta / e_nariai,
                "effective_mean_cutoff_factor": effective_ceiling_ratio,
                "mean_W_over_0_to_E_Nariai": avg_weight,
            }
        )

    c_eff_grid = [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0]
    sweep_vs_cross = []
    for c_eff in c_eff_grid:
        pt = solve_hp_correspondence(g_vs, alpha_vs, c_eff, gamma0)
        m_p2 = pt["M_corr_P2_MPl_std"]
        sweep_vs_cross.append(
            {
                "c_eff": c_eff,
                "M_corr_P2_MPl_std": m_p2,
                "M_corr_P2_with_Delta12_ramp": m_p2 * (1.0 - 12.0 / (2.0 * e_nariai)),
                "M_corr_P2_with_Delta16_ramp": m_p2 * (1.0 - 16.0 / (2.0 * e_nariai)),
                "k_BY_P2": pt["k_BY_P2"],
                "S_corr_P2_nats": pt["S_corr_P2_nats"],
                "g0_benchmark": g0_vs,
                "f0_benchmark": 0.0,
                "a3_benchmark": 0.0,
            }
        )

    coupling_points = []
    for label, g_gap, alpha_val, g0_val in (
        ("vs128_VS_cross", g_vs, alpha_vs, g0_vs),
        ("r12_absorptive_ceil_alphaVS", g_abs, alpha_vs, g0_vs),
        ("vs128_elastic_ceil_alphaVS", g_el, alpha_vs, g0_vs),
        ("r12_elastic_forced_GN0p3626", math.sqrt(0.3626452818514514), 17.33, 18.97052175741472),
    ):
        pt = solve_hp_correspondence(g_gap, alpha_val, 12.0, gamma0)
        bounds = targets["attack1_r12_bounds"]
        coupling_points.append(
            {
                "label": label,
                "M_gap_MPl_std": g_gap,
                "alpha_slope": alpha_val,
                "c_eff": 12.0,
                "M_corr_P2_MPl_std": pt["M_corr_P2_MPl_std"],
                "k_BY_P2": pt["k_BY_P2"],
                "g0_eft": g0_val,
                "f0_eft": 0.0,
                "a3_eft": 0.0,
                "g0_inside_no_j0": 0.0 <= g0_val <= bounds["no_j0_max_g0"],
                "g0_inside_std": 0.0 <= g0_val <= bounds["std_max_g0"],
                "M_gap_sub_elastic_ceil": g_gap <= g_el + 1e-9,
                "M_corr_exceeds_MPl_std": pt["M_corr_P2_MPl_std"] > 1.0,
            }
        )

    return {
        "regulator_label": "Paper II Brown-York Cavity + U_q(sl_2)_k + Wave 7B C^inf Smooth Ceiling",
        "gamma_SU2_inf": gamma0,
        "c_log": -1.5,
        "E_Nariai": e_nariai,
        "wave7b_and_bridgeA_published_bench": {
            "j_max_8_comm_frobenius_sharp": 219.27,
            "j_max_8_comm_frobenius_Delta12": 168.63,
            "j_max_8_comm_frobenius_Delta16": 154.75,
            "j_max_10_comm_frobenius_sharp": 302.01,
            "j_max_10_comm_frobenius_Delta16": 186.54,
            "j_max_10_comm_frobenius_Delta24": 139.76,
            "k_clock_28_Delta16_trace_survival": 0.99536,
            "j_max_8_Delta12_16_source_report": str(BRIDGEA_REPORT_PATH.relative_to(REPO_ROOT)),
            "j_max_10_and_k_clock_source_report": str(WAVE7_REPORT_PATH.relative_to(REPO_ROOT)),
        },
        "smooth_ramp_factors": ramp_summaries,
        "c_eff_band_min_MPl_std": sweep_vs_cross[0]["M_corr_P2_MPl_std"],
        "c_eff_band_max_MPl_std": sweep_vs_cross[-1]["M_corr_P2_MPl_std"],
        "c_eff_sweep_at_vs128_VS_cross": sweep_vs_cross,
        "coupling_reference_points": coupling_points,
        "scale_separation_interpretation": (
            "Bridge A places M_corr^P2 = 7.3852 M_Pl,std (c_eff=12, k_BY=782.23) strictly above M_Pl,std "
            "as the macroscopic black-hole / excited string correspondence scale, while the imported benchmark "
            "input M_gap = 0.19487 M_Pl,std (Type II VS crossing on vs128; couplings g0=2*zeta(3) imported "
            "rather than derived from BY+U_q(sl_2)) sits cleanly inside Attack 1 (g0 = 2.4041 <= 5.5492) "
            "and Moonshot 1's absorptive UV ceiling (<= 0.3565 M_Pl,std). Wave 7B's smooth C^inf ramp "
            "(Delta >= 12) shifts the cavity boundary cutoff downward by (1 - Delta/(2 E_Nariai)) in [0.761, 0.881] "
            "and preserves 99.54% trace capacity without changing g0 or collapsing M_corr^P2 below M_Pl,std."
        ),
    }


def _vs_spin_deficit_above(levels: List[Dict[str, Any]], j_cap: int) -> Dict[str, float]:
    """Compute missing Virasoro-Shapiro spectral weight fraction for J > j_cap."""
    total = 0.0
    above = 0.0
    for lvl in levels:
        for ch_name in ("ch_0p", "ch_4p"):
            for entry in lvl[ch_name]:
                w = float(entry["weight"])
                total += w
                if int(entry["J"]) > j_cap:
                    above += w
    return {
        "total_weight": total,
        "above_j_cap_weight": above,
        "deficit_fraction": above / total if total > 0 else 0.0,
    }


def build_regulator_c_fuzzy(targets: Dict[str, Any]) -> Dict[str, Any]:
    """Regulator (C): Paper I finite-state null-cone / fuzzy-sphere truncation N."""
    p1_audit = json.loads(PAPER1_AUDIT_PATH.read_text(encoding="utf-8"))
    npz = np.load(MOONSHOT1_DIR / "exp2_minimal_greyzone_spectra.npz")

    # Saturated rank-cap scale from fuzzy_scaling_resolution.py:
    #   s_min = ln 3, N_sat = sqrt(pi / s_min) * (R / l_P) => R / l_P = sqrt(s_min / pi) * N
    #   theta_patch = 2 sqrt(s_min / pi) * R * l_P = 2 * (s_min / pi) * N * l_P^2
    #   E_max(N) / M_Pl,std = eps_tol^(1/4) / sqrt(2 * (s_min / pi) * N), eps_tol = 0.01
    s_min = math.log(3.0)
    eps_tol = 0.01
    coeff_e_max = (eps_tol**0.25) / math.sqrt(2.0 * s_min / math.pi)

    vs_levels = targets["moonshot1_uv_ceilings"]["virasoro_shapiro_levels"]
    m_abs = targets["moonshot1_uv_ceilings"]["r12_absorptive_rho1_MPl_std"]
    m_el = targets["moonshot1_uv_ceilings"]["vs128_zero_greyzone_elastic_MPl_std_ref"]

    # Extract two representative Moonshot 1 R=8 extremal greyzone spectra (G_N = 0.10, 0.35),
    # filtering strictly to the greyzone region (~bh_mask) and weighting by cell_w = (2J+1) ds / s^2.
    spec_data = {}
    for gn_tag in ("GN0.10", "GN0.35"):
        prefix = f"a2_R8_ir_rs_plus_uv_r0.84_{gn_tag}"
        bh_mask = npz[f"{prefix}__bh_mask"].astype(bool)
        grey_mask = ~bh_mask
        cell_w = npz[f"{prefix}__cell_w"][grey_mask]
        j_grey = npz[f"{prefix}__j_eff"][grey_mask]
        r_l1_grey = npz[f"{prefix}__rho_l1"][grey_mask]
        r_g0_grey = npz[f"{prefix}__rho_g0max"][grey_mask]
        spec_data[gn_tag] = (
            j_grey,
            cell_w * r_l1_grey,
            cell_w * r_g0_grey,
            r_l1_grey,
        )

    n_grid = [2, 4, 6, 8, 10, 12, 13, 16, 17, 20, 24, 25, 32, 48, 64, 128]
    trajectory = []
    for n_val in n_grid:
        j_max = n_val - 1
        j_assoc = (n_val - 1) // 3
        r_over_lp = math.sqrt(s_min / math.pi) * n_val
        e_max_std = coeff_e_max / math.sqrt(n_val)
        deficits_npz = {}
        for gn_tag, (j_grey, w_l1, w_g0, r_l1_raw) in spec_data.items():
            mask = j_grey > j_max
            deficits_npz[f"{gn_tag}_grey_weighted_l1_deficit"] = float(w_l1[mask].sum() / w_l1.sum())
            deficits_npz[f"{gn_tag}_grey_weighted_g0_deficit"] = float(w_g0[mask].sum() / w_g0.sum())
            deficits_npz[f"{gn_tag}_grey_unweighted_l1_deficit"] = float(r_l1_raw[mask].sum() / r_l1_raw.sum())
        vs_def = _vs_spin_deficit_above(vs_levels, j_max)
        trajectory.append(
            {
                "N_fuzzy": n_val,
                "J_max_kinematic": j_max,
                "J_max_gaunt_associative": j_assoc,
                "saturated_R_over_lP": r_over_lp,
                "E_max_saturated_MPl_std": e_max_std,
                "passes_moonshot1_universal_J12_floor": j_max >= 13,
                "passes_moonshot1_R12_J16_floor": j_max >= 17,
                "saturated_E_below_absorptive_ceil": e_max_std <= m_abs,
                "saturated_E_below_elastic_ceil": e_max_std <= m_el,
                "vs_spectral_deficit_above_J_max": vs_def["deficit_fraction"],
                **deficits_npz,
                # Under Paper I's U(1) eq. (A.1) S_FSG defect, tree cubic gravity vanishes (M_3 = 0):
                "paper1_SFG_g0_grav_pole_deficit": 1.0,
                "paper1_SFG_a3": 0.0,
            }
        )

    return {
        "regulator_label": "Paper I Finite-State Null-Cone / Fuzzy-Resolution Truncation (N)",
        "s_min": s_min,
        "eps_tol": eps_tol,
        "E_max_saturated_prefactor_MPl_std": coeff_e_max,
        "moonshot1_npz_diagnostics_scope": {
            "npz_radius_R": 8,
            "greyzone_filter": "~bh_mask",
            "weight_measure": "cell_w * rho",
            "GN0.10_greyzone_max_j_eff": float(spec_data["GN0.10"][0].max()),
            "GN0.35_greyzone_max_j_eff": float(spec_data["GN0.35"][0].max()),
            "note": (
                "Extremal spectra in exp2_minimal_greyzone_spectra.npz are R=8 greyzone (~bh_mask) solutions "
                "with max j_eff = 19.9935; R=12 hard-spin Farkas exclusions (J_max <= 16) come separately "
                "from heavy_r12_modal.json and lp96/exp1."
            ),
        },
        "moonshot1_N_thresholds": {
            "universal_Jmax_gt_12_requires_N_ge": 14,
            "r12_and_lp96_Jmax_gt_16_requires_N_ge": 18,
            "moonshot1_r12_feasible_J24_corresponds_to_N_ge": 25,
            "paper1_S_FSG_action_tree_M3_deficit": "100% (M_3 = M_5 = 0 by exact U(1) symmetry)",
        },
        "paper1_audit_defects_summary": {
            "paper1_commit": p1_audit["paper1_commit"],
            "u1_invariance_residual": p1_audit["defect1_u1_symmetry"]["u1_invariance_residual"],
            "odd_point_Z3_derivative": p1_audit["defect1_u1_symmetry"]["odd_point_Z3_derivative"],
            "paper1_A1_flat_radial_phase_speeds": p1_audit["defect3_kinetic_factors_and_lightcone"]["paper1_A1_flat_radial_phase_speeds"],
            "expected_GR_radial_phase_speeds": p1_audit["defect3_kinetic_factors_and_lightcone"]["expected_GR_radial_phase_speeds"],
            "omitted_sl2_quartic_term": p1_audit["defect4_sl2_sigma_model_quartic"]["complex_Z_form_quartic"],
            "schwarzschild_potential_mismatch": p1_audit["defect5_schwarzschild_second_variation"]["potential_mismatch_V_A1_fixed_minus_V_RW"],
        },
        "trajectory": trajectory,
    }


def main() -> None:
    targets = load_bootstrap_targets()
    reg_a = build_regulator_a_pv(targets)
    reg_b = build_regulator_b_bridge_a_smooth(targets)
    reg_c = build_regulator_c_fuzzy(targets)

    payload = {
        "meta": {
            "description": "Prong 1 trajectories of three distinct QG regulators onto Paper IV R=12 Attack 1 + Moonshot 1",
            "distinct_regulators_kept_separate": True,
        },
        "bootstrap_targets": targets,
        "regulator_A_covariant_6ghost_PV": reg_a,
        "regulator_B_brown_york_uq_smooth": reg_b,
        "regulator_C_paper1_fuzzy_N": reg_c,
    }
    out_path = OUT_DIR / "prong1_regulator_bootstrap_results.json"
    _write_json_strict(out_path, payload)
    print(f"Wrote {out_path}")
    print(
        f"  [Reg A PV] c2_a3={reg_a['c2_a3_PV']:.6e}, c4_g0={reg_a['c4_g0_PV']:.8f}, "
        f"c4_f0={reg_a['c4_f0_PV']:.8e}, valid_max|g0|={reg_a['max_abs_g0_on_valid_eft_domain']:.4f}"
    )
    print(
        f"  [Reg B BY+Uq+W7B] gamma0={reg_b['gamma_SU2_inf']:.10f}, "
        f"M_corr^P2 band (c_eff=1..12) = [{reg_b['c_eff_band_min_MPl_std']:.4f}, {reg_b['c_eff_band_max_MPl_std']:.4f}] M_Pl,std"
    )
    row13 = next(r for r in reg_c["trajectory"] if r["N_fuzzy"] == 13)
    row25 = next(r for r in reg_c["trajectory"] if r["N_fuzzy"] == 25)
    print(
        f"  [Reg C Fuzzy N] N=13 (J=12) GN0.35 weighted grey l1 deficit={row13['GN0.35_grey_weighted_l1_deficit']:.4f}, "
        f"VS deficit={row13['vs_spectral_deficit_above_J_max']:.6f}; N=25 (J=24) E_max={row25['E_max_saturated_MPl_std']:.4f}"
    )


if __name__ == "__main__":
    main()
