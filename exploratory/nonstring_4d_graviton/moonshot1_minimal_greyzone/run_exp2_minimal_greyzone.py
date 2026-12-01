#!/usr/bin/env python3
"""Experiment 2: Minimum Greyzone Spectral Weight & 2D (s, J) Support Localization.

Minimizes total greyzone spectral weight sum_grey w(s, J) * rho_J(s) across:
  - Four weightings: natural L1 ((2J+1) ds/s^2), unweighted (ds/s^2), spin-weighted ((J+1)*w_L1), high-energy weighted
  - Framework A (Attack 2): ir_rs_plus_uv & ir_full_plus_uv (R=8, 10 LP + R=8 2x2 PSD SDP)
  - Framework B (Attack 4): LP32 vs SOCP32 apples-to-apples parity, LP48, LP64 (Jmax=96 in Modal heavy sweep)

Extracts full 2D (s, J) extremal minimal-greyzone spectra and compares spin distribution,
mass localization, Regge envelope containment, and (g0, a3, g4) EFT footprint directly
against exact Type II Virasoro-Shapiro partial waves and open/closed string envelopes.
"""

from __future__ import annotations

import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any, Dict, List, Tuple

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_jacobi, eval_legendre

import common_moonshot1 as cm
import solvers_moonshot1 as sm

G0_VS = 2.4041138063191885  # 2 * zeta(3)


def compute_virasoro_shapiro_pw_spectrum(n_max: int = 20) -> Dict[str, Any]:
    """Exact Type II Virasoro-Shapiro partial-wave decomposition in 0+ (P_J) and 4+ (d^J_{4,4}) channels.

    At pole s = n (M_gap = 1), R_n(t) = 1/(n!)^2 * prod_{k=1}^{n-1} (t + k)^2 with t = -n/2 * (1 - x).
    In 0+ channel: s^4 f(s,t) residue ~ n^3 R_n(t) = sum_{J=0,2..2n-2} (2J+1) c_{n,J}^{0+} P_J(x).
    In 4+ channel: u^4 f(s,t) residue ~ (n/2)^4 (1+x)^4 * R_n(t) / n, projected onto P_{J-4}^{(0,8)}(x) for J=4..2n+2.
    """
    xq, wq = leggauss(2 * n_max + 20)
    levels = []
    tot_w = 0.0
    j_sum = 0.0
    for n in range(1, n_max + 1):
        t = -0.5 * n * (1.0 - xq)
        rn = np.ones_like(xq)
        for k in range(1, n):
            rn = rn * ((t + k) / k) ** 2
        rn = rn / (float(n) ** 2)  # 1/(n!)^2 * prod_{k=1}^{n-1}(t+k)^2
        # Normalize level residue by n^2 (s^2 denominator in dispersion measure)
        c0_list = []
        for J in range(0, 2 * n - 1, 2):
            pj = eval_legendre(J, xq)
            coeff = 0.5 * float(np.sum(wq * rn * pj))
            if coeff > 1e-14:
                c0_list.append({"J": J, "weight": (2 * J + 1) * coeff / (n * n)})
        c4_list = []
        w_jac = ((1.0 + xq) ** 8)
        for J in range(4, 2 * n + 3):
            p08 = eval_jacobi(J - 4, 0, 8, xq)
            # Orthogonal norm of P_k^{(0,8)} with weight (1+x)^8 on [-1, 1] is 2^9 / (2k + 9) = 512 / (2J + 1)
            norm_sq = 512.0 / (2.0 * J + 1.0)
            coeff4 = float(np.sum(wq * w_jac * rn * p08)) / norm_sq
            if coeff4 > 1e-14:
                c4_list.append({"J": J, "weight": (2 * J + 1) * coeff4 / (n * n)})
        for item in c0_list + c4_list:
            tot_w += item["weight"]
            j_sum += item["J"] * item["weight"]
        levels.append({"n": n, "s": float(n), "j_max_0p": 2 * n - 2, "j_max_4p": 2 * n + 2, "ch_0p": c0_list, "ch_4p": c4_list})
    return {
        "g0_vs": G0_VS,
        "a3_vs": 0.0,
        "leading_slope": 2.0,
        "leading_j0": 2.0,
        "mean_J_weighted": j_sum / max(tot_w, 1e-30),
        "levels": levels,
    }


def _weighted_quantile(vals: np.ndarray, weights: np.ndarray, q: float) -> float:
    mask = weights > 0.0
    if not np.any(mask):
        return float("nan")
    v = vals[mask]
    w = weights[mask]
    ord_i = np.argsort(v)
    v = v[ord_i]
    w = w[ord_i]
    cdf = np.cumsum(w) / float(np.sum(w))
    idx = int(np.searchsorted(cdf, q))
    return float(v[min(idx, len(v) - 1)])


def analyze_attack2_spectrum(
    sys_uv: Any,
    geom: Dict[str, np.ndarray],
    bm: Dict[str, Any],
    rho: np.ndarray,
    gn: float,
) -> Dict[str, Any]:
    """Compute detailed localization, spin, Regge-containment, and reflectivity metrics for Attack 2."""
    grey = bm["grey_mask"]
    bh = bm["bh_mask"]
    cw = np.asarray(sys_uv.db_or_dJ_weight, dtype=np.float64)
    w_all = cw * rho
    w_grey = np.where(grey, w_all, 0.0)
    w_bh = np.where(bh, w_all, 0.0)
    tot_grey = float(np.sum(w_grey))
    tot_bh = float(np.sum(w_bh))

    s = sys_uv.s_arr
    m = np.sqrt(s)
    j = geom["j_eff"]
    ch = geom["ch_code"]

    act = grey & (rho > 1e-3)
    act_strong = grey & (rho > 5e-2)
    denom = max(tot_grey, 1e-30)

    # Regge containment fractions (fraction of greyzone spectral weight inside each envelope)
    in_vs = grey & (j <= 2.0 * s + 2.0 + 1e-9)
    in_open = grey & (j <= 1.0 * s + 2.0 + 1e-9)
    in_sqrt = grey & (j <= 2.0 * np.sqrt(s) + 2.0 + 1e-9)
    in_j4 = grey & (j <= 4.0 + 1e-9)
    in_j8 = grey & (j <= 8.0 + 1e-9)

    sat_top = grey & (rho > 1.9)
    broad = grey & (rho >= 0.1) & (rho <= 1.9)

    ch_names = {0: "0+", 1: "0-", 2: "4+", 3: "4-"}
    ch_fracs = {nm: float(np.sum(w_grey[ch == code]) / denom) for code, nm in ch_names.items()}

    # Empirical upper Regge slope on active strong greyzone bins with s >= 1.5
    slope_mask = act_strong & (s >= 1.5)
    emp_slope_max = float(np.max((j[slope_mask] - 2.0) / s[slope_mask])) if np.any(slope_mask) else 0.0
    emp_j_over_s_mean = float(np.sum(w_grey * (j / s)) / denom)

    # Per-spin weight distribution for discrete low spins
    j_dist = {
        "J_le_2": float(np.sum(w_grey[j <= 2.5]) / denom),
        "J_2_to_6": float(np.sum(w_grey[(j > 2.5) & (j <= 6.5)]) / denom),
        "J_6_to_12": float(np.sum(w_grey[(j > 6.5) & (j <= 12.5)]) / denom),
        "J_gt_12": float(np.sum(w_grey[j > 12.5]) / denom),
    }

    return {
        "W_grey_l1": tot_grey,
        "W_bh_l1": tot_bh,
        "grey_share_of_total": tot_grey / max(tot_grey + tot_bh, 1e-30),
        "W_grey_unweighted": float(np.sum(np.where(grey, (cw / np.maximum(2.0 * j + 1.0, 1.0)) * rho, 0.0))),
        "W_grey_spin": float(np.sum(w_grey * (j + 1.0))),
        "W_grey_highE": float(np.sum(w_grey * m)),
        "n_grey_active": int(np.sum(act)),
        "m_min_active": float(np.min(m[act])) if np.any(act) else float("nan"),
        "m_median": _weighted_quantile(m, w_grey, 0.50),
        "m_p90": _weighted_quantile(m, w_grey, 0.90),
        "m_p95": _weighted_quantile(m, w_grey, 0.95),
        "J_mean": float(np.sum(w_grey * j) / denom),
        "J_median": _weighted_quantile(j, w_grey, 0.50),
        "J_p90": _weighted_quantile(j, w_grey, 0.90),
        "J_p95": _weighted_quantile(j, w_grey, 0.95),
        "J_max_active": float(np.max(j[act_strong])) if np.any(act_strong) else 0.0,
        "frac_inside_VS_2s_p2": float(np.sum(w_grey[in_vs]) / denom),
        "frac_inside_open_s_p2": float(np.sum(w_grey[in_open]) / denom),
        "frac_inside_sqrt_2sqrts_p2": float(np.sum(w_grey[in_sqrt]) / denom),
        "frac_J_le_4": float(np.sum(w_grey[in_j4]) / denom),
        "frac_J_le_8": float(np.sum(w_grey[in_j8]) / denom),
        "emp_slope_max_s_ge_1.5": emp_slope_max,
        "emp_J_over_s_mean": emp_j_over_s_mean,
        "frac_weight_saturated_rho_gt_1.9": float(np.sum(w_grey[sat_top]) / denom),
        "frac_weight_broad_0.1_1.9": float(np.sum(w_grey[broad]) / denom),
        "channel_fracs": ch_fracs,
        "spin_buckets": j_dist,
    }


def _a2_min_grey_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    c2 = ups["c2"]
    R = int(task["R"])
    gn = float(task["G_N"])
    eik_model = task["eik_model"]
    r_min = float(task["r_min"])
    use_sdp = bool(task.get("use_sdp", False))
    save_spec = bool(task.get("save_spec", False))

    basis = c2.build_smearing_basis(R=R, p_ir=0.01, p_max=0.85)
    sys_uv, eik, vr1, vr2, geom = sm.build_attack2_system(
        ups, basis, G_N=gn, r_min=r_min, b_min=2.0, j_eik_min=20,
        eik_model=eik_model, s_grid_max=320.0, n_s_main=70 if R >= 10 else 65,
        n_s_tail=15, j_disc_cap=70 if R >= 10 else 64, b_bins_per_s=18 if R >= 10 else 16,
    )
    bm = sm.build_attack2_bounds_and_masks(sys_uv, geom, gn, beta=0.84, c_BH=0.5, e_min_over_m_new=1.0)

    by_weight: Dict[str, Any] = {}
    saved_arrays: Dict[str, np.ndarray] = {}

    # Also compute g0_max & g0_min reference bounds at this point
    r_gmax = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_max", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])
    if not r_gmax["feasible"]:
        fk = {k: v for k, v in (r_gmax.get("farkas") or {}).items() if k != "y_orig"}
        return {**task, "M_over_MPl_std": math.sqrt(gn), "feasible": False, "farkas": fk}
    r_gmin = sm.solve_attack2_lp_general(ups, sys_uv, vr1, obj_kind="g0_min", rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"])

    weights_to_run = task.get("weights", ["l1", "unweighted", "spin", "highE"])
    for wk in weights_to_run:
        c_rho = sm.build_attack2_grey_weights(sys_uv, geom, bm["grey_mask"], weight_kind=wk)
        if use_sdp:
            res = sm.solve_attack2_sdp_general(
                ups, sys_uv, vr2, obj_kind="min_weighted_rho", c_rho=c_rho,
                rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"], bh_mask=bm["bh_mask"],
            )
        else:
            res = sm.solve_attack2_lp_general(
                ups, sys_uv, vr1, obj_kind="min_weighted_rho", c_rho=c_rho,
                rho_lo=bm["rho_lo"], rho_hi=bm["rho_hi"],
            )
        if not res["feasible"]:
            by_weight[wk] = {"feasible": False}
            continue
        assert res["rel_dual_gap"] <= 1e-6, f"Gap too high on {task} {wk}: {res['rel_dual_gap']}"
        spec_diag = analyze_attack2_spectrum(sys_uv, geom, bm, res["rho"], gn)
        by_weight[wk] = {
            "feasible": True,
            "obj_val": float(res["primal_val"]),
            "rel_dual_gap": float(res["rel_dual_gap"]),
            "rel_eq_res": float(res["rel_eq_res"]),
            "g0": float(res["g0_val"]),
            "a3sq": float(res["a3sq_val"]),
            "a3_abs": math.sqrt(max(0.0, float(res["a3sq_val"]))),
            "a3_lin": float(res["a3_val"]) if "a3_val" in res else None,
            "worst_psd_eig": float(res["worst_psd_eig"]) if "worst_psd_eig" in res else None,
            "spectrum": spec_diag,
        }
        if save_spec and wk in ("l1", "spin", "highE"):
            saved_arrays[f"rho_{wk}"] = res["rho"].astype(np.float64)

    if save_spec:
        saved_arrays["s_arr"] = sys_uv.s_arr.astype(np.float64)
        saved_arrays["j_eff"] = geom["j_eff"].astype(np.float64)
        saved_arrays["b_arr"] = sys_uv.b_arr.astype(np.float64)
        saved_arrays["bh_mask"] = bm["bh_mask"].astype(np.bool_)
        saved_arrays["ch_code"] = geom["ch_code"].astype(np.int8)
        saved_arrays["cell_w"] = sys_uv.db_or_dJ_weight.astype(np.float64)
        saved_arrays["rho_g0max"] = r_gmax["rho"].astype(np.float64)

    return {
        **task,
        "M_over_MPl_std": math.sqrt(gn),
        "M_over_MPl_red": math.sqrt(8.0 * math.pi * gn),
        "feasible": True,
        "g0_max_ref": float(r_gmax["g0_val"]),
        "g0_min_ref": float(r_gmin["g0_val"]) if r_gmin["feasible"] else None,
        "n_bh_bins": bm["n_bh_bins"],
        "n_grey_bins": bm["n_grey_total"],
        "by_weight": by_weight,
        "_saved_arrays": saved_arrays if save_spec else None,
    }


def analyze_attack4_spectrum(
    g4: Any,
    sys_obj: Any,
    x: np.ndarray,
    k2: float,
    beta: float = 0.84,
) -> Tuple[Dict[str, Any], Dict[str, np.ndarray]]:
    """Compute localization, spin, Regge-containment, and reflectivity metrics on Attack 4 2D grids."""
    grids = g4.extract_spectral_grids(sys_obj, x)
    mus = grids["mus"]
    dmu = sys_obj.dmu
    j_pp = grids["j_pp"]
    j_pm = grids["j_pm"]
    rpp = grids["rho_pp"]
    rpm = grids["rho_pm"]
    rs_mu = (float(k2) / (4.0 * math.pi)) * np.sqrt(mus)

    # Vectorized masks and weights (channel multiplicity: 2 for pp, 1 for pm)
    b_pp = 2.0 * (j_pp[:, None] + 0.5) / np.sqrt(mus[None, :])
    bh_pp = np.isfinite(rpp) & (b_pp <= beta * rs_mu[None, :] + 1e-12)
    grey_pp = np.isfinite(rpp) & (~bh_pp)
    w_pp_cell = 2.0 * (2.0 * j_pp[:, None] + 1.0) * (dmu / (mus * mus))[None, :]

    b_pm = 2.0 * (j_pm[:, None] + 0.5) / np.sqrt(mus[None, :])
    bh_pm = np.isfinite(rpm) & (b_pm <= beta * rs_mu[None, :] + 1e-12)
    grey_pm = np.isfinite(rpm) & (~bh_pm)
    w_pm_cell = 1.0 * (2.0 * j_pm[:, None] + 1.0) * (dmu / (mus * mus))[None, :]

    w_grey_pp = np.where(grey_pp, w_pp_cell * np.nan_to_num(rpp, nan=0.0), 0.0)
    w_grey_pm = np.where(grey_pm, w_pm_cell * np.nan_to_num(rpm, nan=0.0), 0.0)
    w_bh_tot = float(
        np.sum(np.where(bh_pp, w_pp_cell * np.nan_to_num(rpp, nan=0.0), 0.0))
        + np.sum(np.where(bh_pm, w_pm_cell * np.nan_to_num(rpm, nan=0.0), 0.0))
    )
    tot_grey = float(np.sum(w_grey_pp) + np.sum(w_grey_pm))
    denom = max(tot_grey, 1e-30)

    # Flatten combined greyzone arrays for exact quantiles & Regge checks
    s_all = np.concatenate([np.broadcast_to(mus[None, :], rpp.shape).ravel(), np.broadcast_to(mus[None, :], rpm.shape).ravel()])
    j_all = np.concatenate([np.broadcast_to(j_pp[:, None], rpp.shape).ravel(), np.broadcast_to(j_pm[:, None], rpm.shape).ravel()])
    r_all = np.concatenate([np.nan_to_num(rpp, nan=0.0).ravel(), np.nan_to_num(rpm, nan=0.0).ravel()])
    g_all = np.concatenate([grey_pp.ravel(), grey_pm.ravel()])
    w_all = np.concatenate([w_grey_pp.ravel(), w_grey_pm.ravel()])
    m_all = np.sqrt(s_all)

    act = g_all & (r_all > 1e-3)
    act_strong = g_all & (r_all > 5e-2)
    in_vs = g_all & (j_all <= 2.0 * s_all + 2.0 + 1e-9)
    in_open = g_all & (j_all <= 1.0 * s_all + 2.0 + 1e-9)
    in_sqrt = g_all & (j_all <= 2.0 * np.sqrt(s_all) + 2.0 + 1e-9)
    in_j4 = g_all & (j_all <= 4.0 + 1e-9)
    in_j8 = g_all & (j_all <= 8.0 + 1e-9)

    sat_top = g_all & (r_all > 1.9)
    broad = g_all & (r_all >= 0.1) & (r_all <= 1.9)
    slope_mask = act_strong & (s_all >= 1.5)
    emp_slope_max = float(np.max((j_all[slope_mask] - 2.0) / s_all[slope_mask])) if np.any(slope_mask) else 0.0

    diag = {
        "W_grey_l1": tot_grey,
        "W_bh_l1": w_bh_tot,
        "grey_share_of_total": tot_grey / max(tot_grey + w_bh_tot, 1e-30),
        "pp_share_of_grey": float(np.sum(w_grey_pp) / denom),
        "pm_share_of_grey": float(np.sum(w_grey_pm) / denom),
        "n_grey_active": int(np.sum(act)),
        "m_min_active": float(np.min(m_all[act])) if np.any(act) else float("nan"),
        "m_median": _weighted_quantile(m_all, w_all, 0.50),
        "m_p90": _weighted_quantile(m_all, w_all, 0.90),
        "m_p95": _weighted_quantile(m_all, w_all, 0.95),
        "J_mean": float(np.sum(w_all * j_all) / denom),
        "J_median": _weighted_quantile(j_all, w_all, 0.50),
        "J_p90": _weighted_quantile(j_all, w_all, 0.90),
        "J_p95": _weighted_quantile(j_all, w_all, 0.95),
        "J_max_active": float(np.max(j_all[act_strong])) if np.any(act_strong) else 0.0,
        "frac_inside_VS_2s_p2": float(np.sum(w_all[in_vs]) / denom),
        "frac_inside_open_s_p2": float(np.sum(w_all[in_open]) / denom),
        "frac_inside_sqrt_2sqrts_p2": float(np.sum(w_all[in_sqrt]) / denom),
        "frac_J_le_4": float(np.sum(w_all[in_j4]) / denom),
        "frac_J_le_8": float(np.sum(w_all[in_j8]) / denom),
        "emp_slope_max_s_ge_1.5": emp_slope_max,
        "frac_weight_saturated_rho_gt_1.9": float(np.sum(w_all[sat_top]) / denom),
        "frac_weight_broad_0.1_1.9": float(np.sum(w_all[broad]) / denom),
    }
    grid_pack = {
        "mus": mus,
        "j_pp": j_pp,
        "j_pm": j_pm,
        "rho_pp": rpp,
        "rho_pm": rpm,
        "bh_pp": bh_pp,
        "bh_pm": bh_pm,
    }
    return diag, grid_pack


def _a4_min_grey_worker(task: Dict[str, Any]) -> Dict[str, Any]:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    ups = cm.load_upstream_modules()
    g4 = ups["g4"]
    cfg_key = task["cfg_key"]

    if cfg_key == "lp32_match":
        cfg = g4.SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    elif cfg_key == "socp32":
        cfg = g4.SamplingConfig(
            Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0,
            rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
            mode="coupled_socp", nonproj=True,
        )
    elif cfg_key == "lp48":
        cfg = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    elif cfg_key == "lp64":
        cfg = g4.SamplingConfig(Jmax=64, Na_low=20, Na_mid=8, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    else:
        raise ValueError(f"Unknown cfg_key={cfg_key}")

    sys_obj = g4.build_4d_system(cfg)
    use_socp = cfg_key.startswith("socp")
    rows = []
    saved_grids: Dict[str, Any] = {}

    for k2 in task["k2_list"]:
        row_obj: Dict[str, Any] = {
            "cfg_key": cfg_key,
            "k2": float(k2),
            "M_over_MPl_red": math.sqrt(k2),
            "M_over_MPl_std": math.sqrt(k2 / (8.0 * math.pi)),
            "by_weight": {},
        }
        # Reference g4_max and g4_min
        if use_socp:
            rg4 = sm.solve_attack4_socp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5)
        else:
            rg4 = sm.solve_attack4_lp_general(sys_obj, "g4_max", k2, beta=0.84, c_BH=0.5)
        if not rg4["feasible"]:
            row_obj["feasible"] = False
            row_obj["farkas"] = rg4.get("farkas")
            rows.append(row_obj)
            continue
        row_obj["feasible"] = True
        row_obj["g4_max_ref"] = float(rg4["eft"]["g4"])
        row_obj["g0_equiv_max_ref"] = float(rg4["eft"]["g4"] / k2)

        for obj in task["objectives"]:
            if use_socp:
                r = sm.solve_attack4_socp_general(sys_obj, obj, k2, beta=0.84, c_BH=0.5)
            else:
                r = sm.solve_attack4_lp_general(sys_obj, obj, k2, beta=0.84, c_BH=0.5)
            if not r["feasible"]:
                row_obj["by_weight"][obj] = {"feasible": False}
                continue
            diag, gpack = analyze_attack4_spectrum(g4, sys_obj, r["x"], k2, beta=0.84)
            row_obj["by_weight"][obj] = {
                "feasible": True,
                "obj_val": float(r["obj_val"]),
                "rel_dual_gap": float(r["rel_dual_gap"]),
                "rel_eq_res": float(r["rel_eq_res"]),
                "eft": r["eft"],
                "g0_equiv": float(r["eft"]["g4"] / k2),
                "g3_abs": float(r["g3_abs"]),
                "spectrum": diag,
            }
            if task.get("save_k2") and any(abs(k2 - sk) < 1e-6 for sk in task["save_k2"]) and obj in ("min_grey_l1", "min_grey_spin", "min_grey_highE"):
                tag = f"{cfg_key}_k2_{k2:.2f}_{obj}"
                saved_grids[tag] = gpack
        rows.append(row_obj)
    return {"cfg_key": cfg_key, "rows": rows, "_saved_grids": saved_grids}


def main() -> None:
    cm.ensure_out_dirs()
    t0 = time.time()
    n_workers = min(14, max(2, (os.cpu_count() or 4) - 2))
    print(f"=== [Experiment 2] Minimal Greyzone Spectral Weight & Support Localization ({n_workers} CPU workers) ===", flush=True)

    vs_ref = compute_virasoro_shapiro_pw_spectrum(n_max=20)
    print(f"  [VS Reference] g0={vs_ref['g0_vs']:.6f}, weighted mean_J(n<=20)={vs_ref['mean_J_weighted']:.3f}", flush=True)

    a2_tasks: List[Dict[str, Any]] = []
    # Attack 2 ir_rs_plus_uv (r_min=0.84) R=8 & R=10 LP + R=8 2x2 SDP
    for gn in (0.005, 0.02, 0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.85):
        a2_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "use_sdp": False, "save_spec": gn in (0.10, 0.35, 0.70)})
    for gn in (0.02, 0.10, 0.20, 0.35, 0.50, 0.65):
        a2_tasks.append({"R": 10, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "use_sdp": False, "save_spec": False})
    for gn in (0.05, 0.10, 0.20, 0.35, 0.50, 0.70):
        a2_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_rs_plus_uv", "r_min": 0.84, "use_sdp": True, "weights": ["l1", "spin", "highE"], "save_spec": False})
    # Attack 2 ir_full_plus_uv (r_min=0.84 & r_min=3.0) R=8 LP
    for gn in (0.02, 0.10, 0.35, 0.70, 1.50, 3.00, 4.50):
        a2_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_full_plus_uv", "r_min": 0.84, "use_sdp": False, "save_spec": gn == 1.50})
    for gn in (0.02, 0.10, 0.35, 0.70, 1.50, 3.00):
        a2_tasks.append({"R": 8, "G_N": gn, "eik_model": "ir_full_plus_uv", "r_min": 3.0, "use_sdp": False, "save_spec": gn == 1.50})

    objs_a4 = ["min_grey_l1", "min_grey_unweighted", "min_grey_spin", "min_grey_highE"]
    a4_tasks = [
        {"cfg_key": "lp32_match", "k2_list": [0.25, 1.0, 2.0, 4.0, 6.0], "objectives": objs_a4, "save_k2": []},
        {"cfg_key": "socp32", "k2_list": [0.25, 1.0, 2.0, 4.0, 6.0], "objectives": ["min_grey_l1", "min_grey_spin", "min_grey_highE"], "save_k2": [1.0, 6.0]},
        {"cfg_key": "lp48", "k2_list": [0.10, 0.25, 0.50, 1.0, 2.0, 3.0, 4.5, 6.0, 6.6], "objectives": objs_a4, "save_k2": [0.50, 1.0, 3.0, 6.0]},
        {"cfg_key": "lp64", "k2_list": [0.25, 1.0, 3.0, 6.0, 7.0], "objectives": objs_a4, "save_k2": [1.0, 6.0]},
    ]

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        print(f"  Running {len(a2_tasks)} Attack 2 minimal-greyzone tasks...", flush=True)
        a2_res_raw = list(ex.map(_a2_min_grey_worker, a2_tasks))
        print(f"  Done Attack 2 ({time.time()-t0:.1f}s). Running Attack 4 LP/SOCP minimal-greyzone tasks...", flush=True)
        a4_res_raw = list(ex.map(_a4_min_grey_worker, a4_tasks))

    # Extract & save NPZ spectra cleanly, stripping numpy arrays from JSON payload
    npz_dict: Dict[str, np.ndarray] = {}
    a2_clean = []
    for r in a2_res_raw:
        arrs = r.pop("_saved_arrays", None)
        if arrs:
            prefix = f"a2_R{r['R']}_{r['eik_model']}_r{r['r_min']}_GN{r['G_N']:.2f}"
            for ak, av in arrs.items():
                npz_dict[f"{prefix}__{ak}"] = av
        a2_clean.append(r)

    a4_clean = []
    for r in a4_res_raw:
        sg = r.pop("_saved_grids", None) or {}
        for tag, gp in sg.items():
            for gk, gv in gp.items():
                npz_dict[f"a4_{tag}__{gk}"] = gv
        a4_clean.append(r)

    npz_path = cm.OUT_DIR / "exp2_minimal_greyzone_spectra.npz"
    np.savez_compressed(npz_path, **npz_dict)

    print("\n=== [Exp 2 Summary] ===", flush=True)
    print("Attack 2 ir_rs_plus_uv R=8 LP min_grey_l1:")
    for r in a2_clean:
        if r["R"] == 8 and r["eik_model"] == "ir_rs_plus_uv" and not r["use_sdp"] and r["feasible"]:
            s_l1 = r["by_weight"]["l1"]
            sp = s_l1["spectrum"]
            print(
                f"  M/MPl_std={r['M_over_MPl_std']:.3f}: W_grey={s_l1['obj_val']:.2f} (share={sp['grey_share_of_total']:.2%}), "
                f"g0={s_l1['g0']:.3f}, a3={s_l1['a3_abs']:.3f}, m_med={sp['m_median']:.2f}, J_mean={sp['J_mean']:.2f}, "
                f"in_VS={sp['frac_inside_VS_2s_p2']:.2%}, in_sqrt={sp['frac_inside_sqrt_2sqrts_p2']:.2%}"
            )
    print("Attack 4 LP48 min_grey_l1:")
    lp48_r = next(x for x in a4_clean if x["cfg_key"] == "lp48")
    for row in lp48_r["rows"]:
        if row["feasible"]:
            s_l1 = row["by_weight"]["min_grey_l1"]
            sp = s_l1["spectrum"]
            print(
                f"  k2={row['k2']:.2f} (M/MPl_red={row['M_over_MPl_red']:.3f}): W_grey={s_l1['obj_val']:.2f}, "
                f"g0_eq={s_l1['g0_equiv']:.3f}, |g3|={s_l1['g3_abs']:.3f}, m_med={sp['m_median']:.2f}, J_mean={sp['J_mean']:.2f}, "
                f"in_VS={sp['frac_inside_VS_2s_p2']:.2%}, sat_rho1.9={sp['frac_weight_saturated_rho_gt_1.9']:.2%}"
            )

    payload = {
        "meta": {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
            "spectra_npz_path": str(npz_path),
        },
        "virasoro_shapiro_reference": vs_ref,
        "attack2_minimal_greyzone": a2_clean,
        "attack4_minimal_greyzone": a4_clean,
    }
    out_p = cm.save_json("exp2_minimal_greyzone.json", payload)
    cm.append_decision(
        "exp2_minimal_greyzone",
        "Minimize greyzone spectral weight across 4 weightings and extract 2D (s, J) extremal spectra in Attack 2 & Attack 4",
        "Characterize the minimal mandatory intermediate spectrum and compare directly against Virasoro-Shapiro & string envelopes.",
        f"{out_p}, {npz_path}",
        f"Completed in {payload['meta']['elapsed_sec']}s",
    )
    print(f"Saved Experiment 2 to {out_p} and {npz_path} in {payload['meta']['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
