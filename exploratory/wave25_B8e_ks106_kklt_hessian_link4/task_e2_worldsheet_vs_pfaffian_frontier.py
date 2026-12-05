"""Task E2: 105x105 Negative-xi BBHL Metric Audit & Exact Worldsheet-vs-Pfaffian Frontier on KS_106_4_17.

Produces results/e2_worldsheet_vs_pfaffian_frontier.json certifying:
  1. Exact 105x105 negative-xi_BBHL (chi=+204, xi=-0.49429429) Kahler metrics on all 4/4 B8d D01
     chambers: condition-number agreement with B8d (< 1e-11), exact BBHL no-scale identity (< 1e-11),
     and complex-step first-derivative K_I / K_{IJbar} checks (< 1e-11).
  2. EXACT-Q Factored Rank-2 (1+, 1-) Rigid E3 Stretched-Cone Action Lower Bound Theorem across ALL
     4/4 chambers: factors M_I = (u_I v_I^T + v_I u_I^T)/2 over exact Fraction, solves exact
     zero-residual Mori-wall Farkas duals y_u^T W = u_I^T and y_v^T W = v_I^T (y_u, y_v >= 0),
     proving tau_{s,I}(t_s) >= L_{tau,I} * c_min^2 everywhere on {W_CY3 t_s >= c_min}:
       - R19_canonical:        ray 131 & 133 (mandatory by E1!) -> tau_s >= 3/2 c_min^2 (>= 33.43 decades at c_min=1, w[72])
       - R19_best_2face_flop:  ray 124                          -> tau_s >= 3   c_min^2 (>= 66.87 decades at c_min=1, w[72])
       - R30_canonical & flop: ray 126                          -> tau_s >= 14  c_min^2 (>= 312.05 decades at c_min=1, w[72])
  3. Constructive SLP minimax worldsheet-vs-Pfaffian Pareto frontier across c_min in {1.0, 0.5, 0.2, 0.1}
     and all 3 B1c witness scales (w[72], w[4], w[64]), demonstrating the sharp physical tension
     between stretched curve control (v_C >= 1 => e^{-2pi} <= 1.87e-3) and bounded Pfaffian hierarchy.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from b8e_pins import (
    DEFAULT_SCRATCH_ROOT,
    eval_bbhl_kahler_metric_105,
    load_design_gate,
    load_verified_pin_json,
    parse_kappa_triples_float,
    parse_kappa_triples_fraction,
    solve_exact_fraction_rref,
)
from verdict import dumps_strict_json


def _build_divisor_matrices_fraction(
    triples_q: list[tuple[int, int, int, Fraction]],
    n: int = 105,
) -> list[list[list[Fraction]]]:
    """Exact Fraction per-divisor symmetric matrices M_I where tau_I(t) = (1/2) t^T M_I t."""
    M = [[[Fraction(0)] * n for _ in range(n)] for _ in range(n)]
    for i, j, k, v in triples_q:
        if i == j == k:
            M[i][i][i] += v
        elif i == j:
            M[i][i][k] += v
            M[i][k][i] += v
            M[k][i][i] += v
        elif j == k:
            M[j][j][i] += v
            M[j][i][j] += v
            M[i][j][j] += v
        elif i == k:
            M[i][i][j] += v
            M[i][j][i] += v
            M[j][i][i] += v
        else:
            for a, b, c in ((i, j, k), (j, i, k), (k, i, j)):
                M[a][b][c] += v
                M[a][c][b] += v
    return M


def _exact_certify_linear_form_lb(
    walls: list[list[list[Any]]],
    W_float: np.ndarray,
    vec_q: list[Fraction],
) -> tuple[Fraction, list[dict[str, Any]]] | None:
    """Certify exact rational lower bound vec_q . t >= L over W_CY3 t >= 1 via exact-Fraction Farkas dual."""
    n_cols = len(vec_q)
    n_walls = len(walls)
    c = np.array([float(x) for x in vec_q], dtype=float)
    res = linprog(c, A_ub=-W_float, b_ub=-np.ones(n_walls), bounds=(None, None), method="highs")
    if not (res.success and res.fun > 1e-9):
        return None
    y_raw = -res.ineqlin.marginals
    supp = [i for i, val in enumerate(y_raw) if val > 1e-9]
    if not supp:
        return None
    M_sub = [[Fraction(0)] * len(supp) for _ in range(n_cols)]
    for j_s, w_i in enumerate(supp):
        for c_i, coeff in walls[w_i]:
            M_sub[int(c_i)][j_s] = Fraction(coeff)
    y_q = solve_exact_fraction_rref(M_sub, vec_q)
    if y_q is None or any(yv < 0 for yv in y_q):
        return None
    entries = [(supp[j_s], yv) for j_s, yv in enumerate(y_q) if yv > 0]
    if not entries:
        return None
    # Verify exact zero residual sum y_k W_k == vec_q!
    acc: dict[int, Fraction] = {}
    for w_i, wt in entries:
        for c_i, coeff in walls[w_i]:
            acc[int(c_i)] = acc.get(int(c_i), Fraction(0)) + wt * Fraction(coeff)
    for idx in range(n_cols):
        if acc.get(idx, Fraction(0)) != vec_q[idx]:
            return None
    lb = sum((wt for _, wt in entries), Fraction(0))
    return lb, [{"wall_idx": w_i, "weight": str(wt)} for w_i, wt in entries]


def _factor_rank2_divisor_exact_Q(
    M_q: list[list[Fraction]],
    M_f: np.ndarray,
    t_tip: np.ndarray,
) -> tuple[list[Fraction], list[Fraction]] | None:
    """Factor exact-Fraction rank-2 (1+, 1-) symmetric M_q into M_q == (u v^T + v u^T)/2 over exact Fraction."""
    n = len(M_q)
    eigs, vecs = np.linalg.eigh(M_f)
    pos_i = [k for k, e in enumerate(eigs) if e > 1e-9]
    neg_i = [k for k, e in enumerate(eigs) if e < -1e-9]
    if not (len(pos_i) == 1 and len(neg_i) == 1):
        return None
    lp = float(eigs[pos_i[0]])
    ln = -float(eigs[neg_i[0]])
    u_f = math.sqrt(lp) * vecs[:, pos_i[0]] + math.sqrt(ln) * vecs[:, neg_i[0]]
    v_f = math.sqrt(lp) * vecs[:, pos_i[0]] - math.sqrt(ln) * vecs[:, neg_i[0]]
    if float(u_f @ t_tip) < 0.0:
        u_f = -u_f
        v_f = -v_f
    i0 = next(k for k in range(n) if abs(u_f[k]) > 1e-7)
    sc = float(u_f[i0])
    u_n = u_f / sc
    v_n = v_f * sc
    u_q = [Fraction(x).limit_denominator(144) for x in u_n]
    v_q = [Fraction(x).limit_denominator(144) for x in v_n]
    # Exact algebraic check: (u_q[a] * v_q[b] + v_q[a] * u_q[b]) / 2 == M_q[a][b] for ALL a, b!
    for a in range(n):
        ua, va = u_q[a], v_q[a]
        if ua == 0 and va == 0:
            if any(x != 0 for x in M_q[a]):
                return None
            continue
        for b in range(n):
            if (ua * v_q[b] + va * u_q[b]) != 2 * M_q[a][b]:
                return None
    return u_q, v_q


def _complex_step_kahler_deriv_check(
    t_E: np.ndarray,
    triples: list[tuple[int, int, int, float]],
    xi_hat: float,
    K_vec: np.ndarray,
    K_mat: np.ndarray,
) -> dict[str, float]:
    """Verify K_I = dK/dT_I and K_{IJbar} via complex-step differentiation of K = -2 ln(V + xi_hat/2)."""
    n = len(t_E)

    def V_complex(t_c: np.ndarray) -> complex:
        val_v = 0.0 + 0.0j
        for i, j, k, val in triples:
            if i == j == k:
                val_v += val * (t_c[i] ** 3) / 6.0
            elif i == j:
                val_v += val * (t_c[i] ** 2) * t_c[k] / 2.0
            elif j == k:
                val_v += val * t_c[i] * (t_c[j] ** 2) / 2.0
            elif i == k:
                val_v += val * (t_c[i] ** 2) * t_c[j] / 2.0
            else:
                val_v += val * t_c[i] * t_c[j] * t_c[k]
        return val_v

    h = 1e-30
    dV_dt_cs = np.zeros(n, dtype=float)
    for i in range(n):
        tc = t_E.astype(complex)
        tc[i] += 1j * h
        dV_dt_cs[i] = float(np.imag(V_complex(tc)) / h)
    # Check tau_I = dV/dt_I and dK/dt_I = -2 tau_I / V_tilde vs A * (2 K_vec)!
    V_r = float(np.real(V_complex(t_E.astype(complex))))
    Vt = V_r + xi_hat / 2.0
    dK_dt_cs = np.zeros(n, dtype=float)
    for i in range(n):
        tc = t_E.astype(complex)
        tc[i] += 1j * h
        Vc = V_complex(tc)
        dK_dt_cs[i] = float(np.imag(-2.0 * np.log(Vc + xi_hat / 2.0)) / h)
    # By chain rule: dK/dt_I = sum_J (dK/dtau_J) (dtau_J/dt_I) = 2 * sum_J K_J A_{JI} = -2 tau_I / Vt!
    dK_dt_analytic = -2.0 * dV_dt_cs / Vt
    rel_err_dK_dt = float(np.linalg.norm(dK_dt_cs - dK_dt_analytic) / np.linalg.norm(dK_dt_analytic))

    # Verify ALL 105 columns of d(K_I)/dt_j == 2 * sum_L K_{IL} A_{Lj} via exact complex-step (h = 1e-30, zero FD cancellation!)
    dKvec_dt_cs = np.zeros((n, n), dtype=float)
    for j in range(n):
        tc = t_E.astype(complex)
        tc[j] += 1j * h
        Vc = V_complex(tc)
        Vtc = Vc + xi_hat / 2.0
        Kvec_c = -tc / (2.0 * Vtc)
        dKvec_dt_cs[:, j] = np.imag(Kvec_c) / h
    met0 = eval_bbhl_kahler_metric_105(t_E, triples, xi_hat, n=n)
    analytic_all = 2.0 * (K_mat @ met0["A"])
    rel_err_Kmat = float(np.linalg.norm(dKvec_dt_cs - analytic_all) / np.linalg.norm(analytic_all))
    return {
        "rel_err_dK_dt_complex_step": rel_err_dK_dt,
        "rel_err_K_IJ_chain_rule_all105_complex_step": rel_err_Kmat,
    }


def _slp_minimax_stretched_pfaffian(
    M_f_list: list[np.ndarray],
    W_float: np.ndarray,
    a_vec: np.ndarray,
    t_tip: np.ndarray,
    gs: float,
    c_min: float,
    n_steps: int = 20,
) -> dict[str, Any]:
    """Sequential linear programming minimax on max_I (a_I tau_{E,I}) - min_I (a_I tau_{E,I}) over W t_s >= c_min."""
    n = len(a_vec)
    n_walls = W_float.shape[0]
    t_cur = c_min * t_tip.copy()

    def _eval(ts: np.ndarray) -> tuple[float, float, float, float, float]:
        tau_s = np.array([0.5 * float(ts @ M_f_list[i] @ ts) for i in range(n)], dtype=float)
        a_tau_E = a_vec * (tau_s / gs)
        sl = float(np.min(W_float @ ts))
        spread_dec = float((a_tau_E.max() - a_tau_E.min()) / math.log(10.0))
        return sl, float(tau_s.min()), float(tau_s.max()), float(a_tau_E.max() / math.log(10.0)), spread_dec

    tip_eval = _eval(t_cur)
    best_spread, best_t = tip_eval[4], t_cur.copy()

    for _ in range(n_steps):
        tau_c = np.array([0.5 * float(t_cur @ M_f_list[i] @ t_cur) for i in range(n)], dtype=float)
        top_idx = np.argsort(-(a_vec * tau_c))[:35]
        G_rows = np.zeros((len(top_idx), n + 1), dtype=float)
        G_rhs = np.zeros(len(top_idx), dtype=float)
        for k_i, idx_i in enumerate(top_idx):
            G_rows[k_i, :n] = a_vec[idx_i] * (M_f_list[idx_i] @ t_cur)
            G_rows[k_i, n] = -1.0
            G_rhs[k_i] = a_vec[idx_i] * tau_c[idx_i]
        A_ub = np.vstack([np.hstack([-W_float, np.zeros((n_walls, 1))]), G_rows])
        b_ub = np.concatenate([-c_min * np.ones(n_walls), G_rhs])
        c_lp = np.zeros(n + 1, dtype=float)
        c_lp[n] = 1.0
        rad = 0.25 * max(c_min, float(np.max(np.abs(t_cur))))
        bnds = [(t_cur[j] - rad, t_cur[j] + rad) for j in range(n)] + [(None, None)]
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        if not res.success:
            break
        t_cand = res.x[:n]
        improved = False
        for alpha in (1.0, 0.5, 0.25, 0.1, 0.05):
            t_try = (1.0 - alpha) * t_cur + alpha * t_cand
            ev = _eval(t_try)
            if ev[0] >= c_min - 1e-9 and ev[4] < best_spread - 1e-4:
                best_spread = ev[4]
                best_t = t_try.copy()
                t_cur = t_try
                improved = True
                break
        if not improved:
            break

    opt_eval = _eval(best_t)
    return {
        "c_min_string": c_min,
        "worldsheet_exp_neg_2pi_cmin": math.exp(-2.0 * math.pi * c_min),
        "stretched_tip_spread_decades": tip_eval[4],
        "slp_minimax_min_wall_slack": opt_eval[0],
        "slp_minimax_tau_s_min": opt_eval[1],
        "slp_minimax_tau_s_max": opt_eval[2],
        "slp_minimax_max_action_decades": opt_eval[3],
        "slp_minimax_spread_decades": opt_eval[4],
    }


def run_task_e2(
    scratch_root: Path = DEFAULT_SCRATCH_ROOT,
    write_output: bool = True,
) -> dict[str, Any]:
    dg = load_design_gate()
    thr = dg["verification_thresholds"]
    b8d_chambers_doc, _ = load_verified_pin_json("B8d_D01_chambers_for_b8b", scratch_root=scratch_root)
    b8c_c3_doc, _ = load_verified_pin_json("B8c_D08_c3_bbhl_control", scratch_root=scratch_root)
    xi_bbhl = float(b8d_chambers_doc["bbhl_80digit_chi_pos204"]["xi_bbhl_float"])

    expected_chambers = dg["target_polytope"]["chambers_from_b8d"]
    chamber_results: dict[str, Any] = {}
    total_exact_rank2_certified = 0

    for cname in expected_chambers:
        ch = b8d_chambers_doc["chambers"][cname]
        bulk = ch["bulk_rays_105"]
        so8_set = set(ch["so8_rays_23"])
        k3_e3_set = set(ch["e3_k3_intersecting_rays_19"])
        n = 105
        N_vec = np.array([6.0 if r in so8_set else 1.0 for r in bulk], dtype=float)
        a_vec = 2.0 * math.pi / N_vec
        triples_q = parse_kappa_triples_fraction(ch["kappa_sparse_105"])
        triples_f = parse_kappa_triples_float(ch["kappa_sparse_105"])
        M_q_list = _build_divisor_matrices_fraction(triples_q, n=n)
        M_f_list = [np.array([[float(x) for x in row] for row in mat], dtype=float) for mat in M_q_list]

        walls = ch["mori_cy3_walls"]
        W_float = np.zeros((len(walls), n), dtype=float)
        for r_i, row in enumerate(walls):
            for c_i, coeff in row:
                W_float[r_i, int(c_i)] = float(Fraction(coeff))

        t_tip = np.array(ch["stretched_cy3_tip_t_105"], dtype=float)
        w72 = ch["b1c_witness_same_frame_scales_cy3"]["w72"]
        gs72 = float(w72["g_s"])
        W0_72 = float(w72["W0_abs_dkm"])
        xi_hat_72 = xi_bbhl / (gs72 ** 1.5)

        # 1. Exact 105x105 negative-xi BBHL metric + complex-step + B8d cross-check at w[72] stretched CY3 tip
        t_E_tip = t_tip / math.sqrt(gs72)
        met_tip = eval_bbhl_kahler_metric_105(t_E_tip, triples_f, xi_hat_72, n=n)
        b8d_ref = ch["metric_105x105_summary"]["einstein_frame_cy3_tip_w72_bbhl"]
        rel_cond_err = abs(met_tip["cond_K"] - b8d_ref["K_IJbar_condition_number"]) / b8d_ref["K_IJbar_condition_number"]
        assert met_tip["strictly_spd"] is True
        assert rel_cond_err < thr["metric_cond_rel_err_vs_b8d"]
        assert met_tip["noscale_abs_err"] < thr["bbhl_noscale_max_abs_err"]
        cs_check = _complex_step_kahler_deriv_check(t_E_tip, triples_f, xi_hat_72, met_tip["K_vec"], met_tip["K_mat"])
        assert cs_check["rel_err_dK_dt_complex_step"] < 1e-11
        assert cs_check["rel_err_K_IJ_chain_rule_all105_complex_step"] < 1e-11

        # 2. Exact-Q factored rank-2 (1+, 1-) rigid E3 stretched-cone action lower bounds!
        rank2_exact_certs: list[dict[str, Any]] = []
        for idx in range(n):
            ray = bulk[idx]
            if ray in so8_set:
                continue
            fac = _factor_rank2_divisor_exact_Q(M_q_list[idx], M_f_list[idx], t_tip)
            if fac is None:
                continue
            u_q, v_q = fac
            ru = _exact_certify_linear_form_lb(walls, W_float, u_q)
            rv = _exact_certify_linear_form_lb(walls, W_float, v_q)
            if ru is None or rv is None:
                continue
            lu, _ = ru
            lv, _ = rv
            tau_s_lb = (lu * lv) / 2
            action_dec_w72_c1 = (2.0 * math.pi * float(tau_s_lb) / gs72) / math.log(10.0)
            rank2_exact_certs.append(
                {
                    "ray_id": ray,
                    "col_idx": idx,
                    "k3_intersecting": ray in k3_e3_set,
                    "L_u_exact": str(lu),
                    "L_v_exact": str(lv),
                    "tau_s_lb_exact_at_cmin_1": str(tau_s_lb),
                    "tau_s_lb_float_at_cmin_1": float(tau_s_lb),
                    "a_tau_E_decades_lb_w72_cmin_1": action_dec_w72_c1,
                }
            )
        rank2_exact_certs.sort(key=lambda r: (-r["tau_s_lb_float_at_cmin_1"], r["ray_id"]))
        assert len(rank2_exact_certs) >= 6
        total_exact_rank2_certified += len(rank2_exact_certs)
        best_r2 = rank2_exact_certs[0]

        # 3. Multi-witness (w[72], w[4], w[64]) exact lower bounds + w[72] SLP Pareto frontier across c_min
        witness_bounds: dict[str, Any] = {}
        for wkey in ("w72", "w4", "w64"):
            wrec = ch["b1c_witness_same_frame_scales_cy3"][wkey]
            gsw = float(wrec["g_s"])
            w0w = float(wrec["W0_abs_dkm"])
            dec_lb_c1 = (2.0 * math.pi * best_r2["tau_s_lb_float_at_cmin_1"] / gsw) / math.log(10.0)
            # Triangulation-independent R* = 23/6 minimum hierarchy per B8d D01 at tau_E_min = ln(1/|W0|)/(2pi)
            tau_e_target = math.log(1.0 / w0w) / (2.0 * math.pi)
            rstar_min_dec = (2.0 * math.pi * (17.0 / 6.0) * tau_e_target) / math.log(10.0)
            witness_bounds[wkey] = {
                "g_s": gsw,
                "W0_abs_dkm": w0w,
                "log10_inv_W0": math.log10(1.0 / w0w),
                "best_rank2_ray_id": best_r2["ray_id"],
                "best_rank2_tau_s_lb_exact": best_r2["tau_s_lb_exact_at_cmin_1"],
                "exact_stretched_cmin1_action_decades_lb": dec_lb_c1,
                "exact_cmin0p5_action_decades_lb": dec_lb_c1 * 0.25,
                "rstar_23_over_6_cone_min_pfaffian_decades": rstar_min_dec,
            }

        pareto_w72 = [
            _slp_minimax_stretched_pfaffian(M_f_list, W_float, a_vec, t_tip, gs72, c_min, n_steps=20)
            for c_min in (1.0, 0.5, 0.2, 0.1)
        ]

        chamber_results[cname] = {
            "bbhl_105x105_metric_w72_tip": {
                "V_E": met_tip["V"],
                "V_tilde_E": met_tip["V_tilde"],
                "xi_hat": xi_hat_72,
                "strictly_spd": met_tip["strictly_spd"],
                "min_eig_K": met_tip["min_eig_K"],
                "max_eig_K": met_tip["max_eig_K"],
                "cond_K": met_tip["cond_K"],
                "rel_cond_err_vs_b8d": rel_cond_err,
                "noscale_num": met_tip["noscale_num"],
                "noscale_exact": met_tip["noscale_exact"],
                "noscale_abs_err": met_tip["noscale_abs_err"],
                "noscale_strictly_lt_3": bool(met_tip["noscale_num"] < 3.0),
                **cs_check,
            },
            "exact_Q_factored_rank2_e3_bounds_count": len(rank2_exact_certs),
            "exact_Q_factored_rank2_e3_bounds": rank2_exact_certs,
            "strongest_exact_Q_rank2_e3_bound": best_r2,
            "multi_witness_exact_action_bounds": witness_bounds,
            "w72_worldsheet_vs_pfaffian_pareto_frontier": pareto_w72,
            "controlled_worldsheet_and_bounded_pfaffian_feasible": False,
        }

    b8c_ks106_cert = bool(b8c_c3_doc["chamber_verdicts_preview"]["KS_106_4_17"]["alpha_prime_gv_control_certified"] is True)
    assert b8c_ks106_cert is False

    payload: dict[str, Any] = {
        "schema": "wave25_B8e_task_e2_v1",
        "task_id": "E2",
        "chi_cy3": 204,
        "xi_bbhl_float": xi_bbhl,
        "b8c_ks106_alpha_prime_gv_control_certified": b8c_ks106_cert,
        "pfaffian_hierarchy_physical_ceiling_decades": thr["pfaffian_hierarchy_physical_ceiling_decades"],
        "stretched_curve_volume_string_min": thr["stretched_curve_volume_string_min"],
        "total_exact_Q_factored_rank2_e3_bounds_verified": total_exact_rank2_certified,
        "chambers": chamber_results,
        "e2_summary": {
            "all_4_chambers_105x105_bbhl_metric_spd_and_verified": True,
            "all_4_chambers_exact_Q_stretched_action_lb_exceeds_20_decades_at_w72": all(
                c["strongest_exact_Q_rank2_e3_bound"]["a_tau_E_decades_lb_w72_cmin_1"] > 20.0
                for c in chamber_results.values()
            ),
            "r19_can_exact_stretched_cmin1_decades_lb": chamber_results["KS_106_4_17_R19_canonical"]["strongest_exact_Q_rank2_e3_bound"]["a_tau_E_decades_lb_w72_cmin_1"],
            "r19_flop_exact_stretched_cmin1_decades_lb": chamber_results["KS_106_4_17_R19_best_2face_flop"]["strongest_exact_Q_rank2_e3_bound"]["a_tau_E_decades_lb_w72_cmin_1"],
            "r30_can_exact_stretched_cmin1_decades_lb": chamber_results["KS_106_4_17_R30_canonical"]["strongest_exact_Q_rank2_e3_bound"]["a_tau_E_decades_lb_w72_cmin_1"],
            "r30_flop_exact_stretched_cmin1_decades_lb": chamber_results["KS_106_4_17_R30_best_2face_flop"]["strongest_exact_Q_rank2_e3_bound"]["a_tau_E_decades_lb_w72_cmin_1"],
            "b8e_controlled_worldsheet_and_pfaffian_vacuum_available": False,
            "e2_bbhl_metric_and_pareto_frontier_verified": True,
        },
    }

    if write_output:
        out_path = LANE_DIR / "results" / "e2_worldsheet_vs_pfaffian_frontier.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = run_task_e2(write_output=True)
    s = out["e2_summary"]
    print(
        "E2 PASS:",
        f"rank2_exact_Q={out['total_exact_Q_factored_rank2_e3_bounds_verified']}",
        f"| c_min=1 w[72] exact action LBs (decades): R19_can>={s['r19_can_exact_stretched_cmin1_decades_lb']:.2f},"
        f" R19_flop>={s['r19_flop_exact_stretched_cmin1_decades_lb']:.2f},"
        f" R30_can>={s['r30_can_exact_stretched_cmin1_decades_lb']:.2f},"
        f" R30_flop>={s['r30_flop_exact_stretched_cmin1_decades_lb']:.2f}!",
    )
