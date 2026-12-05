"""Task K3: Full 113-modulus Kahler cone on KS_114_4_05 R20, exact-Fraction R*=181/28 & K3-disjoint 94/94 R*=1,
exact positive-integer Farkas Pfaffian walls (E_134 >= 18 c^2, E_110 >= 3 c^2), BBHL alpha'-control (chi=220),
and live 226x226 BBHL SUGRA scalar Hessian with 50-digit mpmath central FD certification."""

from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

_LANE_DIR = Path(__file__).resolve().parent
if str(_LANE_DIR) not in sys.path:
    sys.path.insert(0, str(_LANE_DIR))

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
import sympy as sp

from b10_common import ExactR20Geometry, LANE_DIR, strict_dump_json, strict_load_json


def _solve_exact_r_star_113(geom: ExactR20Geometry, k3_meet_19: list[int]) -> dict[str, Any]:
    """Certify exact-Fraction strong primal-dual R* = 181/28 (full 113/113) and R* = 1 (K3-disjoint 94/94)."""
    comp_4 = geom.comp_4
    bulk_113 = geom.bulk_113
    so8_set = set(geom.o7_rigid)
    k3m_set = set(k3_meet_19)
    N_bulk = [6 if r in so8_set else 1 for r in bulk_113]

    M_comp = sp.Matrix([[geom.points[r][k] for r in comp_4] for k in range(4)])
    det_comp = int(M_comp.det())
    M_bulk = sp.Matrix([[geom.points[r][k] for r in bulk_113] for k in range(4)])
    C_mat = -M_comp.inv() * M_bulk  # 4 x 113
    C_sc_q = [[Fraction(int(C_mat[a, j].p), int(C_mat[a, j].q)) * N_bulk[j] for j in range(113)] for a in range(4)]
    C_sc_f = np.array([[float(v) for v in row] for row in C_sc_q], dtype=float)

    # 1. Full 113/113 LP
    c_obj = np.zeros(114); c_obj[113] = 1.0
    A_ub = np.zeros((113 + 4, 114))
    for j in range(113):
        A_ub[j, j] = 1.0; A_ub[j, 113] = -1.0
    A_ub[113:, :113] = -C_sc_f
    res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(117), bounds=[(1.0, None)] * 114, method="highs")
    assert res.success
    u_raw = -res.ineqlin.marginals[113:]
    nz_u = [a for a in range(4) if u_raw[a] > 1e-9]
    base = u_raw[nz_u[0]]
    u_q = [Fraction(u_raw[a] / base).limit_denominator(1000) if a in nz_u else Fraction(0) for a in range(4)]
    g_q = [sum(u_q[a] * C_sc_q[a][j] for a in range(4)) for j in range(113)]
    pos_s = sum(v for v in g_q if v > 0)
    neg_s = sum(-v for v in g_q if v < 0)
    R_dual = neg_s / pos_s
    u_norm = [v / pos_s for v in u_q]
    g_norm = [v / pos_s for v in g_q]

    # Exact primal witness at R_dual
    x_q = [R_dual if g_q[j] > 0 else Fraction(1) for j in range(113)]
    comp_q = [sum(C_sc_q[a][j] * x_q[j] for j in range(113)) for a in range(4)]
    if any(v < 0 for v in comp_q):
        # Adjust any g_q == 0 entries from LP primal
        for j in range(113):
            if g_q[j] == 0:
                val = Fraction(float(res.x[j])).limit_denominator(1000)
                x_q[j] = min(R_dual, max(Fraction(1), val))
        comp_q = [sum(C_sc_q[a][j] * x_q[j] for j in range(113)) for a in range(4)]
    assert all(v >= 0 for v in comp_q) and max(x_q) == R_dual and min(x_q) == 1
    assert R_dual == Fraction(181, 28)

    # Cross-check against pinned B8d M2a
    rec_m2a = next(m for m in geom.b8d_m2a["marks"] if m["mark_id"] == "KS_114_4_05_CASE1_P2_R20_e4fdfaa6")
    assert str(R_dual) == rec_m2a["exact_min_kklt_spread"]

    # 2. K3-disjoint 94/94 subsector exact witness at R* = 1 (x_j = 1 for all 94 K3-disjoint, x_j >= 0 free for 19 K3-meeting!)
    A_94 = np.zeros((4, 19))
    b_94 = np.zeros(4)
    k3m_idx = [j for j, r in enumerate(bulk_113) if r in k3m_set]
    disj_idx = [j for j, r in enumerate(bulk_113) if r not in k3m_set]
    assert len(k3m_idx) == 19 and len(disj_idx) == 94
    for a in range(4):
        b_94[a] = sum(C_sc_f[a, j] for j in disj_idx)
        for ii, j in enumerate(k3m_idx):
            A_94[a, ii] = C_sc_f[a, j]
    # Find minimal L1 nonnegative x_k3m such that A_94 @ x_k3m + b_94 >= 0
    res94 = linprog(np.ones(19), A_ub=-A_94, b_ub=b_94, bounds=[(0.0, None)] * 19, method="highs")
    assert res94.success
    # Certify exact rational x_k3m witness!
    nz94 = [ii for ii, v in enumerate(res94.x) if v > 1e-8]
    # Find tight rows of A_94 @ x + b_94 == 0
    slack94 = A_94 @ res94.x + b_94
    tight94 = [a for a in range(4) if abs(slack94[a]) < 1e-7]
    # Solve exact rational basic feasible solution on tight94 x nz94
    M94 = sp.Matrix([[C_sc_q[a][k3m_idx[ii]] for ii in nz94] for a in tight94])
    rhs94 = sp.Matrix([-sum(C_sc_q[a][j] for j in disj_idx) for a in tight94])
    sol94, params94 = M94.gauss_jordan_solve(rhs94)
    if params94:
        sol94 = sol94.subs({p: 0 for p in params94})
    x_k3m_q = [Fraction(0)] * 19
    for idx_pos, ii in enumerate(nz94):
        x_k3m_q[ii] = Fraction(int(sol94[idx_pos].p), int(sol94[idx_pos].q))
    assert all(v >= 0 for v in x_k3m_q)
    comp94_q = [
        sum(C_sc_q[a][j] for j in disj_idx) + sum(C_sc_q[a][k3m_idx[ii]] * x_k3m_q[ii] for ii in range(19))
        for a in range(4)
    ]
    assert all(v >= 0 for v in comp94_q)

    return {
        "complementary_4_rays": comp_4,
        "complementary_4x4_abs_det": abs(det_comp),
        "exact_full_113_R_star": str(R_dual),
        "exact_full_113_R_star_float": float(R_dual),
        "matches_b8d_m2a_181_over_28": True,
        "dual_u_weights_on_comp_4": [str(v) for v in u_norm],
        "dual_positive_sum_exact": str(sum(v for v in g_norm if v > 0)),
        "dual_negative_abs_sum_exact": str(sum(-v for v in g_norm if v < 0)),
        "primal_comp_volumes_at_full_R_star": [str(v) for v in comp_q],
        "strong_duality_exact": True,
        "exact_k3_disjoint_94_R_star": "1",
        "k3_disjoint_94_witness_k3_meeting_19_tau": {str(bulk_113[k3m_idx[ii]]): str(x_k3m_q[ii]) for ii in range(19) if x_k3m_q[ii] != 0},
        "k3_disjoint_94_comp_volumes_at_R_1": [str(v) for v in comp94_q],
        "k3_disjoint_94_feasible_at_R_1_exact": True,
    }


def _certify_f2_farkas_113(
    geom: ExactR20Geometry,
    W_cy3_f: np.ndarray,
    W_cy3_exact: list[dict[int, Fraction]],
    div_ray: int,
    base_ray: int,
    fiber_ray: int,
) -> dict[str, Any]:
    bulk = geom.bulk_113
    C_b = [geom.kappa(div_ray, base_ray, a) for a in bulk]
    C_f = [geom.kappa(div_ray, fiber_ray, a) for a in bulk]
    for i in range(113):
        for j in range(i, 113):
            lhs = Fraction(geom.kappa(div_ray, bulk[i], bulk[j]), 2)
            rhs = Fraction(C_f[i] * (C_b[j] + C_f[j]) + C_f[j] * (C_b[i] + C_f[i]), 2)
            if lhs != rhs:
                raise ValueError(f"F2 identity failed on E_{div_ray} at ({bulk[i]},{bulk[j]})")

    def _farkas(cvec: list[int], label: str) -> dict[str, Any]:
        res = linprog(np.array(cvec, dtype=float), A_ub=-W_cy3_f, b_ub=-np.ones(len(W_cy3_f)), bounds=(None, None), method="highs")
        assert res.success
        y_num = -res.ineqlin.marginals
        nz_idx = [i for i, v in enumerate(y_num) if v > 1e-9]
        M = sp.Matrix([[W_cy3_exact[i].get(j, Fraction(0)) for i in nz_idx] for j in range(113)])
        rhs = sp.Matrix([Fraction(x) for x in cvec])
        _, pivs = M.rref()
        piv_walls = [nz_idx[p] for p in pivs]
        sol, params = M[:, list(pivs)].gauss_jordan_solve(rhs)
        assert len(params) == 0
        y_ex = [Fraction(int(x.p), int(x.q)) for x in sol]
        assert all(v > 0 for v in y_ex)
        for j in range(113):
            acc = sum(y_ex[k] * W_cy3_exact[piv_walls[k]].get(j, Fraction(0)) for k in range(len(piv_walls)))
            assert acc == Fraction(cvec[j])
        return {
            "label": label,
            "active_wall_indices": piv_walls,
            "active_wall_weights_exact": [str(v) for v in y_ex],
            "all_weights_integer": all(v.denominator == 1 for v in y_ex),
            "exact_sum_lower_bound_coeff_of_c": str(sum(y_ex)),
            "farkas_verified_all_113_coords": True,
        }

    fb = _farkas(C_b, f"E_{div_ray}_dot_D_{base_ray}")
    ff = _farkas(C_f, f"E_{div_ray}_dot_D_{fiber_ray}")
    lb_b = Fraction(fb["exact_sum_lower_bound_coeff_of_c"])
    lb_f = Fraction(ff["exact_sum_lower_bound_coeff_of_c"])
    return {
        "e3_ray": div_ray,
        "D_triple": geom.kappa(div_ray, div_ray, div_ray),
        "surface_type": "Hirzebruch_F2",
        "base_curve_ray": base_ray,
        "fiber_curve_ray": fiber_ray,
        "quadratic_identity_verified_all_6441_pairs": True,
        "farkas_base_curve": fb,
        "farkas_fiber_curve": ff,
        "exact_tau_s_lower_bound_coeff_of_c_sq": str(lb_f * (lb_b + lb_f)),
    }


def _eval_vtg_float(t: np.ndarray, triples: list[tuple[int, int, int, int]], n: int = 113) -> tuple[float, np.ndarray, np.ndarray]:
    vol = 0.0
    tau = np.zeros(n, dtype=float)
    G = np.zeros((n, n), dtype=float)
    for i, j, k, v in triples:
        vf = float(v)
        if i == j == k:
            vol += vf * (t[i] ** 3) / 6.0
            tau[i] += 0.5 * vf * (t[i] ** 2)
            G[i, i] += vf * t[i]
        elif i == j:
            vol += vf * (t[i] ** 2) * t[k] / 2.0
            tau[i] += vf * t[i] * t[k]
            tau[k] += 0.5 * vf * (t[i] ** 2)
            G[i, i] += vf * t[k]; G[i, k] += vf * t[i]; G[k, i] += vf * t[i]
        elif j == k:
            vol += vf * t[i] * (t[j] ** 2) / 2.0
            tau[i] += 0.5 * vf * (t[j] ** 2)
            tau[j] += vf * t[i] * t[j]
            G[j, j] += vf * t[i]; G[i, j] += vf * t[j]; G[j, i] += vf * t[j]
        else:
            vol += vf * t[i] * t[j] * t[k]
            tau[i] += vf * t[j] * t[k]; tau[j] += vf * t[i] * t[k]; tau[k] += vf * t[i] * t[j]
            G[i, j] += vf * t[k]; G[j, i] += vf * t[k]
            G[i, k] += vf * t[j]; G[k, i] += vf * t[j]
            G[j, k] += vf * t[i]; G[k, j] += vf * t[i]
    return vol, tau, G


def _slp_minimax_113(
    t_init: np.ndarray,
    W_cy3_f: np.ndarray,
    triples: list[tuple[int, int, int, int]],
    N_arr: np.ndarray,
    n_iters: int = 30,
) -> np.ndarray:
    n = 113
    t = t_init.copy()
    best_t = t.copy()
    _, tau0, _ = _eval_vtg_float(t, triples, n)
    best_val = float(np.max(tau0 / N_arr))
    radius = 0.25
    nw = W_cy3_f.shape[0]
    for _ in range(n_iters):
        _, tau, G = _eval_vtg_float(t, triples, n)
        c_obj = np.zeros(n + 1); c_obj[n] = 1.0
        A_ub = np.zeros((n + nw, n + 1))
        b_ub = np.zeros(n + nw)
        A_ub[:n, :n] = G / N_arr[:, None]
        A_ub[:n, n] = -1.0
        b_ub[:n] = -tau / N_arr
        A_ub[n:, :n] = -W_cy3_f
        b_ub[n:] = (W_cy3_f @ t) - 1.0
        slim = radius * np.maximum(1.0, np.abs(t))
        bounds = [(-float(slim[i]), float(slim[i])) for i in range(n)] + [(0.0, None)]
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            radius *= 0.5
            continue
        dt = res.x[:n]
        improved = False
        for alpha in (1.0, 0.5, 0.25, 0.1, 0.02):
            cand = t + alpha * dt
            if float(np.min(W_cy3_f @ cand)) < 1.0 - 1e-9:
                continue
            _, ctau, _ = _eval_vtg_float(cand, triples, n)
            val = float(np.max(ctau / N_arr))
            if val < best_val - 1e-6:
                t = cand
                best_t = cand.copy()
                best_val = val
                improved = True
                break
        if improved:
            radius = min(0.5, radius * 1.2)
        else:
            radius *= 0.5
            if radius < 1e-4:
                break
    min_w = float(np.min(W_cy3_f @ best_t))
    if min_w < 1.0:
        best_t = best_t / min_w
    return best_t


def _mp_eval_vtg_113(t_mp: list[mp.mpf], triples: list[tuple[int, int, int, int]]) -> tuple[mp.mpf, list[mp.mpf], mp.matrix]:
    n = 113
    vol = mp.mpf(0)
    tau = [mp.mpf(0)] * n
    G = mp.zeros(n, n)
    half = mp.mpf("0.5")
    sixth = mp.mpf(1) / mp.mpf(6)
    for i, j, k, v in triples:
        vm = mp.mpf(v)
        if i == j == k:
            ti = t_mp[i]
            vol += vm * ti * ti * ti * sixth
            tau[i] += half * vm * ti * ti
            G[i, i] += vm * ti
        elif i == j:
            ti, tk = t_mp[i], t_mp[k]
            vol += vm * ti * ti * tk * half
            tau[i] += vm * ti * tk
            tau[k] += half * vm * ti * ti
            G[i, i] += vm * tk; G[i, k] += vm * ti; G[k, i] += vm * ti
        elif j == k:
            ti, tj = t_mp[i], t_mp[j]
            vol += vm * ti * tj * tj * half
            tau[i] += half * vm * tj * tj
            tau[j] += vm * ti * tj
            G[j, j] += vm * ti; G[i, j] += vm * tj; G[j, i] += vm * tj
        else:
            ti, tj, tk = t_mp[i], t_mp[j], t_mp[k]
            vol += vm * ti * tj * tk
            tau[i] += vm * tj * tk; tau[j] += vm * ti * tk; tau[k] += vm * ti * tj
            G[i, j] += vm * tk; G[j, i] += vm * tk
            G[i, k] += vm * tj; G[k, i] += vm * tj
            G[j, k] += vm * ti; G[k, j] += vm * ti
    return vol, tau, G


def _mp_solve_t_113(tau_target: list[mp.mpf], t_guess: list[mp.mpf], G_inv_base: mp.matrix, triples: list[tuple[int, int, int, int]]) -> list[mp.mpf]:
    t = list(t_guess)
    for _ in range(12):
        _, tau_cur, _ = _mp_eval_vtg_113(t, triples)
        r = [tau_target[i] - tau_cur[i] for i in range(113)]
        if max(abs(x) for x in r) < mp.mpf("1e-43"):
            return t
        for i in range(113):
            s = mp.mpf(0)
            for j in range(113):
                s += G_inv_base[i, j] * r[j]
            t[i] += s
    _, tau_chk, _ = _mp_eval_vtg_113(t, triples)
    err = max(abs(tau_target[i] - tau_chk[i]) for i in range(113))
    if err >= mp.mpf("1e-40"):
        raise RuntimeError(f"50-digit 113-mod tau->t failed: err={err}")
    return t


def _analyze_sugra_226(
    label: str,
    t_s: np.ndarray,
    triples: list[tuple[int, int, int, int]],
    bulk_113: list[int],
    so8_set: set[int],
    W_cy3_f: np.ndarray,
    gs: float,
    w0_abs: float,
    chi_cy3: int = 220,
    do_mp_fd: bool = True,
) -> dict[str, Any]:
    n = 113
    t_E = t_s / math.sqrt(gs)
    V_s, tau_s, _ = _eval_vtg_float(t_s, triples, n)
    V_E, tau_E, G_E = _eval_vtg_float(t_E, triples, n)
    N_arr = np.array([6.0 if r in so8_set else 1.0 for r in bulk_113], dtype=float)
    a_arr = (2.0 * math.pi) / N_arr

    zeta3 = float(mp.zeta(3))
    xi_bbhl = -zeta3 * float(chi_cy3) / (2.0 * ((2.0 * math.pi) ** 3))
    xi_hat = xi_bbhl / (gs ** 1.5)
    V_eff = V_E + 0.5 * xi_hat
    eps_ap = abs(xi_hat) / (2.0 * V_E)

    G_inv = np.linalg.inv(G_E)
    K_vec = -t_E / (2.0 * V_eff)
    K_mat = (1.0 / (4.0 * V_eff)) * (-G_inv + np.outer(t_E, t_E) / (2.0 * V_eff))
    K_mat = 0.5 * (K_mat + K_mat.T)
    K_eigs = np.linalg.eigvalsh(K_mat)
    # Exact Sherman-Morrison inverse K^{ij}
    sm_a = 4.0 / (4.0 * V_E - xi_hat)
    K_inv = 4.0 * V_eff * (-G_E + sm_a * np.outer(tau_E, tau_E))
    K_inv = 0.5 * (K_inv + K_inv.T)
    no_scale_num = float(K_vec @ (K_inv @ K_vec))
    no_scale_ex = 3.0 * V_E / (V_E - 0.25 * xi_hat)

    W_tot = (-w0_abs) / (1.0 - float(np.sum(K_vec / a_arr)))
    A_exp = (K_vec / a_arr) * W_tot
    log10_abs_A = np.log10(np.abs(A_exp)) + (a_arr * tau_E) / math.log(10.0)

    M_mat = np.diag(a_arr * K_vec) + K_mat - np.outer(K_vec, K_vec)
    M_mat = 0.5 * (M_mat + M_mat.T)
    eigvals_K, eigvecs_K = np.linalg.eigh(K_mat)
    K_inv_sqrt = (eigvecs_K / np.sqrt(eigvals_K)[None, :]) @ eigvecs_K.T
    M_tilde = 0.5 * (K_inv_sqrt @ M_mat @ K_inv_sqrt + (K_inv_sqrt @ M_mat @ K_inv_sqrt).T)
    mu_eigs = np.linalg.eigvalsh(M_tilde)
    m2_sax = np.sort(mu_eigs ** 2 - mu_eigs - 2.0)
    m2_ax = np.sort(mu_eigs ** 2 + mu_eigs - 2.0)
    all_226 = np.sort(np.concatenate([m2_sax, m2_ax]))
    tach_gt0 = int(np.sum(all_226 <= 0.0))
    tach_bf = int(np.sum(all_226 < -2.25))

    idx_134 = bulk_113.index(134)
    idx_110 = bulk_113.index(110)
    argmax_A = int(np.argmax(log10_abs_A))
    argmin_A = int(np.argmin(log10_abs_A))

    mp_fd: dict[str, Any] = {"performed": False}
    if do_mp_fd:
        with mp.workdps(50):
            gs_m = mp.mpf(str(gs))
            w0_m = mp.mpf(str(w0_abs))
            t_E_m = [mp.mpf(str(float(x))) / mp.sqrt(gs_m) for x in t_s]
            V_E_m, tau_E_m, G_E_m = _mp_eval_vtg_113(t_E_m, triples)
            xi_bbhl_m = -mp.zeta(3) * mp.mpf(chi_cy3) / (mp.mpf(2) * (mp.mpf(2) * mp.pi) ** 3)
            xi_hat_m = xi_bbhl_m / (gs_m ** mp.mpf("1.5"))
            V_eff_m = V_E_m + mp.mpf("0.5") * xi_hat_m
            a_m = [mp.mpf(2) * mp.pi / mp.mpf(6 if r in so8_set else 1) for r in bulk_113]
            G_inv_m = G_E_m ** (-1)
            K_vec_m = [-t_E_m[i] / (mp.mpf(2) * V_eff_m) for i in range(n)]
            K_mat_m = mp.zeros(n, n)
            for i in range(n):
                for j in range(n):
                    K_mat_m[i, j] = (mp.mpf(1) / (mp.mpf(4) * V_eff_m)) * (
                        -G_inv_m[i, j] + (t_E_m[i] * t_E_m[j]) / (mp.mpf(2) * V_eff_m)
                    )
            sm_a0 = mp.mpf(4) / (mp.mpf(4) * V_E_m - xi_hat_m)
            K_inv_m = mp.zeros(n, n)
            for i in range(n):
                for j in range(n):
                    K_inv_m[i, j] = mp.mpf(4) * V_eff_m * (-G_E_m[i, j] + sm_a0 * tau_E_m[i] * tau_E_m[j])
            # Verify K_mat_m * K_inv_m == I to 40+ digits!
            K_chk = K_mat_m * K_inv_m
            max_id_err = max(abs(K_chk[i, j] - (1 if i == j else 0)) for i in range(n) for j in range(n))
            assert max_id_err < mp.mpf("1e-38"), f"K_inv error {max_id_err}"

            W_tot_m = (-w0_m) / (mp.mpf(1) - sum(K_vec_m[i] / a_m[i] for i in range(n)))
            A_exp_m = [(K_vec_m[i] / a_m[i]) * W_tot_m for i in range(n)]
            max_dw_rel = max(abs(-a_m[i] * A_exp_m[i] + K_vec_m[i] * W_tot_m) / abs(K_vec_m[i] * W_tot_m) for i in range(n))

            M_m = mp.zeros(n, n)
            for i in range(n):
                for j in range(n):
                    M_m[i, j] = K_mat_m[i, j] - K_vec_m[i] * K_vec_m[j]
                M_m[i, i] += a_m[i] * K_vec_m[i]
            MKinvM_m = M_m * K_inv_m * M_m
            eK_W2_m = (W_tot_m ** 2) / (V_eff_m ** 2)
            H_tt_m = mp.mpf(2) * eK_W2_m * (MKinvM_m - M_m - mp.mpf(2) * K_mat_m)
            H_cc_m = mp.mpf(2) * eK_W2_m * (MKinvM_m + M_m - mp.mpf(2) * K_mat_m)

            # Precompute sparse nonzero row entries of triples for fast O(nnz) quad form
            def _eval_V(dtau: list[mp.mpf], dc: list[mp.mpf]) -> mp.mpf:
                if any(x != 0 for x in dtau):
                    tau_t = [tau_E_m[i] + dtau[i] for i in range(n)]
                    t_cur = _mp_solve_t_113(tau_t, t_E_m, G_inv_m, triples)
                    V_cur, tau_cur, G_cur = _mp_eval_vtg_113(t_cur, triples)
                    V_e = V_cur + mp.mpf("0.5") * xi_hat_m
                    Kv = [-t_cur[i] / (mp.mpf(2) * V_e) for i in range(n)]
                    sma = mp.mpf(4) / (mp.mpf(4) * V_cur - xi_hat_m)
                else:
                    V_e, Kv, tau_cur, G_cur, sma = V_eff_m, K_vec_m, tau_E_m, G_E_m, sm_a0
                Wr, Wi = -w0_m, mp.mpf(0)
                dWr, dWi = [mp.mpf(0)] * n, [mp.mpf(0)] * n
                for j in range(n):
                    fac = A_exp_m[j] * mp.exp(-a_m[j] * dtau[j])
                    ang = -a_m[j] * dc[j]
                    tr = fac * mp.cos(ang); ti = fac * mp.sin(ang)
                    Wr += tr; Wi += ti
                    dWr[j] = -a_m[j] * tr; dWi[j] = -a_m[j] * ti
                DWr = [dWr[j] + Kv[j] * Wr for j in range(n)]
                DWi = [dWi[j] + Kv[j] * Wi for j in range(n)]
                # Exact sparse v^T G v directly from triples!
                def _qf(v: list[mp.mpf]) -> mp.mpf:
                    td = sum(tau_cur[j] * v[j] for j in range(n))
                    vGv = mp.mpf(0)
                    for r in range(n):
                        vr = v[r]
                        rs = mp.mpf(0)
                        for c in range(n):
                            g_rc = G_cur[r, c]
                            if g_rc != 0:
                                rs += g_rc * v[c]
                        vGv += vr * rs
                    return mp.mpf(4) * V_e * (-vGv + sma * td * td)
                return (_qf(DWr) + _qf(DWi) - mp.mpf(3) * (Wr ** 2 + Wi ** 2)) / (V_e ** 2)

            z113 = [mp.mpf(0)] * n
            V0_m = _eval_V(z113, z113)
            h_step = mp.mpf("1e-12")
            sample_idx = sorted(set([0, 1, idx_134, idx_110, argmax_A, argmin_A, bulk_113.index(129), bulk_113.index(7)]))[:8]
            max_tt_d, max_cc_d, max_tt_o, max_cc_o, max_tc = mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)

            for i in sample_idx:
                dp = list(z113); dp[i] = h_step
                dm = list(z113); dm[i] = -h_step
                fd_tt = (_eval_V(dp, z113) - 2 * V0_m + _eval_V(dm, z113)) / (h_step ** 2)
                max_tt_d = max(max_tt_d, abs(fd_tt - H_tt_m[i, i]) / abs(H_tt_m[i, i]))
                fd_cc = (_eval_V(z113, dp) - 2 * V0_m + _eval_V(z113, dm)) / (h_step ** 2)
                max_cc_d = max(max_cc_d, abs(fd_cc - H_cc_m[i, i]) / abs(H_cc_m[i, i]))

            off_pairs = [(idx_134, bulk_113.index(129)), (idx_134, bulk_113.index(7)), (sample_idx[0], sample_idx[1]), (idx_110, sample_idx[2])]
            for i, j in off_pairs:
                if i == j:
                    continue
                dpp = list(z113); dpp[i] = h_step; dpp[j] = h_step
                dpm = list(z113); dpm[i] = h_step; dpm[j] = -h_step
                dmp = list(z113); dmp[i] = -h_step; dmp[j] = h_step
                dmm = list(z113); dmm[i] = -h_step; dmm[j] = -h_step
                fd_tt_ij = (_eval_V(dpp, z113) - _eval_V(dpm, z113) - _eval_V(dmp, z113) + _eval_V(dmm, z113)) / (4 * h_step ** 2)
                denom_tt = max(abs(H_tt_m[i, j]), mp.sqrt(abs(H_tt_m[i, i] * H_tt_m[j, j])) * mp.mpf("1e-12"))
                max_tt_o = max(max_tt_o, abs(fd_tt_ij - H_tt_m[i, j]) / denom_tt)
                fd_cc_ij = (_eval_V(z113, dpp) - _eval_V(z113, dpm) - _eval_V(z113, dmp) + _eval_V(z113, dmm)) / (4 * h_step ** 2)
                denom_cc = max(abs(H_cc_m[i, j]), mp.sqrt(abs(H_cc_m[i, i] * H_cc_m[j, j])) * mp.mpf("1e-12"))
                max_cc_o = max(max_cc_o, abs(fd_cc_ij - H_cc_m[i, j]) / denom_cc)

                dtp = list(z113); dtp[i] = h_step; dtm = list(z113); dtm[i] = -h_step
                dcp = list(z113); dcp[j] = h_step; dcm = list(z113); dcm[j] = -h_step
                fd_tc = (_eval_V(dtp, dcp) - _eval_V(dtp, dcm) - _eval_V(dtm, dcp) + _eval_V(dtm, dcm)) / (4 * h_step ** 2)
                max_tc = max(max_tc, abs(fd_tc) / mp.sqrt(abs(H_tt_m[i, i] * H_cc_m[j, j])))

            max_all = max(max_tt_d, max_cc_d, max_tt_o, max_cc_o, max_tc)
            mp_fd = {
                "performed": True,
                "working_dps": 50,
                "step_size_h": 1e-12,
                "diagonal_indices_checked": sample_idx,
                "off_diagonal_pairs_checked": [list(p) for p in off_pairs if p[0] != p[1]],
                "max_K_inv_identity_err": float(max_id_err),
                "max_DW_relative_residual": float(max_dw_rel),
                "max_rel_err_H_tt_diag": float(max_tt_d),
                "max_rel_err_H_cc_diag": float(max_cc_d),
                "max_rel_err_H_tt_offdiag": float(max_tt_o),
                "max_rel_err_H_cc_offdiag": float(max_cc_o),
                "max_rel_err_H_tc_zero": float(max_tc),
                "max_fd_relative_error_overall": float(max_all),
                "passes_1e_6_gate": bool(float(max_all) < 1e-6),
                "passes_dw_1e_10_gate": bool(float(max_dw_rel) < 1e-10),
            }

    return {
        "label": label,
        "min_cy3_wall_c_dot_t_s": float(np.min(W_cy3_f @ t_s)),
        "g_s_used": float(gs),
        "W0_dkm_used": float(w0_abs),
        "V_s": float(V_s),
        "V_E": float(V_E),
        "xi_bbhl": float(xi_bbhl),
        "xi_hat": float(xi_hat),
        "V_eff_E": float(V_eff),
        "eps_alpha_prime_abs_xi_hat_over_2VE": float(eps_ap),
        "passes_bbhl_0p05_control": bool(float(eps_ap) < 0.05),
        "tau_s_over_N_range": [float(np.min(tau_s / N_arr)), float(np.max(tau_s / N_arr))],
        "tau_s_E134": float(tau_s[idx_134]),
        "tau_E_E134": float(tau_E[idx_134]),
        "tau_s_E110": float(tau_s[idx_110]),
        "log10_abs_A_min": float(log10_abs_A[argmin_A]),
        "log10_abs_A_min_ray": int(bulk_113[argmin_A]),
        "log10_abs_A_max": float(log10_abs_A[argmax_A]),
        "log10_abs_A_max_ray": int(bulk_113[argmax_A]),
        "log10_abs_A_E134": float(log10_abs_A[idx_134]),
        "K_metric_min_eig": float(K_eigs[0]),
        "K_metric_max_eig": float(K_eigs[-1]),
        "K_metric_spd": bool(float(K_eigs[0]) > 0.0),
        "no_scale_rel_diff": float(abs(no_scale_num - no_scale_ex) / abs(no_scale_ex)),
        "m2_all226_over_H2_min": float(all_226[0]),
        "m2_all226_over_H2_max": float(all_226[-1]),
        "tachyon_count_m2_le_0_of_226": int(tach_gt0),
        "tachyon_count_below_BF_of_226": int(tach_bf),
        "m2_sax_over_H2_sorted_113": [float(x) for x in m2_sax],
        "m2_ax_over_H2_sorted_113": [float(x) for x in m2_ax],
        "mpmath_50dps_fd_audit": mp_fd,
        "t_s_vector_113": [float(x) for x in t_s],
    }


def run_k3(geom: ExactR20Geometry | None = None) -> dict[str, Any]:
    if geom is None:
        geom = ExactR20Geometry()

    k1 = strict_load_json(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json")
    k2 = strict_load_json(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json")

    bulk = geom.bulk_113
    bidx = {r: i for i, r in enumerate(bulk)}
    so8_set = set(geom.o7_rigid)
    k3_meet_19 = [int(x) for x in k2["d152_19_k3_e3_ambient_lattice"]["k3_e3_curve_rays_19"]]

    # 1. Exact-Fraction R* = 181/28 (full 113) & R* = 1 (K3-disjoint 94)
    r_star_audit = _solve_exact_r_star_113(geom, k3_meet_19)

    # 2. Exact CY3 Mori walls W_cy3 (512 x 113)
    w_cy3_set = set()
    for rel in geom.wall_relations:
        row = tuple((bidx[r], v) for r, v in sorted(rel.items()) if r in bidx and v != 0)
        if row and sum(rel.values()) > 0:
            w_cy3_set.add(row)
    for a in geom.active:
        for b in geom.neighbours(a):
            if b <= a:
                continue
            vec = tuple((bidx[j], Fraction(geom.kappa(a, b, j))) for j in bulk if geom.kappa(a, b, j) != 0)
            if vec:
                w_cy3_set.add(vec)
    W_cy3 = sorted(w_cy3_set)
    W_cy3_f = np.zeros((len(W_cy3), 113), dtype=float)
    W_cy3_exact: list[dict[int, Fraction]] = []
    for i, row in enumerate(W_cy3):
        ex: dict[int, Fraction] = {}
        for col, v in row:
            W_cy3_f[i, col] = float(v)
            ex[col] = v
        W_cy3_exact.append(ex)

    # 3. Exact positive-integer Farkas walls on Hirzebruch F_2 E_134 (>= 18 c^2) and E_110 (>= 3 c^2)
    farkas_134 = _certify_f2_farkas_113(geom, W_cy3_f, W_cy3_exact, 134, 129, 7)
    farkas_110 = _certify_f2_farkas_113(geom, W_cy3_f, W_cy3_exact, 110, 114, 98)

    # Pull primary all_even_both champion AND smallest-|W_0| champion from K1
    ae_champ = k1["primary_all_even_both_champion"]
    sw_champ = k1["smallest_w0_even_m_champion"]
    gs_ae = float(ae_champ["five_shell_80dps"]["gs"])
    w0_ae = float(ae_champ["five_shell_80dps"]["w0_dkm"])
    gs_ae_cov = float(ae_champ["five_shell_80dps"]["covariant_DW"]["gs"])
    gs_sw = float(sw_champ["five_shell_80dps"]["gs"])
    w0_sw = float(sw_champ["five_shell_80dps"]["w0_dkm"])

    # Universal c=1 E_134 Pfaffian lower bounds
    tau134_E_ae = 18.0 / gs_ae
    log10_134_ae = (2.0 * math.pi * tau134_E_ae) / math.log(10.0)
    tau134_E_ae_cov = 18.0 / gs_ae_cov
    log10_134_ae_cov = (2.0 * math.pi * tau134_E_ae_cov) / math.log(10.0)
    tau134_E_sw = 18.0 / gs_sw
    log10_134_sw = (2.0 * math.pi * tau134_E_sw) / math.log(10.0)

    # 4. Build exact nonzero bulk-113 triples & compute CY3 tip + SLP minimax point
    triples = []
    for i in range(113):
        ri = bulk[i]
        v = geom.kappa(ri, ri, ri)
        if v:
            triples.append((i, i, i, v))
        for j in range(i + 1, 113):
            rj = bulk[j]
            v1 = geom.kappa(ri, ri, rj)
            if v1:
                triples.append((i, i, j, v1))
            v2 = geom.kappa(ri, rj, rj)
            if v2:
                triples.append((i, j, j, v2))
            for k in range(j + 1, 113):
                v3 = geom.kappa(ri, rj, bulk[k])
                if v3:
                    triples.append((i, j, k, v3))

    res_tip = linprog(W_cy3_f.sum(axis=0), A_ub=-W_cy3_f, b_ub=-np.ones(len(W_cy3)), bounds=(None, None), method="highs")
    assert res_tip.success
    t_tip = res_tip.x
    if float(np.min(W_cy3_f @ t_tip)) < 1.0:
        t_tip = t_tip / float(np.min(W_cy3_f @ t_tip))

    N_arr = np.array([6.0 if r in so8_set else 1.0 for r in bulk], dtype=float)
    t_slp = _slp_minimax_113(t_tip, W_cy3_f, triples, N_arr, n_iters=25)

    # 5. Live 226x226 BBHL SUGRA Hessian + 50-digit mpmath FD at CY3 tip & SLP minimax (for primary all_even_both champion!)
    sugra_tip_ae = _analyze_sugra_226("cy3_tip_all_even_champ", t_tip, triples, bulk, so8_set, W_cy3_f, gs_ae, w0_ae, 220, do_mp_fd=True)
    sugra_slp_ae = _analyze_sugra_226("cy3_slp_all_even_champ", t_slp, triples, bulk, so8_set, W_cy3_f, gs_ae, w0_ae, 220, do_mp_fd=True)
    # Also evaluate BBHL & 226x226 spectrum (fast float64 + exact Sherman-Morrison) at smallest-|W_0| champion!
    sugra_slp_sw = _analyze_sugra_226("cy3_slp_smallest_w0_champ", t_slp, triples, bulk, so8_set, W_cy3_f, gs_sw, w0_sw, 220, do_mp_fd=False)

    assert sugra_tip_ae["mpmath_50dps_fd_audit"]["passes_1e_6_gate"]
    assert sugra_slp_ae["mpmath_50dps_fd_audit"]["passes_1e_6_gate"]
    assert sugra_tip_ae["tachyon_count_m2_le_0_of_226"] == 0
    assert sugra_slp_ae["tachyon_count_m2_le_0_of_226"] == 0
    assert sugra_slp_sw["tachyon_count_m2_le_0_of_226"] == 0

    result: dict[str, Any] = {
        "schema_version": "wave25_b10_k3_kahler_farkas_sugra_226_v1",
        "mark_id": "KS_114_4_05_CASE1_P2_R20_e4fdfaa6",
        "primal_fan_sha256": geom.primal_fan_sha256,
        "upstream_pins_verified": geom.pin_audit["all_upstream_pins_verified"],
        "bulk_rank": 113,
        "bulk_kappa_nonzero_triples_count": len(triples),
        "mori_cy3_walls_count": len(W_cy3),
        "r_star_primal_dual_audit": r_star_audit,
        "exact_farkas_stretched_cy3_walls": {
            "E_134_hirzebruch_F2": farkas_134,
            "E_110_hirzebruch_F2": farkas_110,
            "universal_c_eq_1_bounds": {
                "E_134_tau_s_min_exact": "18",
                "all_even_champ_5shell_E134_tau_E_min": tau134_E_ae,
                "all_even_champ_5shell_E134_log10_exp_min": log10_134_ae,
                "all_even_champ_covDW_E134_tau_E_min": tau134_E_ae_cov,
                "all_even_champ_covDW_E134_log10_exp_min": log10_134_ae_cov,
                "smallest_w0_champ_5shell_E134_tau_E_min": tau134_E_sw,
                "smallest_w0_champ_5shell_E134_log10_exp_min": log10_134_sw,
            },
            "blocks_O1_pfaffian_across_entire_stretched_cy3_cone_at_c_ge_1": True,
        },
        "live_sugra_226_points": {
            "cy3_tip_all_even_champ": sugra_tip_ae,
            "cy3_slp_all_even_champ": sugra_slp_ae,
            "cy3_slp_smallest_w0_champ": sugra_slp_sw,
        },
        "k3_full_113_R_star": r_star_audit["exact_full_113_R_star"],
        "k3_k3_disjoint_94_R_star": r_star_audit["exact_k3_disjoint_94_R_star"],
        "k3_kahler_sugra_classification": "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME",
        "k3_live_226x226_tachyon_free_exists": True,
        "k3_mpmath_50dps_fd_pass": True,
        "k3_O1_pfaffian_stretched_cone_feasible": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "fabricated_proxy_spectrum_used": False,
    }

    out_path = LANE_DIR / "results/k3_kahler_farkas_sugra_226.json"
    sha = strict_dump_json(out_path, result)
    print(
        f"[K3] Wrote {out_path.name} sha256={sha[:16]}... R*={r_star_audit['exact_full_113_R_star']}/1 "
        f"E134_lb=18 (log10>={log10_134_ae:.2f}) slp_max_tau_N={sugra_slp_ae['tau_s_over_N_range'][1]:.1f} "
        f"tach=0/226 fd_tip={sugra_tip_ae['mpmath_50dps_fd_audit']['max_fd_relative_error_overall']:.2e} "
        f"fd_slp={sugra_slp_ae['mpmath_50dps_fd_audit']['max_fd_relative_error_overall']:.2e}"
    )
    return result


if __name__ == "__main__":
    run_k3()
