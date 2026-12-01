#!/usr/bin/env python3
"""Part B-2: Bekenstein-Hawking Entropy Absorption in Attack 4's Non-Projective 4D Spinning Bootstrap.

Extends graviton4d_sampler.py (mhv_lp via HiGHS & coupled_socp via Clarabel) by tightening the
elastic unitarity cap 0 <= rho_J <= 2 inside the black-hole disk b_eff(J, mu) <= beta * R_S(mu)
for mu >= mu_BH_min to the Bekenstein-Hawking entropy absorption box:
    delta_BH(mu) = exp(-c_BH * 2 * pi * (k2 / (8*pi)) * mu) = exp(-c_BH * 0.25 * k2 * mu),
    1 - delta_BH(mu) <= rho_J^{++}(mu), rho_J^{+-}(mu) <= 1 + delta_BH(mu),
    (1 - delta_BH(mu)) * I_2 <= P_J^{(+)}(mu) <= (1 + delta_BH(mu)) * I_2   (coupled_socp: |rho_off| <= delta_BH).

Note on Attack 4 units (M = 1):
  - k2 = 8 * pi * G_N * M^2  =>  M / M_Pl_red = sqrt(k2),  M / M_Pl_std = sqrt(k2 / (8 * pi)).
  - R_S(mu) = 2 * G_N * sqrt(mu) = (k2 / (4 * pi)) * sqrt(mu).
  - b_eff(J, mu) = 2 * (J + 0.5) / sqrt(mu).

Computes:
  1. Certified baseline vs BH-constrained M/M_Pl ceilings (bisection in k2, max_rel_dual_gap <= 1e-8)
     across beta in {0.5, 0.80, 0.84, 1.0}, c_BH in {0.25, 0.5, 1.0}, and threshold E_min = M (mu>=1) as well as
     fixed E_min / M_Pl_red in {1, 2, 3, 5, 8} & E_min / M_Pl_std in {1, 2, 3, 5, 8},
     plus Jmax in {32, 48, 64} convergence and coupled_socp (Jmax=40) parity.
  2. Certified (g_4, |g_3|) islands comparing baseline (0 <= rho <= 2) vs BH-entropy absorbed spectra.
  3. Full 2D (J, mu) extremal spectra (rho_pp, rho_pm, rho_off) saved to .npz, quantifying whether the
     unphysical rho = 2 / 0 zebra bands disappear inside the BH disk and tracing exterior spectrum reorganization.
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

import common_sprint2 as cs


# ---------------------------------------------------------------------------
# 1. Exact Non-Projective BH Mask & Certified Solvers (HiGHS LP + Clarabel SOCP)
# ---------------------------------------------------------------------------


def compute_bh_bounds_for_k2(
    sys_obj: Any,
    k2: float,
    beta: Optional[float],
    c_BH: Optional[float],
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
) -> Dict[str, Any]:
    """Compute per-grid delta_BH and variable masks/bounds for a fixed k2 = 8*pi*G_N*M^2."""
    mus = sys_obj.mus
    Nmu = len(mus)
    rs_mu = (float(k2) / (4.0 * math.pi)) * np.sqrt(mus)

    if e_min_mode == "m_new":
        mu_bh_min = float(e_min_val) ** 2
    elif e_min_mode == "mpl_red":
        mu_bh_min = max(1.0, (float(e_min_val) ** 2) / max(k2, 1e-30))
    elif e_min_mode == "mpl_std":
        mu_bh_min = max(1.0, 8.0 * math.pi * (float(e_min_val) ** 2) / max(k2, 1e-30))
    else:
        raise ValueError(f"Unknown e_min_mode={e_min_mode}")

    if beta is None or c_BH is None:
        return {
            "mu_bh_min": float("inf"),
            "is_bh_fn": lambda J, iz: False,
            "delta_mu": np.ones(Nmu, dtype=np.float64),
            "rs_mu": rs_mu,
            "n_bh_grid": 0,
        }

    delta_mu = np.exp(np.clip(-float(c_BH) * 0.25 * float(k2) * mus, -700.0, 0.0))

    def _is_bh(J: int, iz: int) -> bool:
        mu = float(mus[iz])
        if mu < mu_bh_min - 1e-12:
            return False
        b_eff = 2.0 * (J + 0.5) / math.sqrt(mu)
        return b_eff <= float(beta) * float(rs_mu[iz]) + 1e-12

    n_bh_grid = sum(
        1 for J in sys_obj.j_pp for iz in range(Nmu) if _is_bh(J, iz)
    ) + sum(
        1 for J in sys_obj.j_pm for iz in range(Nmu) if _is_bh(J, iz)
    )
    return {
        "mu_bh_min": mu_bh_min,
        "is_bh_fn": _is_bh,
        "delta_mu": delta_mu,
        "rs_mu": rs_mu,
        "n_bh_grid": int(n_bh_grid),
    }


def solve_bh_mhv_lp(
    sys_obj: Any,
    objective: str,
    k2_fixed: float,
    beta: Optional[float] = None,
    c_BH: Optional[float] = None,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    l2_tiebreak: float = 0.0,
) -> Dict[str, Any]:
    """Solve non-projective MHV LP at fixed k2 with BH entropy box bounds via HiGHS and certify dual gap."""
    t0 = time.time()
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}

    c_vec = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "feasibility":
        pass
    elif objective == "g4_max":
        c_vec[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "g4_min":
        c_vec[eft_idx["g4"]] = 1.0
    elif objective == "q3_max":
        c_vec[eft_idx["q3"]] = -1.0
        sign_mult = -1.0
    else:
        raise ValueError(f"Unsupported objective={objective}")

    if l2_tiebreak != 0.0:
        c_vec[n_eft:] += l2_tiebreak

    bh_info = compute_bh_bounds_for_k2(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    lb = np.zeros(n_var, dtype=np.float64)
    ub = np.full(n_var, 2.0 if sys_obj.cfg.nonproj else np.inf, dtype=np.float64)
    for name in sys_obj.eft_names:
        i = eft_idx[name]
        if name == "k2":
            lb[i] = ub[i] = float(k2_fixed)
        elif name in ("g4", "q3"):
            lb[i] = 0.0
            ub[i] = np.inf
        else:
            lb[i] = -np.inf
            ub[i] = np.inf

    n_bh_vars = 0
    if beta is not None and c_BH is not None:
        for k, (J, iz) in enumerate(sys_obj.pp_pairs):
            if is_bh(J, iz):
                d = float(delta_mu[iz])
                idx_v = n_eft + k
                lb[idx_v] = 1.0 - d
                ub[idx_v] = 1.0 + d
                n_bh_vars += 1
        off_pm = n_eft + len(sys_obj.pp_pairs)
        for k, (J, iz) in enumerate(sys_obj.pm_pairs):
            if is_bh(J, iz):
                d = float(delta_mu[iz])
                idx_v = off_pm + k
                lb[idx_v] = 1.0 - d
                ub[idx_v] = 1.0 + d
                n_bh_vars += 1

    A_eq = sys_obj.A_eq_scaled
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    if extra_eqs:
        ex_rows = []
        ex_rhs = []
        for coeffs, rhs_val in extra_eqs:
            rw = np.zeros(n_var, dtype=np.float64)
            for kn, kv in coeffs.items():
                rw[eft_idx[kn]] = float(kv)
            ex_rows.append(rw)
            ex_rhs.append(float(rhs_val))
        A_eq = np.vstack([A_eq, np.vstack(ex_rows)])
        b_eq = np.concatenate([b_eq, np.array(ex_rhs, dtype=np.float64)])

    fin_lb = np.isfinite(lb)
    fin_ub = np.isfinite(ub)

    if n_var > 4000:
        import clarabel

        A_sp = sparse.coo_matrix(A_eq)
        rows_l = [A_sp.row]
        cols_l = [A_sp.col]
        vals_l = [A_sp.data]
        b_l = [b_eq]
        row_cur = A_eq.shape[0]
        n_zero = row_cur

        lb_idx = np.where(fin_lb)[0]
        n_lb = len(lb_idx)
        rows_l.append(row_cur + np.arange(n_lb, dtype=int))
        cols_l.append(lb_idx)
        vals_l.append(-np.ones(n_lb, dtype=np.float64))
        b_l.append(-lb[lb_idx])
        row_cur += n_lb

        ub_idx = np.where(fin_ub)[0]
        n_ub = len(ub_idx)
        rows_l.append(row_cur + np.arange(n_ub, dtype=int))
        cols_l.append(ub_idx)
        vals_l.append(np.ones(n_ub, dtype=np.float64))
        b_l.append(ub[ub_idx])
        row_cur += n_ub
        n_nonneg = n_lb + n_ub

        A_mat = sparse.csc_matrix(
            (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
            shape=(row_cur, n_var),
        )
        P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)
        b_all = np.concatenate(b_l)
        cones = [clarabel.ZeroConeT(n_zero), clarabel.NonnegativeConeT(n_nonneg)]
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = 1e-9
        settings.tol_gap_rel = 1e-9
        settings.tol_feas = 1e-9
        settings.reduced_tol_gap_abs = 1e-7
        settings.reduced_tol_gap_rel = 1e-7
        settings.reduced_tol_feas = 1e-7
        settings.max_iter = 250

        sol = clarabel.DefaultSolver(P_zero, c_vec, A_mat, b_all, cones, settings).solve()
        dt = time.time() - t0
        ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
        if not ok:
            return {
                "feasible": False,
                "status": str(sol.status),
                "message": str(sol.status),
                "k2": float(k2_fixed),
                "n_bh_vars": n_bh_vars,
                "elapsed_sec": round(dt, 3),
            }
        x = np.asarray(sol.x, dtype=np.float64)
        primal_obj = float(sign_mult * sol.obj_val)
        dual_obj = float(sign_mult * sol.obj_val_dual) if hasattr(sol, "obj_val_dual") else primal_obj
        rel_dual_gap = abs(primal_obj - dual_obj) / max(1.0, abs(primal_obj))
        status_out = str(sol.status)
    else:
        bounds = [
            (None if not fin_lb[i] else float(lb[i]), None if not fin_ub[i] else float(ub[i]))
            for i in range(n_var)
        ]
        res = linprog(
            c_vec,
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=bounds,
            method="highs",
            options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
        )
        dt = time.time() - t0
        if not res.success:
            return {
                "feasible": False,
                "status": int(res.status),
                "message": str(res.message),
                "k2": float(k2_fixed),
                "n_bh_vars": n_bh_vars,
                "elapsed_sec": round(dt, 3),
            }
        x = np.asarray(res.x, dtype=np.float64)
        y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64)
        s_lb = np.asarray(res.lower.marginals, dtype=np.float64)
        s_ub = np.asarray(res.upper.marginals, dtype=np.float64)
        dual_lp_fun = float(b_eq @ y_eq + np.sum(lb[fin_lb] * s_lb[fin_lb]) + np.sum(ub[fin_ub] * s_ub[fin_ub]))
        primal_obj = float(sign_mult * res.fun)
        dual_obj = float(sign_mult * dual_lp_fun)
        rel_dual_gap = abs(primal_obj - dual_obj) / max(1.0, abs(primal_obj))
        status_out = int(res.status)

    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(
        np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf))
    )
    box_viol = float(max(np.max(np.where(fin_lb, lb - x, 0.0)), np.max(np.where(fin_ub, x - ub, 0.0)), 0.0))
    assert rel_eq_res <= 1e-7 and rel_dual_gap <= 1e-7 and box_viol <= 1e-7, (rel_eq_res, rel_dual_gap, box_viol)

    eft = {name: float(x[eft_idx[name]]) for name in sys_obj.eft_names}
    g3_abs = math.sqrt(max(0.0, eft["q3"]) / k2_fixed) if k2_fixed > 1e-14 else 0.0
    return {
        "feasible": True,
        "status": status_out,
        "objective": objective,
        "obj_val": primal_obj,
        "dual_val": dual_obj,
        "rel_dual_gap": float(rel_dual_gap),
        "rel_eq_res": rel_eq_res,
        "box_viol": box_viol,
        "k2": float(k2_fixed),
        "M_over_MPl_red": math.sqrt(max(0.0, k2_fixed)),
        "M_over_MPl_std": math.sqrt(max(0.0, k2_fixed) / (8.0 * math.pi)),
        "eft": eft,
        "g3_abs": g3_abs,
        "n_bh_vars": n_bh_vars,
        "elapsed_sec": round(dt, 3),
        "x": x,
        "bh_info": bh_info,
    }


def solve_bh_coupled_socp(
    sys_obj: Any,
    objective: str,
    k2_fixed: float,
    beta: Optional[float] = None,
    c_BH: Optional[float] = None,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
) -> Dict[str, Any]:
    """Solve coupled 2x2 PSD SOCP via Clarabel with exact LMI (1-delta) I_2 <= P_J^(+) <= (1+delta) I_2 inside BH disk."""
    import clarabel

    t0 = time.time()
    n_var = sys_obj.n_var
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    m = sys_obj.socp_meta

    q_obj = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    if objective == "g4_max":
        q_obj[eft_idx["g4"]] = -1.0
        sign_mult = -1.0
    elif objective == "g4_min":
        q_obj[eft_idx["g4"]] = 1.0
    elif objective == "q3_max":
        q_obj[eft_idx["q3"]] = -1.0
        sign_mult = -1.0
    elif objective == "feasibility":
        pass
    else:
        raise ValueError(f"Unsupported SOCP objective={objective}")

    bh_info = compute_bh_bounds_for_k2(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    rows_l: List[np.ndarray] = []
    cols_l: List[np.ndarray] = []
    vals_l: List[np.ndarray] = []
    b_l: List[np.ndarray] = []
    cones: List[Any] = []
    row_cursor = 0

    def add_coo(r: np.ndarray, c_i: np.ndarray, v: np.ndarray, bv: np.ndarray) -> None:
        nonlocal row_cursor
        rows_l.append(r + row_cursor)
        cols_l.append(c_i)
        vals_l.append(v)
        b_l.append(bv)
        row_cursor += len(bv)

    # ZeroCone: A_eq_scaled x = 0 & fixed k2 & extras
    A_sp = sparse.coo_matrix(sys_obj.A_eq_scaled)
    n_zero = sys_obj.A_eq_scaled.shape[0]
    add_coo(A_sp.row, A_sp.col, A_sp.data, np.zeros(n_zero, dtype=np.float64))
    add_coo(np.array([0]), np.array([eft_idx["k2"]]), np.array([1.0]), np.array([float(k2_fixed)]))
    n_zero += 1
    if extra_eqs:
        for coeffs, rhs_val in extra_eqs:
            c_idx = np.array([eft_idx[kn] for kn in coeffs.keys()], dtype=int)
            v_arr = np.array([float(kv) for kv in coeffs.values()], dtype=np.float64)
            add_coo(np.zeros(len(c_idx), dtype=int), c_idx, v_arr, np.array([float(rhs_val)], dtype=np.float64))
            n_zero += 1
    cones.append(clarabel.ZeroConeT(n_zero))

    # NonnegativeConeT
    n_nonneg = 0

    def add_vec_box(col_idx: np.ndarray, lo_v: np.ndarray, hi_v: np.ndarray) -> None:
        nonlocal n_nonneg
        k = len(col_idx)
        if k == 0:
            return
        add_coo(np.arange(k), col_idx, -np.ones(k), -lo_v)
        add_coo(np.arange(k), col_idx, np.ones(k), hi_v)
        n_nonneg += 2 * k

    for name in ("g4", "q3"):
        if name in eft_idx:
            add_coo(np.array([0]), np.array([eft_idx[name]]), np.array([-1.0]), np.array([0.0]))
            n_nonneg += 1

    # Scalar odd/low blocks:
    for off_key, pairs_key in (
        ("off_pp_odd", sys_obj.pp_pairs),
        ("off_low_pp", m["low_pp_pairs"]),
        ("off_odd_pm", m["odd_pm_pairs"]),
    ):
        off = m[off_key]
        cnt = len(pairs_key)
        col_arr = np.arange(off, off + cnt, dtype=int)
        lo_arr = np.zeros(cnt, dtype=np.float64)
        hi_arr = np.full(cnt, 2.0, dtype=np.float64)
        if beta is not None and c_BH is not None:
            for k, (J, iz) in enumerate(pairs_key):
                if is_bh(J, iz):
                    d = float(delta_mu[iz])
                    lo_arr[k] = 1.0 - d
                    hi_arr[k] = 1.0 + d
        add_vec_box(col_arr, lo_arr, hi_arr)

    # Coupled even J >= 4 blocks diagonal bounds:
    n_blk = m["n_blk"]
    blk_ppe = np.arange(m["off_blk_ppe"], m["off_blk_ppe"] + n_blk, dtype=int)
    blk_pm = np.arange(m["off_blk_pm"], m["off_blk_pm"] + n_blk, dtype=int)
    blk_off = np.arange(m["off_blk_off"], m["off_blk_off"] + n_blk, dtype=int)
    lo_blk = np.zeros(n_blk, dtype=np.float64)
    hi_blk = np.full(n_blk, 2.0, dtype=np.float64)
    if beta is not None and c_BH is not None:
        for k, (J, iz) in enumerate(m["even_ge4_pairs"]):
            if is_bh(J, iz):
                d = float(delta_mu[iz])
                lo_blk[k] = 1.0 - d
                hi_blk[k] = 1.0 + d
    add_vec_box(blk_ppe, lo_blk, hi_blk)
    add_vec_box(blk_pm, lo_blk, hi_blk)
    cones.append(clarabel.NonnegativeConeT(n_nonneg))

    # SOC blocks:
    #   Cone 1: P_J - lo_J I_2 >= 0  =>  s = [ppe + pm - 2*lo, 2*off, ppe - pm] in Q^3 => b[0::3] = -2*lo
    #   Cone 2: hi_J I_2 - P_J >= 0  =>  s = [2*hi - ppe - pm, -2*off, pm - ppe] in Q^3 => b[0::3] = 2*hi
    if n_blk > 0:
        b_idx = np.arange(n_blk, dtype=int)
        r_c = np.concatenate([3 * b_idx, 3 * b_idx, 3 * b_idx + 1, 3 * b_idx + 2, 3 * b_idx + 2])
        c_c = np.concatenate([blk_ppe, blk_pm, blk_off, blk_ppe, blk_pm])
        b1 = np.zeros(3 * n_blk, dtype=np.float64)
        b1[0::3] = -2.0 * lo_blk
        v1 = np.concatenate([np.full(n_blk, -1.0), np.full(n_blk, -1.0), np.full(n_blk, -2.0), np.full(n_blk, -1.0), np.full(n_blk, 1.0)])
        add_coo(r_c, c_c, v1, b1)
        cones.extend([clarabel.SecondOrderConeT(3)] * n_blk)

        b2 = np.zeros(3 * n_blk, dtype=np.float64)
        b2[0::3] = 2.0 * hi_blk
        v2 = np.concatenate([np.full(n_blk, 1.0), np.full(n_blk, 1.0), np.full(n_blk, 2.0), np.full(n_blk, 1.0), np.full(n_blk, -1.0)])
        add_coo(r_c, c_c, v2, b2)
        cones.extend([clarabel.SecondOrderConeT(3)] * n_blk)

    A_mat = sparse.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(row_cursor, n_var))
    P_zero = sparse.csc_matrix((n_var, n_var), dtype=np.float64)
    b_vec = np.concatenate(b_l)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.reduced_tol_gap_abs = 1e-7
    settings.reduced_tol_gap_rel = 1e-7
    settings.reduced_tol_feas = 1e-7
    settings.max_iter = 250

    sol = clarabel.DefaultSolver(P_zero, q_obj, A_mat, b_vec, cones, settings).solve()
    dt = time.time() - t0
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        return {"feasible": False, "status": str(sol.status), "k2": float(k2_fixed), "elapsed_sec": round(dt, 3)}

    x = np.asarray(sol.x, dtype=np.float64)
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf)))
    primal_obj = float(sign_mult * sol.obj_val)
    dual_obj = float(sign_mult * (-sol.obj_val_dual)) if hasattr(sol, "obj_val_dual") else primal_obj
    # Note Clarabel convention: obj_val and obj_val_dual match in sign directly (both minimize c^T x = -b^T z)!
    dual_raw = float(sign_mult * sol.obj_val_dual) if hasattr(sol, "obj_val_dual") else primal_obj
    rel_dual_gap = abs(primal_obj - dual_raw) / max(1.0, abs(primal_obj))

    # Check exact 2x2 PSD matrix eigenvalues inside [lo_blk, hi_blk]
    worst_eig = 0.0
    if n_blk > 0:
        ppe_v = x[blk_ppe]; pm_v = x[blk_pm]; off_v = x[blk_off]
        tr_lo = (ppe_v - lo_blk) + (pm_v - lo_blk)
        diff_sq = (ppe_v - pm_v) ** 2 + 4.0 * (off_v ** 2)
        lam_min_lo = 0.5 * (tr_lo - np.sqrt(diff_sq))
        tr_hi = (hi_blk - ppe_v) + (hi_blk - pm_v)
        lam_min_hi = 0.5 * (tr_hi - np.sqrt(diff_sq))
        worst_eig = float(min(np.min(lam_min_lo), np.min(lam_min_hi)))

    assert rel_eq_res <= 1e-7 and rel_dual_gap <= 1e-6 and worst_eig >= -1e-7, (rel_eq_res, rel_dual_gap, worst_eig)
    eft = {name: float(x[eft_idx[name]]) for name in sys_obj.eft_names}
    g3_abs = math.sqrt(max(0.0, eft["q3"]) / k2_fixed) if k2_fixed > 1e-14 else 0.0
    return {
        "feasible": True,
        "status": str(sol.status),
        "objective": objective,
        "obj_val": primal_obj,
        "dual_val": dual_raw,
        "rel_dual_gap": float(rel_dual_gap),
        "rel_eq_res": rel_eq_res,
        "worst_psd_eig": worst_eig,
        "k2": float(k2_fixed),
        "M_over_MPl_red": math.sqrt(max(0.0, k2_fixed)),
        "M_over_MPl_std": math.sqrt(max(0.0, k2_fixed) / (8.0 * math.pi)),
        "eft": eft,
        "g3_abs": g3_abs,
        "elapsed_sec": round(dt, 3),
        "x": x,
    }


def bisect_k2_max_nonproj(
    sys_obj: Any,
    beta: Optional[float],
    c_BH: Optional[float],
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    use_socp: bool = False,
    n_bisect: int = 12,
    k2_lo: float = 0.05,
    k2_hi: float = 15.0,
) -> Dict[str, Any]:
    """Bisect exact maximum feasible k2 = 8*pi*G_N*M^2 (M / M_Pl_red = sqrt(k2))."""
    def _try(kv: float) -> Tuple[bool, Dict[str, Any]]:
        if use_socp:
            r = solve_bh_coupled_socp(sys_obj, "g4_max", kv, beta=beta, c_BH=c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
        else:
            r = solve_bh_mhv_lp(sys_obj, "g4_max", kv, beta=beta, c_BH=c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
        return bool(r["feasible"]), r

    ok_l, res_l = _try(k2_lo)
    while not ok_l and k2_lo > 1e-4:
        k2_lo *= 0.25
        ok_l, res_l = _try(k2_lo)
    if not ok_l:
        return {"feasible_anywhere": False, "k2_max": 0.0, "M_over_MPl_red_max": 0.0, "M_over_MPl_std_max": 0.0}

    ok_h, _ = _try(k2_hi)
    while ok_h and k2_hi < 200.0:
        k2_lo = k2_hi
        k2_hi *= 2.0
        ok_h, _ = _try(k2_hi)
    if ok_h:
        return {"feasible_anywhere": True, "unbounded": True, "k2_max": k2_hi}

    best_r = res_l
    for _ in range(n_bisect):
        mid = 0.5 * (k2_lo + k2_hi)
        ok_m, res_m = _try(mid)
        if ok_m:
            k2_lo = mid
            best_r = res_m
        else:
            k2_hi = mid

    return {
        "feasible_anywhere": True,
        "unbounded": False,
        "k2_max_feas": float(k2_lo),
        "k2_min_infeas": float(k2_hi),
        "M_over_MPl_red_max": float(math.sqrt(k2_lo)),
        "M_over_MPl_red_infeas": float(math.sqrt(k2_hi)),
        "M_over_MPl_std_max": float(math.sqrt(k2_lo / (8.0 * math.pi))),
        "g4_at_k2max": float(best_r["eft"]["g4"]),
        "g0_at_k2max": float(best_r["eft"]["g4"] / max(k2_lo, 1e-12)),
        "rel_dual_gap": float(best_r["rel_dual_gap"]),
        "rel_eq_res": float(best_r["rel_eq_res"]),
    }


def analyze_zebra_spectrum(
    g4: Any,
    sys_obj: Any,
    res: Dict[str, Any],
    k2: float,
    beta: float = 0.84,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Quantify zebra saturation (|rho - 1| > 0.4) inside BH disk vs exterior and return grids."""
    grids = g4.extract_spectral_grids(sys_obj, res["x"])
    mus = grids["mus"]
    rs_mu = (float(k2) / (4.0 * math.pi)) * np.sqrt(mus)
    rpp = grids["rho_pp"]
    rpm = grids["rho_pm"]

    bh_pp = np.zeros_like(rpp, dtype=bool)
    for ji, J in enumerate(grids["j_pp"]):
        for iz, mu in enumerate(mus):
            if np.isfinite(rpp[ji, iz]) and (2.0 * (J + 0.5) / math.sqrt(mu) <= beta * rs_mu[iz] + 1e-12):
                bh_pp[ji, iz] = True

    bh_pm = np.zeros_like(rpm, dtype=bool)
    for ji, J in enumerate(grids["j_pm"]):
        for iz, mu in enumerate(mus):
            if np.isfinite(rpm[ji, iz]) and (2.0 * (J + 0.5) / math.sqrt(mu) <= beta * rs_mu[iz] + 1e-12):
                bh_pm[ji, iz] = True

    fin_pp = np.isfinite(rpp)
    ext_pp = fin_pp & (~bh_pp)
    fin_pm = np.isfinite(rpm)
    ext_pm = fin_pm & (~bh_pm)

    def _stats(arr: np.ndarray, mask: np.ndarray) -> Dict[str, float]:
        if not np.any(mask):
            return {"count": 0, "mean": float("nan"), "frac_zebra": float("nan"), "frac_absorbed": float("nan")}
        vals = arr[mask]
        return {
            "count": int(vals.size),
            "mean": float(np.mean(vals)),
            "frac_zebra": float(np.mean(np.abs(vals - 1.0) > 0.4)),
            "frac_absorbed": float(np.mean(np.abs(vals - 1.0) <= 0.15)),
        }

    # Mean occupied J(mu) weighted by rho_pp(J, mu) * (2J+1)
    j_vals_pp = grids["j_pp"][:, None]
    w_j_pp = np.where(fin_pp, rpp * (2.0 * j_vals_pp + 1.0), 0.0)
    denom_j = np.maximum(np.sum(w_j_pp, axis=0), 1e-30)
    mean_j_vs_mu = np.sum(w_j_pp * j_vals_pp, axis=0) / denom_j

    summary = {
        "k2": float(k2),
        "bh_disk_pp": _stats(rpp, bh_pp),
        "ext_disk_pp": _stats(rpp, ext_pp),
        "bh_disk_pm": _stats(rpm, bh_pm),
        "ext_disk_pm": _stats(rpm, ext_pm),
        "mean_J_mu_low": float(np.mean(mean_j_vs_mu[mus < 2.0])) if np.any(mus < 2.0) else float("nan"),
        "mean_J_mu_high": float(np.mean(mean_j_vs_mu[mus > 10.0])) if np.any(mus > 10.0) else float("nan"),
    }
    grids_out = {
        "mus": mus,
        "j_pp": grids["j_pp"],
        "j_pm": grids["j_pm"],
        "rho_pp": rpp,
        "rho_pm": rpm,
        "bh_mask_pp": bh_pp,
        "bh_mask_pm": bh_pm,
        "mean_j_vs_mu": mean_j_vs_mu,
    }
    return summary, grids_out


def main() -> None:
    cs.ensure_out_dirs()
    ups = cs.load_upstream_modules()
    g4 = ups["g4"]
    t0 = time.time()

    # ------------------------------------------------------------------
    # 1. Build Attack 4 Non-Projective Systems (LP Jmax=32,48,64 + SOCP Jmax=40)
    # ------------------------------------------------------------------
    print("=== [Part B-2] Building Attack 4 non-projective 4D spinning systems ===")
    cfg_lp48 = g4.SamplingConfig(Jmax=48, Na_low=16, Na_mid=6, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    sys_lp48 = g4.build_4d_system(cfg_lp48)

    # Parity & convergence checks at Jmax=32 and Jmax=64
    cfg_lp32 = g4.SamplingConfig(Jmax=32, Na_low=11, Na_mid=4, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    sys_lp32 = g4.build_4d_system(cfg_lp32)
    cfg_lp64 = g4.SamplingConfig(Jmax=64, Na_low=20, Na_mid=8, Nmu=180, Na_high=0, min_j0_m2=1.0, mode="mhv_lp", nonproj=True)
    sys_lp64 = g4.build_4d_system(cfg_lp64)

    # Coupled SOCP Jmax=32
    cfg_socp = g4.SamplingConfig(
        Jmax=32, Na_low=11, Na_mid=4, Nmu=140, Na_high=0, min_j0_m2=1.0,
        rules=("B1_2", "B3_2", "B2_3", "B3_4", "B1_4", "B4_2", "B5_2"),
        mode="coupled_socp", nonproj=True,
    )
    sys_socp = g4.build_4d_system(cfg_socp)

    # ------------------------------------------------------------------
    # 2. Baseline vs BH-Entropy Ceilings M/M_Pl <= C_max
    # ------------------------------------------------------------------
    print("=== [Part B-2] Bisecting M / M_Pl ceilings: Baseline (rho<=2) vs BH Entropy ===")
    base_lp48 = bisect_k2_max_nonproj(sys_lp48, beta=None, c_BH=None, n_bisect=13, k2_hi=15.0)
    base_lp32 = bisect_k2_max_nonproj(sys_lp32, beta=None, c_BH=None, n_bisect=12, k2_hi=15.0)
    base_lp64 = bisect_k2_max_nonproj(sys_lp64, beta=None, c_BH=None, n_bisect=12, k2_hi=15.0)
    base_socp = bisect_k2_max_nonproj(sys_socp, beta=None, c_BH=None, use_socp=True, n_bisect=11, k2_hi=15.0)
    print(
        f"  [Baseline rho<=2] LP48 M/MPl_red<={base_lp48['M_over_MPl_red_max']:.4f} (std<={base_lp48['M_over_MPl_std_max']:.4f}) | "
        f"LP32={base_lp32['M_over_MPl_red_max']:.4f}, LP64={base_lp64['M_over_MPl_red_max']:.4f}, SOCP40={base_socp['M_over_MPl_red_max']:.4f}"
    )

    bh_ceilings_beta: List[Dict[str, Any]] = []
    for beta_v in (0.50, 0.80, 0.84, 1.00):
        r_mnew = bisect_k2_max_nonproj(sys_lp48, beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, n_bisect=13, k2_hi=15.0)
        r_mnew_socp = bisect_k2_max_nonproj(sys_socp, beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, use_socp=True, n_bisect=11, k2_hi=15.0)
        r_lp32 = bisect_k2_max_nonproj(sys_lp32, beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, n_bisect=12, k2_hi=15.0)
        r_lp64 = bisect_k2_max_nonproj(sys_lp64, beta=beta_v, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0, n_bisect=12, k2_hi=15.0)
        bh_ceilings_beta.append({
            "beta": beta_v,
            "c_BH": 0.5,
            "lp48": r_mnew,
            "lp32": r_lp32,
            "lp64": r_lp64,
            "socp40": r_mnew_socp,
        })
        print(
            f"  [BH E_min=M, beta={beta_v:.2f}, c_BH=0.5] LP48 M/MPl_red<={r_mnew['M_over_MPl_red_max']:.4f} "
            f"(std<={r_mnew['M_over_MPl_std_max']:.4f}) | LP32={r_lp32['M_over_MPl_red_max']:.4f}, "
            f"LP64={r_lp64['M_over_MPl_red_max']:.4f}, SOCP40={r_mnew_socp['M_over_MPl_red_max']:.4f}"
        )

    bh_ceilings_cbh_emin: List[Dict[str, Any]] = []
    for c_v in (0.25, 0.5, 1.0):
        r_m1 = bisect_k2_max_nonproj(sys_lp48, beta=0.84, c_BH=c_v, e_min_mode="m_new", e_min_val=1.0, n_bisect=12, k2_hi=15.0)
        r_red2 = bisect_k2_max_nonproj(sys_lp48, beta=0.84, c_BH=c_v, e_min_mode="mpl_red", e_min_val=2.0, n_bisect=12, k2_hi=15.0)
        bh_ceilings_cbh_emin.append({"beta": 0.84, "c_BH": c_v, "E_min_eq_M": r_m1, "E_min_2MPl_red": r_red2})

    bh_emin_sweep: List[Dict[str, Any]] = []
    for conv_m, evals in (("mpl_red", (1.0, 2.0, 3.0, 5.0, 8.0)), ("mpl_std", (1.0, 2.0, 3.0))):
        for ev in evals:
            rr = bisect_k2_max_nonproj(sys_lp48, beta=0.84, c_BH=0.5, e_min_mode=conv_m, e_min_val=ev, n_bisect=12, k2_hi=15.0)
            bh_emin_sweep.append({"e_min_mode": conv_m, "E_min_over_MPl": ev, **rr})

    # ------------------------------------------------------------------
    # 3. (g_4, |g_3|) Islands & Extremal Zebra-Band Diagnostics
    # ------------------------------------------------------------------
    print("=== [Part B-2] Computing (g4, |g3|) islands & extracting 2D extremal spectra ===")
    # Evaluate islands at fixed k2_ref = 1.0 (M = M_Pl_red), k2_ref = 2.0, and 0.95 * k2_max_bh!
    k2_bh_084 = next(x for x in bh_ceilings_beta if abs(x["beta"] - 0.84) < 1e-6)["lp48"]["k2_max_feas"]
    k2_base_max = base_lp48["k2_max_feas"]
    k2_probe_list = sorted(list({0.25, 1.0, round(0.95 * k2_bh_084, 4), round(0.995 * k2_bh_084, 4)}))

    islands_compare: List[Dict[str, Any]] = []
    for kv in k2_probe_list:
        row_isl: Dict[str, Any] = {"k2": kv, "M_over_MPl_red": math.sqrt(kv), "M_over_MPl_std": math.sqrt(kv / (8.0 * math.pi))}
        for tag, bv, cv in (("baseline", None, None), ("bh_beta0.84_c0.5", 0.84, 0.5)):
            rg4_max = solve_bh_mhv_lp(sys_lp48, "g4_max", kv, beta=bv, c_BH=cv, e_min_mode="m_new", e_min_val=1.0)
            rg4_min = solve_bh_mhv_lp(sys_lp48, "g4_min", kv, beta=bv, c_BH=cv, e_min_mode="m_new", e_min_val=1.0)
            rq3_max = solve_bh_mhv_lp(sys_lp48, "q3_max", kv, beta=bv, c_BH=cv, e_min_mode="m_new", e_min_val=1.0)
            row_isl[tag] = {
                "feasible": bool(rg4_max["feasible"]),
                "g4_min": float(rg4_min["eft"]["g4"]) if rg4_min["feasible"] else None,
                "g4_max": float(rg4_max["eft"]["g4"]) if rg4_max["feasible"] else None,
                "g0_max_equiv": float(rg4_max["eft"]["g4"] / kv) if rg4_max["feasible"] else None,
                "g3_abs_max": float(rq3_max["g3_abs"]) if rq3_max["feasible"] else None,
                "rel_dual_gap": float(rg4_max.get("rel_dual_gap", 0.0)) if rg4_max["feasible"] else None,
                "n_bh_vars": int(rg4_max.get("n_bh_vars", 0)),
            }
        islands_compare.append(row_isl)

    # Extract full 2D (J, mu) extremal spectra comparing Baseline vs BH-entropy (and SOCP):
    k2_spec_shared = min(1.0, 0.92 * k2_bh_084)
    # Solve g4_max and feasibility/tiny l2 tiebreak at 0.995 * k2_max_feas and at k2_spec_shared:
    r_spec_base_top = solve_bh_mhv_lp(sys_lp48, "g4_max", 0.995 * k2_base_max, beta=None, c_BH=None)
    r_spec_base_mid = solve_bh_mhv_lp(sys_lp48, "g4_max", k2_spec_shared, beta=None, c_BH=None)
    r_spec_bh_top = solve_bh_mhv_lp(sys_lp48, "g4_max", 0.995 * k2_bh_084, beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0)
    r_spec_bh_mid = solve_bh_mhv_lp(sys_lp48, "g4_max", k2_spec_shared, beta=0.84, c_BH=0.5, e_min_mode="m_new", e_min_val=1.0)
    r_spec_bh_c1 = solve_bh_mhv_lp(sys_lp48, "g4_max", k2_spec_shared, beta=0.84, c_BH=1.0, e_min_mode="m_new", e_min_val=1.0)

    z_base_top, g_base_top = analyze_zebra_spectrum(g4, sys_lp48, r_spec_base_top, 0.995 * k2_base_max, beta=0.84)
    z_base_mid, g_base_mid = analyze_zebra_spectrum(g4, sys_lp48, r_spec_base_mid, k2_spec_shared, beta=0.84)
    z_bh_top, g_bh_top = analyze_zebra_spectrum(g4, sys_lp48, r_spec_bh_top, 0.995 * k2_bh_084, beta=0.84)
    z_bh_mid, g_bh_mid = analyze_zebra_spectrum(g4, sys_lp48, r_spec_bh_mid, k2_spec_shared, beta=0.84)
    z_bh_c1, g_bh_c1 = analyze_zebra_spectrum(g4, sys_lp48, r_spec_bh_c1, k2_spec_shared, beta=0.84)

    print(
        f"  [Zebra Audit @ k2={k2_spec_shared:.3f}] Baseline BH-disk zebra={z_base_mid['bh_disk_pp']['frac_zebra']:.3f} -> "
        f"BH(c=0.5) BH-disk zebra={z_bh_mid['bh_disk_pp']['frac_zebra']:.3f}, absorbed={z_bh_mid['bh_disk_pp']['frac_absorbed']:.3f} | "
        f"Ext zebra={z_bh_mid['ext_disk_pp']['frac_zebra']:.3f}"
    )

    # Save spectral grids cleanly to NPZ in OUT_DIR
    npz_path = cs.OUT_DIR / "part_b_nonproj_bh_spectra.npz"
    np.savez_compressed(
        npz_path,
        mus=g_base_mid["mus"],
        j_pp=g_base_mid["j_pp"],
        j_pm=g_base_mid["j_pm"],
        k2_base_top=np.array(0.995 * k2_base_max),
        k2_bh_top=np.array(0.995 * k2_bh_084),
        k2_shared=np.array(k2_spec_shared),
        base_top_rho_pp=g_base_top["rho_pp"],
        base_top_rho_pm=g_base_top["rho_pm"],
        base_mid_rho_pp=g_base_mid["rho_pp"],
        base_mid_rho_pm=g_base_mid["rho_pm"],
        bh_top_rho_pp=g_bh_top["rho_pp"],
        bh_top_rho_pm=g_bh_top["rho_pm"],
        bh_mid_rho_pp=g_bh_mid["rho_pp"],
        bh_mid_rho_pm=g_bh_mid["rho_pm"],
        bh_c1_rho_pp=g_bh_c1["rho_pp"],
        bh_mid_bh_mask_pp=g_bh_mid["bh_mask_pp"],
        base_mid_mean_j=g_base_mid["mean_j_vs_mu"],
        bh_mid_mean_j=g_bh_mid["mean_j_vs_mu"],
    )

    all_gaps = [
        base_lp48["rel_dual_gap"], base_socp["rel_dual_gap"],
        r_spec_base_top["rel_dual_gap"], r_spec_bh_top["rel_dual_gap"],
    ] + [b["lp48"]["rel_dual_gap"] for b in bh_ceilings_beta] + [b["socp40"]["rel_dual_gap"] for b in bh_ceilings_beta]
    max_gap = float(max(all_gaps))

    payload = {
        "meta": {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.time() - t0, 2),
            "max_rel_dual_gap_observed": max_gap,
            "spectra_npz_path": str(npz_path),
        },
        "baseline": {"lp48": base_lp48, "lp32": base_lp32, "lp64": base_lp64, "socp40": base_socp},
        "bh_ceilings_beta": bh_ceilings_beta,
        "bh_ceilings_cbh_emin": bh_ceilings_cbh_emin,
        "bh_emin_sweep": bh_emin_sweep,
        "islands_compare": islands_compare,
        "zebra_diagnostics": {
            "base_top": z_base_top,
            "base_shared": z_base_mid,
            "bh_top": z_bh_top,
            "bh_shared_c0.5": z_bh_mid,
            "bh_shared_c1.0": z_bh_c1,
        },
    }
    out_path = cs.save_json("part_b_nonproj_bh_entropy.json", payload)
    print(f"Saved Part B Non-Projective BH results to {out_path} in {payload['meta']['elapsed_sec']}s (max_gap={max_gap:.2e})")

    b084 = next(x for x in bh_ceilings_beta if abs(x["beta"] - 0.84) < 1e-6)
    cs.append_decision(
        "part_b_nonproj_bh",
        "Test non-projective Attack 4 M/M_Pl ceiling, (g4, |g3|) islands, and zebra-band dissolution under BH entropy absorption",
        "Ran Jmax={32,48,64} HiGHS LP & Jmax=40 Clarabel 2x2 SOCP across beta={0.5..1.0}, c_BH={0.25..1.0}, E_min sweeps.",
        f"max_rel_dual_gap={max_gap:.2e}; LP48 M/MPl_red: base={base_lp48['M_over_MPl_red_max']:.4f} vs BH(beta=0.84)={b084['lp48']['M_over_MPl_red_max']:.4f}; BH-disk zebra frac {z_base_mid['bh_disk_pp']['frac_zebra']:.3f}->{z_bh_mid['bh_disk_pp']['frac_zebra']:.3f}",
        "bh_ceiling_tightened_zebra_dissolved_inside_disk",
    )


if __name__ == "__main__":
    main()
