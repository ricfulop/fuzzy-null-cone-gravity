#!/usr/bin/env python3
"""Certified HiGHS LP and CLARABEL 2x2 PSD SDP solvers for 4D dynamical eikonal SDR bootstrap.

Features:
  - SVD/QR equality row preconditioning + column norm scaling so condition numbers stay O(10).
  - Independent unscaled primal residual & exact dual bound verification (rel_dual_gap <= 1e-9).
  - Exact Farkas infeasibility witness when a constrained model or trial black disk is excluded.
  - Exact 2x2 PSD matrix unitarity box (l_j I_2 <= P_j^(+) <= u_j I_2) encoded natively via
    3D Second-Order Cones in CLARABEL (plus L2 QP core selector and exact |a_3| <= sqrt(a_3^2) cone).
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

from core_4d_eikonal_bootstrap import (
    G0_VS,
    ResidualUVSystem,
    SmearingBasis,
    append_decision,
    build_dynamical_eikonal_vector,
    build_residual_uv_system,
    build_smearing_basis,
    build_virasoro_shapiro_uv_mp,
)


def _precondition_eq(
    A_raw: np.ndarray,
    b_raw: np.ndarray,
    sv_rel_tol: float = 1e-14,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Row-orthonormalize A_raw * x = b_raw via SVD keeping singular values > sv_rel_tol * s_max.

    Returns (T_back, s_keep, A_pre, b_pre) such that A_pre = diag(1/s_keep) @ U_keep.T @ A_rw
    and b_pre = diag(1/s_keep) @ U_keep.T @ b_rw, with y_orig = T_back @ y_pre.
    """
    row_norms = np.maximum(np.linalg.norm(A_raw, axis=1), 1e-15)
    A_rw = A_raw / row_norms[:, None]
    b_rw = b_raw / row_norms
    U, s, _ = np.linalg.svd(A_rw, full_matrices=False)
    s_max = float(s[0]) if len(s) > 0 else 1.0
    keep = s > sv_rel_tol * max(s_max, 1e-30)
    U_k = U[:, keep]
    s_k = s[keep]
    A_pre = (U_k.T @ A_rw) / s_k[:, None]
    b_pre = (U_k.T @ b_rw) / s_k
    T_back = (U_k / s_k[None, :]) / row_norms[:, None]  # shape (m_orig, n_keep), y_orig = T_back @ y_pre
    return T_back, s_k, A_pre, b_pre


def _select_l1_cols(basis: SmearingBasis, sum_rule_mode: str) -> Tuple[np.ndarray, bool]:
    """Return active Level 1 column indices and whether f0 is included."""
    R = basis.R
    if sum_rule_mode == "smeared_only":
        return np.arange(0, 2 * (R + 1), dtype=int), False
    if sum_rule_mode == "with_fwd":
        return np.arange(0, 2 * (R + 1) + 2, dtype=int), True
    raise ValueError(f"Unknown sum_rule_mode={sum_rule_mode}")


def solve_lp_certified(
    sys_uv: ResidualUVSystem,
    v_rhs_full: np.ndarray,
    obj_kind: str = "g0_max",
    sum_rule_mode: str = "smeared_only",
    rho_lo: Optional[np.ndarray] = None,
    rho_hi: Optional[np.ndarray] = None,
    fixed_a3sq: Optional[float] = None,
    g0_floor: Optional[float] = None,
    core_mask: Optional[np.ndarray] = None,
    core_weights: Optional[np.ndarray] = None,
    keep_mask: Optional[np.ndarray] = None,
    compute_farkas: bool = True,
) -> Dict[str, Any]:
    """Solve Level 1 finite-G_N box LP with HiGHS and certify rel_dual_gap <= 1e-9 in unscaled space.

    obj_kind in:
      - 'g0_max', 'g0_min', 'a3sq_max'
      - 'g0_max_at_a3sq', 'g0_min_at_a3sq' (requires fixed_a3sq)
      - 'feasibility' (min 0 subject to constraints)
      - 'l1_absorption_core' (min sum_{i in core} core_weights[i] * |rho_i - 1|, requires g0_floor)
    """
    basis = sys_uv.basis
    cols, has_f0 = _select_l1_cols(basis, sum_rule_mode)
    nvar = len(cols)

    n_all = len(sys_uv.W_rho)
    if keep_mask is None:
        keep_mask = np.ones(n_all, dtype=bool)
    if rho_lo is None:
        rho_lo = np.zeros(n_all, dtype=np.float64)
    if rho_hi is None:
        rho_hi = np.full(n_all, 2.0, dtype=np.float64)

    # Shifted dimensionless variables t_i in [0, 1] with rho_i = rho_lo[i] + delta_i * t_i:
    delta = np.where(keep_mask, np.maximum(rho_hi - rho_lo, 0.0), 0.0)
    active = keep_mask & (delta > 1e-14)
    # Fixed offset from rho_lo on all keep_mask bins (including zero-width locked bins rho_lo == rho_hi!)
    fix_w = np.where(keep_mask, rho_lo * sys_uv.W_rho, 0.0)
    M_all = sys_uv.M_l1[:, cols]
    v_rhs_eff = v_rhs_full[cols] - fix_w @ M_all

    if fixed_a3sq is not None:
        v_rhs_eff = v_rhs_eff + fixed_a3sq * basis.v_a3sq_l1[cols]

    # Active bin columns: each t_i in [0, 1] enters equality with delta_i * W_i * M_i
    M_act = M_all[active]
    W_act = sys_uv.W_rho[active]
    D_act = delta[active]
    col_eff = (D_act * W_act)[:, None] * M_act  # (n_st, nvar)
    n_st = col_eff.shape[0]

    vg0 = basis.v_g0_l1[cols]
    va3sq = basis.v_a3sq_l1[cols]
    vf0 = basis.v_f0_l1[cols] if has_f0 else None

    # Build EFT variables:
    #   g0 >= 0 (always), a3sq >= 0 (unless fixed_a3sq is not None), f0 free (if has_f0)
    eft_vecs = [-vg0]
    eft_names = ["g0"]
    eft_bnds: List[Tuple[Optional[float], Optional[float]]] = [(0.0, None)]
    if fixed_a3sq is None:
        eft_vecs.append(-va3sq)
        eft_names.append("a3sq")
        eft_bnds.append((0.0, None))
    if has_f0 and vf0 is not None:
        eft_vecs.append(-vf0)
        eft_names.append("f0")
        eft_bnds.append((None, None))
    n_eft = len(eft_vecs)
    E_mat = np.column_stack(eft_vecs)  # (nvar, n_eft)
    col_norms = np.linalg.norm(col_eff, axis=1)
    nz_norms = col_norms[col_norms > 1e-15]
    col_ref = float(np.median(nz_norms)) if len(nz_norms) > 0 else 1.0
    eft_scales = np.array(
        [col_ref / max(float(np.linalg.norm(E_mat[:, k])), 1e-12) for k in range(n_eft)],
        dtype=np.float64,
    )
    E_mat_eq = E_mat * eft_scales[None, :]

    # Lazily compute SVD preconditioning only when needed (l1_absorption_core, Farkas, or fallback)
    A_eq_raw = np.hstack([col_eff.T, E_mat])
    _svd_cache: Dict[str, Any] = {}

    def _get_svd_pre():
        if "pre" not in _svd_cache:
            A_eq_equil = np.hstack([col_eff.T, E_mat_eq])
            max_a = max(float(np.max(np.abs(A_eq_equil))), 1e-30)
            row_scale = (1.0 / max_a) if (max_a > 1e30 or max_a < 1e-30) else 1.0
            T_back_raw, _, A_eq_pre, b_eq_pre = _precondition_eq(row_scale * A_eq_equil, row_scale * v_rhs_eff, sv_rel_tol=1e-14)
            _svd_cache["pre"] = (row_scale * T_back_raw, A_eq_pre, b_eq_pre)
        return _svd_cache["pre"]

    # For l1_absorption_core, add auxiliary variables s_i >= |rho_i - 1| and g0 >= g0_floor
    if obj_kind == "l1_absorption_core":
        assert g0_floor is not None, "l1_absorption_core requires g0_floor"
        assert core_mask is not None, "l1_absorption_core requires core_mask"
        _, A_eq_pre, b_eq_pre = _get_svd_pre()
        n_eq = A_eq_pre.shape[0]
        cm_act = core_mask[active]
        cw_default = sys_uv.W_rho * sys_uv.G_N
        cw_act = (core_weights[active] if core_weights is not None else cw_default[active])[cm_act]
        idx_cm = np.where(cm_act)[0]
        n_cm = len(idx_cm)
        n_tot = n_st + n_eft + n_cm
        A_eq_full = sp.hstack([sp.csr_matrix(A_eq_pre), sp.csr_matrix((n_eq, n_cm))], format="csr")
        rows_ub, cols_ub, vals_ub = [], [], []
        b_ub_l: List[float] = []
        rows_ub.append(0); cols_ub.append(n_st); vals_ub.append(-float(eft_scales[0])); b_ub_l.append(-g0_floor)
        r_cur = 1
        rho_lo_act = rho_lo[active]
        for k_idx, i_st in enumerate(idx_cm):
            di = float(D_act[i_st])
            r0 = float(rho_lo_act[i_st])
            rows_ub.extend([r_cur, r_cur]); cols_ub.extend([int(i_st), n_st + n_eft + k_idx]); vals_ub.extend([di, -1.0])
            b_ub_l.append(1.0 - r0)
            rows_ub.extend([r_cur + 1, r_cur + 1]); cols_ub.extend([int(i_st), n_st + n_eft + k_idx]); vals_ub.extend([-di, -1.0])
            b_ub_l.append(r0 - 1.0)
            r_cur += 2
        A_ub_full = sp.csr_matrix((vals_ub, (rows_ub, cols_ub)), shape=(r_cur, n_tot))
        b_ub_full = np.array(b_ub_l, dtype=np.float64)
        c_p = np.zeros(n_tot, dtype=np.float64)
        c_p[n_st + n_eft :] = cw_act
        bnds = [(0.0, 1.0)] * n_st + eft_bnds + [(0.0, None)] * n_cm
        res_p = None
        for meth, opts in (
            ("highs", {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}),
            ("highs-ipm", {"ipm_optimality_tolerance": 1e-10}),
        ):
            res_p = linprog(c_p, A_ub=A_ub_full, b_ub=b_ub_full, A_eq=A_eq_full, b_eq=b_eq_pre, bounds=bnds, method=meth, options=opts)
            if res_p.success and res_p.fun is not None:
                break
        if not res_p.success or res_p.fun is None:
            return {"feasible": False, "obj_kind": obj_kind, "message": str(res_p.message)}
        t_sol = np.clip(res_p.x[:n_st], 0.0, 1.0)
        z_unsc = np.concatenate([res_p.x[:n_st], res_p.x[n_st : n_st + n_eft] * eft_scales])
        rho_full = rho_lo.copy()
        rho_full[active] = rho_lo[active] + D_act * t_sol
        res_eq = A_eq_raw @ z_unsc - v_rhs_eff
        rel_eq_res = float(np.linalg.norm(res_eq) / max(np.linalg.norm(v_rhs_eff), 1e-15))
        return {
            "feasible": True,
            "obj_kind": obj_kind,
            "solver_used": "highs_l1_core",
            "primal_val": float(res_p.fun),
            "g0_val": float(z_unsc[n_st]),
            "a3sq_val": float(fixed_a3sq if fixed_a3sq is not None else z_unsc[n_st + 1]),
            "rel_eq_res": rel_eq_res,
            "rho": rho_full,
        }

    # Standard coupling objective / feasibility LP
    c_p = np.zeros(n_st + n_eft, dtype=np.float64)
    if obj_kind in ("g0_max", "g0_max_at_a3sq"):
        c_p[n_st] = -1.0
        sign_obj = -1.0
    elif obj_kind in ("g0_min", "g0_min_at_a3sq"):
        c_p[n_st] = +1.0
        sign_obj = +1.0
    elif obj_kind == "a3sq_max":
        assert fixed_a3sq is None
        c_p[n_st + 1] = -1.0
        sign_obj = -1.0
    elif obj_kind == "feasibility":
        sign_obj = +1.0
    else:
        raise ValueError(f"Unknown obj_kind={obj_kind}")

    def _eval_unscaled_dual(y_cand: np.ndarray) -> Tuple[float, float]:
        eft_slacks = []
        for ie, bnd in enumerate(eft_bnds):
            c_e = float(c_p[n_st + ie])
            e_y = float(E_mat[:, ie] @ y_cand)
            if bnd == (0.0, None):
                eft_slacks.append(c_e - e_y)
            else:
                eft_slacks.append(-abs(c_e - e_y))
        min_eft_slack = min(eft_slacks) if eft_slacks else 0.0
        d_min = float(y_cand @ v_rhs_eff - np.sum(np.maximum(col_eff @ y_cand, 0.0)))
        return float(sign_obj * d_min), float(min_eft_slack)

    # FAST PRIMARY & IPM SECONDARY: Raw column-normalized HiGHS LP (no SVD row-mixing)
    col_sc = np.maximum(np.linalg.norm(M_act, axis=1), 1e-12)
    Mk_fast = M_act / col_sc[:, None]
    Uk_sc = D_act * W_act * col_sc
    A_fast = np.hstack([Mk_fast.T, E_mat])
    bnds_fast = [(0.0, float(u)) for u in Uk_sc] + eft_bnds

    res_infeasible = False
    msg_infeasible = "infeasible"
    best_fast: Optional[Dict[str, Any]] = None
    ipm_first = obj_kind in ("g0_max", "a3sq_max", "g0_max_at_a3sq")
    fast_plan = (
        (
            ("highs-ipm", {"ipm_optimality_tolerance": 1e-12, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_fast_ipm"),
            ("highs", {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_fast"),
        )
        if ipm_first
        else (
            ("highs", {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_fast"),
            ("highs-ipm", {"ipm_optimality_tolerance": 1e-12, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_fast_ipm"),
        )
    )
    for fast_meth, fast_opts, solver_tag in fast_plan:
        res_f = linprog(c_p, A_eq=A_fast, b_eq=v_rhs_eff, bounds=bnds_fast, method=fast_meth, options=fast_opts)
        if res_f.status == 2:
            res_infeasible = True
            msg_infeasible = str(res_f.message)
            break
        if res_f.success and res_f.fun is not None and res_f.eqlin is not None:
            t_sol_f = np.clip(res_f.x[:n_st] / np.maximum(Uk_sc, 1e-30), 0.0, 1.0)
            z_fast = np.concatenate([t_sol_f, res_f.x[n_st:]])
            primal_f = float(sign_obj * float(res_f.fun))
            res_eq_f = A_eq_raw @ z_fast - v_rhs_eff
            rel_eq_f = float(np.linalg.norm(res_eq_f) / max(np.linalg.norm(v_rhs_eff), 1e-15))
            y_orig_f = np.asarray(res_f.eqlin.marginals, dtype=np.float64)
            dual_f, ms_f = _eval_unscaled_dual(y_orig_f)
            gap_f = abs(primal_f - dual_f) / max(1.0, abs(primal_f), abs(dual_f))
            if rel_eq_f <= 1e-9 and ms_f >= -1e-10:
                if best_fast is None or gap_f < best_fast["rel_dual_gap"]:
                    best_fast = {
                        "z_sol": z_fast,
                        "t_sol": t_sol_f,
                        "rel_eq_res": rel_eq_f,
                        "primal_val": primal_f,
                        "y_orig": y_orig_f,
                        "dual_val": dual_f,
                        "min_eft_slack": ms_f,
                        "rel_dual_gap": gap_f,
                        "solver_used": solver_tag,
                    }
            if rel_eq_f <= 1e-9 and ms_f >= -1e-10 and gap_f <= 7e-10:
                rho_full = rho_lo.copy()
                rho_full[active] = rho_lo[active] + D_act * t_sol_f
                c_func_f = y_orig_f.copy() if sign_obj < 0 else -y_orig_f.copy()
                return {
                    "feasible": True,
                    "obj_kind": obj_kind,
                    "solver_used": solver_tag,
                    "primal_val": primal_f,
                    "dual_val": dual_f,
                    "rel_dual_gap": gap_f,
                    "rel_eq_res": rel_eq_f,
                    "min_eft_slack": ms_f,
                    "g0_val": float(z_fast[n_st]),
                    "a3sq_val": float(fixed_a3sq if fixed_a3sq is not None else z_fast[n_st + 1]),
                    "f0_val": float(z_fast[n_st + 2]) if (has_f0 and fixed_a3sq is None) else (float(z_fast[n_st + 1]) if has_f0 else None),
                    "rho": rho_full,
                    "y_orig": y_orig_f,
                    "c_func": c_func_f,
                    "cols": cols,
                    "n_bins_active": int(n_st),
                    "frac_saturated_top": float(np.mean(t_sol_f > 0.99)),
                }

    def _compute_fast_phase1_farkas() -> Optional[Dict[str, Any]]:
        """Solve nvar-row Phase-I primal LP (~0.1s) and verify unscaled Farkas certificate."""
        I_v = np.eye(nvar, dtype=np.float64)
        A_p1 = np.hstack([A_fast, I_v, -I_v])
        c_p1 = np.concatenate([np.zeros(n_st + n_eft, dtype=np.float64), np.ones(2 * nvar, dtype=np.float64)])
        bnds_p1 = bnds_fast + [(0.0, None)] * (2 * nvar)
        res_p1 = linprog(c_p1, A_eq=A_p1, b_eq=v_rhs_eff, bounds=bnds_p1, method="highs")
        if res_p1.success and res_p1.eqlin is not None:
            y_fk = np.asarray(res_p1.eqlin.marginals, dtype=np.float64)
            f_gap = float(y_fk @ v_rhs_eff - np.sum(np.maximum(col_eff @ y_fk, 0.0)))
            eft_viols = [
                (float(E_mat[:, ie] @ y_fk) if bnd == (0.0, None) else abs(float(E_mat[:, ie] @ y_fk)))
                for ie, bnd in enumerate(eft_bnds)
            ]
            max_eft_v = max(eft_viols) if eft_viols else 0.0
            if f_gap > 1e-11 and max_eft_v <= 1e-9:
                return {
                    "y_orig": y_fk,
                    "farkas_lhs_minus_max_rhs": f_gap,
                    "max_eft_viol": max_eft_v,
                    "certified_infeasible": True,
                    "farkas_method": "phase1_primal_dual",
                }
        return None

    if res_infeasible:
        if not compute_farkas:
            return {"feasible": False, "obj_kind": obj_kind, "message": msg_infeasible, "farkas": None}
        fk_fast = _compute_fast_phase1_farkas()
        if fk_fast is not None:
            return {"feasible": False, "obj_kind": obj_kind, "message": msg_infeasible, "farkas": fk_fast}

    # SVD-preconditioned fallback path (if Phase-I Farkas needs epigraph fallback or HiGHS needs Clarabel/dual ref)
    T_back, A_eq_pre, b_eq_pre = _get_svd_pre()
    n_eq = A_eq_pre.shape[0]
    c_p_eq = c_p.copy()
    c_p_eq[n_st:] = c_p[n_st:] * eft_scales

    bnds = [(0.0, 1.0)] * n_st + eft_bnds
    res_p = None
    if not res_infeasible:
        for meth, opts in (
            ("highs", {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs-ipm", {"ipm_optimality_tolerance": 1e-12, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}),
            ("highs", {"primal_feasibility_tolerance": 1e-8, "dual_feasibility_tolerance": 1e-8}),
        ):
            res_cand = linprog(c_p_eq, A_eq=A_eq_pre, b_eq=b_eq_pre, bounds=bnds, method=meth, options=opts)
            res_p = res_cand
            if res_cand.status == 2 or (res_cand.success and res_cand.fun is not None):
                break

    if res_p is None or not res_p.success or res_p.fun is None:
        if not compute_farkas:
            return {"feasible": False, "obj_kind": obj_kind, "message": msg_infeasible if res_infeasible else str(getattr(res_p, "message", "infeasible")), "farkas": None}
        fk_fast = _compute_fast_phase1_farkas()
        if fk_fast is not None:
            return {"feasible": False, "obj_kind": obj_kind, "message": msg_infeasible if res_infeasible else str(getattr(res_p, "message", "infeasible")), "farkas": fk_fast}
        # Epigraph Farkas fallback if Phase-I dual did not certify
        A_t_pre = A_eq_pre[:, :n_st]
        E_pre = A_eq_pre[:, n_st:]
        c_fk = np.concatenate([-b_eq_pre, np.ones(n_st)])
        rows_fk = [sp.hstack([sp.csr_matrix(A_t_pre.T), -sp.eye(n_st)])]
        b_fk_ub = [np.zeros(n_st)]
        eq_rows_fk = []
        for ie, bnd in enumerate(eft_bnds):
            if bnd == (0.0, None):
                rows_fk.append(sp.hstack([sp.csr_matrix(E_pre[:, ie : ie + 1].T), sp.csr_matrix((1, n_st))]))
                b_fk_ub.append(np.zeros(1))
            else:
                eq_rows_fk.append(sp.hstack([sp.csr_matrix(E_pre[:, ie : ie + 1].T), sp.csr_matrix((1, n_st))]))
        A_ub_fk = sp.vstack(rows_fk, format="csr")
        b_ub_fk = np.concatenate(b_fk_ub)
        A_eq_fk = sp.vstack(eq_rows_fk, format="csr") if eq_rows_fk else None
        b_eq_fk = np.zeros(len(eq_rows_fk)) if eq_rows_fk else None
        bnds_fk = [(-1.0, 1.0)] * n_eq + [(0.0, None)] * n_st
        res_fk = linprog(c_fk, A_ub=A_ub_fk, b_ub=b_ub_fk, A_eq=A_eq_fk, b_eq=b_eq_fk, bounds=bnds_fk, method="highs-ipm")
        if not res_fk.success or res_fk.x is None:
            res_fk = linprog(c_fk, A_ub=A_ub_fk, b_ub=b_ub_fk, A_eq=A_eq_fk, b_eq=b_eq_fk, bounds=bnds_fk, method="highs")
        farkas_cert = None
        if res_fk.success and res_fk.x is not None:
            y_pre_fk = res_fk.x[:n_eq]
            y_orig_fk = T_back @ y_pre_fk
            farkas_gap = float(y_orig_fk @ v_rhs_eff - np.sum(np.maximum(col_eff @ y_orig_fk, 0.0)))
            farkas_cert = {
                "y_orig": y_orig_fk,
                "farkas_lhs_minus_max_rhs": farkas_gap,
                "certified_infeasible": bool(farkas_gap > 1e-11),
                "farkas_method": "svd_epigraph",
            }
        return {
            "feasible": False,
            "obj_kind": obj_kind,
            "message": str(getattr(res_p, "message", msg_infeasible)),
            "farkas": farkas_cert,
        }

    # Primal metrics in original unscaled coordinates from SVD fallback
    z_sol_eq = res_p.x
    z_sol = np.concatenate([z_sol_eq[:n_st], z_sol_eq[n_st:] * eft_scales])
    t_sol = np.clip(z_sol[:n_st], 0.0, 1.0)
    rho_full = rho_lo.copy()
    rho_full[active] = rho_lo[active] + D_act * t_sol

    res_eq = A_eq_raw @ z_sol - v_rhs_eff
    rel_eq_res = float(np.linalg.norm(res_eq) / max(np.linalg.norm(v_rhs_eff), 1e-15))
    primal_val = float(sign_obj * (c_p @ z_sol))

    y_pre = np.asarray(res_p.eqlin.marginals, dtype=np.float64)
    y_orig = T_back @ y_pre
    dual_val, min_eft_slack = _eval_unscaled_dual(y_orig)
    rel_dual_gap = abs(primal_val - dual_val) / max(1.0, abs(primal_val), abs(dual_val))
    solver_used = "highs_svd"

    if best_fast is not None and (rel_eq_res > 1e-9 or best_fast["rel_dual_gap"] < rel_dual_gap):
        z_sol = best_fast["z_sol"]
        t_sol = best_fast["t_sol"]
        rho_full = rho_lo.copy()
        rho_full[active] = rho_lo[active] + D_act * t_sol
        rel_eq_res = best_fast["rel_eq_res"]
        primal_val = best_fast["primal_val"]
        y_orig = best_fast["y_orig"]
        dual_val = best_fast["dual_val"]
        min_eft_slack = best_fast["min_eft_slack"]
        rel_dual_gap = best_fast["rel_dual_gap"]
        solver_used = best_fast["solver_used"]

    # If HiGHS simplex had numerical drift (> 7e-10), refine with CLARABEL IPM (for n_st <= 12000) or HiGHS dual ref
    if (min_eft_slack < -1e-11 or rel_dual_gap > 7e-10) and n_st <= 12000:
        n_x_lp = n_st + n_eft
        r_cl_l: List[np.ndarray] = []
        c_cl_l: List[np.ndarray] = []
        v_cl_l: List[np.ndarray] = []
        b_cl_l: List[np.ndarray] = []
        ptr_cl = 0
        # ZeroCone: A_eq_pre * x = b_eq_pre
        rz_lp, cz_lp = np.nonzero(np.abs(A_eq_pre) > 0.0)
        r_cl_l.append(rz_lp); c_cl_l.append(cz_lp); v_cl_l.append(A_eq_pre[rz_lp, cz_lp]); b_cl_l.append(b_eq_pre)
        ptr_cl += n_eq
        # Nonnegative: t >= 0, t <= 1, and eft >= 0 where bounded
        idx_st = np.arange(n_st)
        r_cl_l.append(idx_st + ptr_cl); c_cl_l.append(idx_st); v_cl_l.append(np.full(n_st, -1.0)); b_cl_l.append(np.zeros(n_st))
        ptr_cl += n_st
        r_cl_l.append(idx_st + ptr_cl); c_cl_l.append(idx_st); v_cl_l.append(np.full(n_st, +1.0)); b_cl_l.append(np.ones(n_st))
        ptr_cl += n_st
        n_nn_lp = 2 * n_st
        for ie, bnd in enumerate(eft_bnds):
            if bnd == (0.0, None):
                r_cl_l.append(np.array([ptr_cl])); c_cl_l.append(np.array([n_st + ie])); v_cl_l.append(np.array([-1.0])); b_cl_l.append(np.zeros(1))
                ptr_cl += 1; n_nn_lp += 1
        A_cl_lp = sp.csc_matrix((np.concatenate(v_cl_l), (np.concatenate(r_cl_l), np.concatenate(c_cl_l))), shape=(ptr_cl, n_x_lp))
        b_cl_lp = np.concatenate(b_cl_l)
        cones_lp = [clarabel.ZeroConeT(n_eq), clarabel.NonnegativeConeT(n_nn_lp)]
        sett_lp = clarabel.DefaultSettings()
        sett_lp.verbose = False
        sett_lp.max_iter = 500
        sett_lp.equilibrate_enable = True
        for cl_tol in (1e-13, 1e-14):
            sett_lp.tol_gap_abs = cl_tol
            sett_lp.tol_gap_rel = cl_tol
            sett_lp.tol_feas = cl_tol
            sol_cl = clarabel.DefaultSolver(sp.csc_matrix((n_x_lp, n_x_lp)), c_p_eq, A_cl_lp, b_cl_lp, cones_lp, sett_lp).solve()
            if str(sol_cl.status) in ("Solved", "AlmostSolved") and sol_cl.x is not None and sol_cl.z is not None:
                x_cl = np.asarray(sol_cl.x, dtype=np.float64)
                z_cl_unsc = np.concatenate([x_cl[:n_st], x_cl[n_st:] * eft_scales])
                pv_cl = float(sign_obj * (c_p @ z_cl_unsc))
                y_cl = -T_back @ np.asarray(sol_cl.z[:n_eq], dtype=np.float64)
                dv_cl, ms_cl = _eval_unscaled_dual(y_cl)
                gap_cl = abs(pv_cl - dv_cl) / max(1.0, abs(pv_cl), abs(dv_cl))
                res_cl = float(np.linalg.norm(A_eq_raw @ z_cl_unsc - v_rhs_eff) / max(np.linalg.norm(v_rhs_eff), 1e-15))
                if res_cl <= 1e-8 and ms_cl >= -1e-9 and (gap_cl < rel_dual_gap or (res_cl <= 1e-9 and rel_eq_res > 1e-9)):
                    z_sol = z_cl_unsc
                    t_sol = np.clip(z_sol[:n_st], 0.0, 1.0)
                    rho_full = rho_lo.copy()
                    rho_full[active] = rho_lo[active] + D_act * t_sol
                    rel_eq_res = res_cl
                    primal_val = pv_cl
                    y_orig, dual_val, min_eft_slack, rel_dual_gap = y_cl, dv_cl, ms_cl, gap_cl
                    solver_used = "clarabel_lp"
                    if rel_dual_gap <= 7e-10 and rel_eq_res <= 1e-9:
                        break

    # Explicit HiGHS dual refinement LP if gap or EFT dual slack still needs tightening
    if min_eft_slack < -1e-10 or rel_dual_gap > 1e-9:
        A_t_pre = A_eq_pre[:, :n_st]
        E_pre = A_eq_pre[:, n_st:]
        c_dl = np.concatenate([-b_eq_pre, np.ones(n_st)])
        rows_dl = [sp.hstack([sp.csr_matrix(A_t_pre.T), -sp.eye(n_st)])]
        b_dl_ub = [np.zeros(n_st)]
        eq_rows_dl = []
        b_dl_eq = []
        for ie, bnd in enumerate(eft_bnds):
            row_e = sp.hstack([sp.csr_matrix(E_pre[:, ie : ie + 1].T), sp.csr_matrix((1, n_st))])
            ce_val = float(c_p_eq[n_st + ie])
            if bnd == (0.0, None):
                rows_dl.append(row_e)
                b_dl_ub.append(np.array([ce_val]))
            else:
                eq_rows_dl.append(row_e)
                b_dl_eq.append(ce_val)
        A_ub_dl = sp.vstack(rows_dl, format="csr")
        b_ub_dl = np.concatenate(b_dl_ub)
        A_eq_dl = sp.vstack(eq_rows_dl, format="csr") if eq_rows_dl else None
        b_eq_dl = np.array(b_dl_eq, dtype=np.float64) if eq_rows_dl else None
        bnds_dl = [(None, None)] * n_eq + [(0.0, None)] * n_st
        res_dl = linprog(c_dl, A_ub=A_ub_dl, b_ub=b_ub_dl, A_eq=A_eq_dl, b_eq=b_eq_dl, bounds=bnds_dl, method="highs")
        if res_dl.success and res_dl.x is not None:
            y_dl = T_back @ res_dl.x[:n_eq]
            dv_dl, ms_dl = _eval_unscaled_dual(y_dl)
            gap_dl = abs(primal_val - dv_dl) / max(1.0, abs(primal_val), abs(dv_dl))
            if ms_dl >= -1e-10 and gap_dl < rel_dual_gap:
                y_orig, dual_val, min_eft_slack, rel_dual_gap = y_dl, dv_dl, ms_dl, gap_dl
                solver_used = "highs_dual_ref"

    c_func = y_orig.copy() if sign_obj < 0 else -y_orig.copy()

    return {
        "feasible": True,
        "obj_kind": obj_kind,
        "solver_used": solver_used,
        "primal_val": primal_val,
        "dual_val": dual_val,
        "rel_dual_gap": rel_dual_gap,
        "rel_eq_res": rel_eq_res,
        "min_eft_slack": min_eft_slack,
        "g0_val": float(z_sol[n_st]),
        "a3sq_val": float(fixed_a3sq if fixed_a3sq is not None else z_sol[n_st + 1]),
        "f0_val": float(z_sol[n_st + 2]) if (has_f0 and fixed_a3sq is None) else (float(z_sol[n_st + 1]) if has_f0 else None),
        "rho": rho_full,
        "y_orig": y_orig,
        "c_func": c_func,
        "cols": cols,
        "n_bins_active": int(n_st),
        "frac_saturated_top": float(np.mean(t_sol > 0.99)),
    }


def solve_sdp_2x2_clarabel(
    sys_uv: ResidualUVSystem,
    v_rhs_l2_full: np.ndarray,
    obj_kind: str = "g0_max",
    k_zero_max: int = 3,
    include_fwd: bool = False,
    include_b3_uns: bool = False,
    rho_lo: Optional[np.ndarray] = None,
    rho_hi: Optional[np.ndarray] = None,
    fixed_a3sq: Optional[float] = None,
    parity_even_only: bool = False,
    g0_floor: Optional[float] = None,
    core_mask: Optional[np.ndarray] = None,
    core_weights: Optional[np.ndarray] = None,
    keep_mask: Optional[np.ndarray] = None,
    compute_farkas: bool = True,
) -> Dict[str, Any]:
    """Solve Level 2 coupled 2x2 PSD matrix unitarity SDP (or L2 core QP) via CLARABEL.

    By default (include_b3_uns=False), solves the IR-safe 4D helicity system
    [B2_imp, F2, B2^{(3)}, B2^{(4)}] (Curves 1, 2, 4, 5) orthogonalized against
    higher-t moments up to k_zero_max.

    Cones:
      - ZeroConeT: QR-preconditioned IR-safe sum rules
      - NonnegativeConeT: scalar bin bounds (0-, J=0,2 0+, 4-), EFT positivity (g0>=0, a3sq>=0),
        and optional g0 >= g0_floor.
      - SecondOrderConeT(3): exact 2x2 PSD box l_j I_2 <= P_j^(+) <= u_j I_2 for EVERY coupled
        even-J >= 4 (0+, 4+) pair, PLUS exact |a_3| <= sqrt(a_3^2) cone when a_3^2 is free!
    """
    basis = sys_uv.basis
    R = basis.R
    nvar_l2 = basis.nvar_l2
    n_all = len(sys_uv.W_rho)

    if keep_mask is None:
        keep_mask = np.ones(n_all, dtype=bool)
    if rho_lo is None:
        rho_lo = np.zeros(n_all, dtype=np.float64)
    if rho_hi is None:
        rho_hi = np.full(n_all, 2.0, dtype=np.float64)

    # Active scalar bins (not in coupled_pairs) and active coupled pairs
    sc_mask = np.zeros(n_all, dtype=bool)
    sc_mask[sys_uv.scalar_indices] = True
    sc_mask &= keep_mask
    sc_idx = np.where(sc_mask & (rho_hi - rho_lo > 1e-14))[0]
    n_sc = len(sc_idx)

    # Fixed scalar offset (including locked scalar bins where rho_hi == rho_lo)
    sc_fix_w = np.where(sc_mask, rho_lo * sys_uv.W_rho, 0.0)
    v_rhs_eff = v_rhs_l2_full.copy() - sc_fix_w @ sys_uv.M_l2

    act_pairs: List[Tuple[int, int, np.ndarray, float, float, float]] = []
    for idx0, idx4, m04 in sys_uv.coupled_pairs:
        if not (keep_mask[idx0] and keep_mask[idx4]):
            continue
        # Coupled pair shares cell weight W_j (check equality) and symmetric LMI bounds [lo_j, hi_j]
        lo_j = max(float(rho_lo[idx0]), float(rho_lo[idx4]))
        hi_j = min(float(rho_hi[idx0]), float(rho_hi[idx4]))
        w_j = float(sys_uv.W_rho[idx0])
        # Fixed diagonal offset lo_j * I_2:
        if lo_j > 0.0:
            v_rhs_eff = v_rhs_eff - (lo_j * w_j) * (sys_uv.M_l2[idx0] + sys_uv.M_l2[idx4])
        if hi_j - lo_j > 1e-14:
            act_pairs.append((idx0, idx4, m04, w_j, lo_j, hi_j - lo_j))
    n_cp = len(act_pairs)

    if fixed_a3sq is not None:
        v_rhs_eff = v_rhs_eff + fixed_a3sq * basis.v_a3sq_l2

    # Build projection onto subspace orthogonal to higher-t moments on Curves 4, 5
    # (dropping IR-divergent Curve 3 B3_uns unless include_b3_uns=True, and c_fwd3/c_fwd4 unless include_fwd=True)
    drop_rows = list(basis.higher_t_eqs_l2[k_zero_max])
    if not include_b3_uns:
        c3_start = 2 * (R + 1)
        for rr in range(R + 1):
            e_c3 = np.zeros(nvar_l2)
            e_c3[c3_start + rr] = 1.0
            drop_rows.append(e_c3)
    if not include_fwd:
        e_fwd3 = np.zeros(nvar_l2); e_fwd3[-2] = 1.0
        e_fwd4 = np.zeros(nvar_l2); e_fwd4[-1] = 1.0
        drop_rows.extend([e_fwd3, e_fwd4])
    if len(drop_rows) > 0:
        D_drop = np.vstack(drop_rows)  # (n_drop, nvar_l2)
        _, s_d, Vt_d = np.linalg.svd(D_drop, full_matrices=True)
        r_d = int(np.sum(s_d > 1e-12 * float(s_d[0])))
        Q_keep = Vt_d[r_d:].T  # (nvar_l2, n_proj)
    else:
        Q_keep = np.eye(nvar_l2, dtype=np.float64)

    # Project v_rhs_eff and EFT vectors into Q_keep space
    b_proj = Q_keep.T @ v_rhs_eff
    vg0_p = Q_keep.T @ basis.v_g0_l2
    va3sq_p = Q_keep.T @ basis.v_a3sq_l2
    va3_p = Q_keep.T @ basis.v_a3_l2
    vf0_p = Q_keep.T @ basis.v_f0_l2
    M_proj = sys_uv.M_l2 @ Q_keep  # (n_all, n_proj)

    # Assemble primal variable vector x_phys:
    #   [t_sc (n_sc), p_cp (n_cp), q_cp (n_cp), r_cp (n_cp), g0, (a3sq if free), a3, f0]
    off_sc = 0
    off_p = off_sc + n_sc
    off_q = off_p + n_cp
    off_r = off_q + n_cp
    off_g0 = off_r + n_cp
    if fixed_a3sq is None:
        off_a3sq = off_g0 + 1
        off_a3 = off_a3sq + 1
        off_f0 = off_a3 + 1
        n_eft = 4
    else:
        off_a3sq = -1
        off_a3 = off_g0 + 1
        off_f0 = off_a3 + 1
        n_eft = 3
    n_x = off_g0 + n_eft

    # Build equality matrix A_eq_raw * x_phys = b_proj
    col_blocks = []
    if n_sc > 0:
        d_sc = (rho_hi[sc_idx] - rho_lo[sc_idx]) * sys_uv.W_rho[sc_idx]
        A_sc = (M_proj[sc_idx] * d_sc[:, None]).T  # (n_proj, n_sc)
        col_blocks.append(A_sc)
    if n_cp > 0:
        A_p = np.column_stack([(w_j * del_j) * M_proj[idx0] for (idx0, _, _, w_j, _, del_j) in act_pairs])
        A_q = np.column_stack([(w_j * del_j) * M_proj[idx4] for (_, idx4, _, w_j, _, del_j) in act_pairs])
        A_r = np.column_stack([(w_j * del_j) * (Q_keep.T @ m04) for (_, _, m04, w_j, _, del_j) in act_pairs])
        col_blocks.extend([A_p, A_q, A_r])

    eft_cols = [-vg0_p]
    if fixed_a3sq is None:
        eft_cols.append(-va3sq_p)
    eft_cols.extend([-va3_p, -vf0_p])
    col_blocks.append(np.column_stack(eft_cols))
    A_eq_raw = np.hstack(col_blocks)

    # EFT column equilibration (preserving a3sq_hat >= a3_hat^2 cone via s_a3 = sqrt(s_a3sq))
    n_bins_x = n_sc + 3 * n_cp
    bin_norms = np.linalg.norm(A_eq_raw[:, :n_bins_x], axis=0) if n_bins_x > 0 else np.array([1.0])
    nz_bn = bin_norms[bin_norms > 1e-15]
    col_ref = float(np.median(nz_bn)) if len(nz_bn) > 0 else 1.0

    col_scales = np.ones(n_x, dtype=np.float64)
    s_g0 = col_ref / max(float(np.linalg.norm(vg0_p)), 1e-12)
    s_f0 = col_ref / max(float(np.linalg.norm(vf0_p)), 1e-12)
    s_a3 = col_ref / max(float(np.linalg.norm(va3_p)), 1e-12)
    col_scales[off_g0] = s_g0
    col_scales[off_a3] = s_a3
    col_scales[off_f0] = s_f0
    if fixed_a3sq is None:
        s_a3sq = col_ref / max(float(np.linalg.norm(va3sq_p)), 1e-12)
        col_scales[off_a3sq] = s_a3sq

    A_eq_equil = A_eq_raw * col_scales[None, :]
    row_scale = 1.0 / max(float(np.max(np.abs(A_eq_equil))), 1e-15)
    T_back_raw, _, A_eq_pre, b_eq_pre = _precondition_eq(row_scale * A_eq_equil, row_scale * b_proj, sv_rel_tol=1e-14)
    T_back = row_scale * T_back_raw
    n_eq = A_eq_pre.shape[0]

    # Build sparse Clarabel system: A_clar * x_hat + s = b_clar, s in K
    rows_l: List[np.ndarray] = []
    cols_l: List[np.ndarray] = []
    vals_l: List[np.ndarray] = []
    b_parts: List[np.ndarray] = []
    cones: List[clarabel.SupportedCone] = []
    r_ptr = 0

    def _add_coo(r_idx: np.ndarray, c_idx: np.ndarray, v: np.ndarray, n_rows: int, b_vec: np.ndarray) -> None:
        nonlocal r_ptr
        rows_l.append(r_idx + r_ptr)
        cols_l.append(c_idx)
        vals_l.append(v)
        b_parts.append(b_vec)
        r_ptr += n_rows

    # 1. ZeroConeT: A_eq_pre * x_hat = b_eq_pre
    rz, cz = np.nonzero(np.abs(A_eq_pre) > 0.0)
    _add_coo(rz, cz, A_eq_pre[rz, cz], n_eq, b_eq_pre)
    cones.append(clarabel.ZeroConeT(n_eq))

    # 2. NonnegativeConeT:
    n_nonneg = 0
    if n_sc > 0:
        idx_r = np.arange(n_sc)
        _add_coo(idx_r, idx_r + off_sc, np.full(n_sc, -1.0), n_sc, np.zeros(n_sc))
        _add_coo(idx_r, idx_r + off_sc, np.full(n_sc, +1.0), n_sc, np.ones(n_sc))
        n_nonneg += 2 * n_sc

    # g0_hat >= 0
    _add_coo(np.array([0]), np.array([off_g0]), np.array([-1.0]), 1, np.zeros(1))
    n_nonneg += 1
    if fixed_a3sq is None:
        _add_coo(np.array([0]), np.array([off_a3sq]), np.array([-1.0]), 1, np.zeros(1))
        n_nonneg += 1
    else:
        a3_lim_hat = math.sqrt(max(fixed_a3sq, 0.0)) / s_a3
        _add_coo(np.array([0, 1]), np.array([off_a3, off_a3]), np.array([+1.0, -1.0]), 2, np.array([a3_lim_hat, a3_lim_hat]))
        n_nonneg += 2
    if g0_floor is not None:
        _add_coo(np.array([0]), np.array([off_g0]), np.array([-1.0]), 1, np.array([-(g0_floor / s_g0)]))
        n_nonneg += 1

    cones.append(clarabel.NonnegativeConeT(n_nonneg))

    # 3. SecondOrderConeT(3) for every coupled pair (lower and upper 2x2 PSD cones):
    for j in range(n_cp):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        # Lower cone: s = (p + q, p - q, 2*r) in Q3 => A = [[-1,-1,0],[-1,1,0],[0,0,-2]], b = 0
        _add_coo(
            np.array([0, 0, 1, 1, 2]),
            np.array([pj, qj, pj, qj, rj]),
            np.array([-1.0, -1.0, -1.0, 1.0, -2.0]),
            3,
            np.zeros(3),
        )
        cones.append(clarabel.SecondOrderConeT(3))
        # Upper cone: s = (2 - p - q, -p + q, -2*r) in Q3 => A = [[1,1,0],[1,-1,0],[0,0,2]], b = [2,0,0]
        _add_coo(
            np.array([0, 0, 1, 1, 2]),
            np.array([pj, qj, pj, qj, rj]),
            np.array([1.0, 1.0, 1.0, -1.0, 2.0]),
            3,
            np.array([2.0, 0.0, 0.0]),
        )
        cones.append(clarabel.SecondOrderConeT(3))

    # If a3sq is free, enforce a3sq_phys >= a3_phys^2 via well-scaled O(1) cone at scale_c0 = 100.0:
    # (a3sq_phys/c0 + 1, a3sq_phys/c0 - 1, 2*a3_phys/sqrt(c0)) in Q3
    if fixed_a3sq is None:
        scale_c0 = 100.0
        alpha0 = s_a3sq / scale_c0
        beta0 = (2.0 * s_a3) / math.sqrt(scale_c0)
        _add_coo(
            np.array([0, 1, 2]),
            np.array([off_a3sq, off_a3sq, off_a3]),
            np.array([-alpha0, -alpha0, -beta0]),
            3,
            np.array([1.0, -1.0, 0.0]),
        )
        cones.append(clarabel.SecondOrderConeT(3))

    # Optional zero-cancellation auxiliary shift variables d_k = rho_k - 1 for l2_absorption_core
    n_d_aux = 0
    d_eq_rows: List[Tuple[int, float, float, float]] = []  # (orig_col, del_val, 1-lo_val, w_c)
    r_qp_pairs: List[Tuple[int, float, float]] = []        # (off_r+j, del_j, w_avg)
    qp_scale = 1.0
    if obj_kind == "l2_absorption_core":
        assert g0_floor is not None and core_mask is not None
        cw_raw = core_weights if core_weights is not None else (sys_uv.W_rho * sys_uv.G_N)
        nz_cw = cw_raw[core_mask & (cw_raw > 0)]
        qp_scale = 1.0 / max(float(np.mean(nz_cw)) if len(nz_cw) > 0 else 1.0, 1e-15)
        for k_i, idx_b in enumerate(sc_idx):
            if core_mask[idx_b]:
                lo_b = float(rho_lo[idx_b])
                del_b = float(rho_hi[idx_b] - lo_b)
                d_eq_rows.append((off_sc + k_i, del_b, 1.0 - lo_b, float(cw_raw[idx_b]) * qp_scale))
        for j, (idx0, idx4, _, _, lo_j, del_j) in enumerate(act_pairs):
            if core_mask[idx0]:
                d_eq_rows.append((off_p + j, del_j, 1.0 - lo_j, float(cw_raw[idx0]) * qp_scale))
            if core_mask[idx4]:
                d_eq_rows.append((off_q + j, del_j, 1.0 - lo_j, float(cw_raw[idx4]) * qp_scale))
            if core_mask[idx0] or core_mask[idx4]:
                w_c0 = float(cw_raw[idx0] * qp_scale if core_mask[idx0] else 0.0)
                w_c4 = float(cw_raw[idx4] * qp_scale if core_mask[idx4] else 0.0)
                r_qp_pairs.append((off_r + j, del_j, 0.5 * (w_c0 + w_c4)))
        n_d_aux = len(d_eq_rows)
        if n_d_aux > 0:
            # Append auxiliary equality ZeroConeT(n_d_aux): del * x_col - d_aux = 1 - lo
            idx_aux = np.arange(n_d_aux)
            orig_cols_d = np.array([row[0] for row in d_eq_rows], dtype=int)
            del_vals_d = np.array([row[1] for row in d_eq_rows], dtype=np.float64)
            rhs_vals_d = np.array([row[2] for row in d_eq_rows], dtype=np.float64)
            d_cols_idx = n_x + idx_aux
            rows_l.append(idx_aux + r_ptr)
            cols_l.append(orig_cols_d)
            vals_l.append(del_vals_d)
            rows_l.append(idx_aux + r_ptr)
            cols_l.append(d_cols_idx)
            vals_l.append(np.full(n_d_aux, -1.0))
            b_parts.append(rhs_vals_d)
            r_ptr += n_d_aux
            cones.append(clarabel.ZeroConeT(n_d_aux))

    n_x_tot = n_x + n_d_aux
    A_sp = sp.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(r_ptr, n_x_tot))
    b_vec = np.concatenate(b_parts)

    # Objective: 0.5 x_hat^T P x_hat + q_vec^T x_hat
    P_sp = sp.csc_matrix((n_x_tot, n_x_tot))
    q_vec = np.zeros(n_x_tot, dtype=np.float64)
    sign_obj = 1.0

    if obj_kind in ("g0_max", "g0_max_at_a3sq"):
        q_vec[off_g0] = -1.0 * s_g0
        sign_obj = -1.0
    elif obj_kind in ("g0_min", "g0_min_at_a3sq"):
        q_vec[off_g0] = +1.0 * s_g0
        sign_obj = +1.0
    elif obj_kind == "a3sq_max":
        assert fixed_a3sq is None
        q_vec[off_a3sq] = -1.0 * s_a3sq
        sign_obj = -1.0
    elif obj_kind == "a3_max_lin":
        q_vec[off_a3] = -1.0 * s_a3
        sign_obj = -1.0
    elif obj_kind == "feasibility":
        sign_obj = +1.0
    elif obj_kind == "l2_absorption_core":
        p_diag = np.zeros(n_x_tot, dtype=np.float64)
        for k_d, (_, _, _, w_d) in enumerate(d_eq_rows):
            p_diag[n_x + k_d] = 2.0 * w_d
        for col_r, del_j, w_avg in r_qp_pairs:
            p_diag[col_r] = 4.0 * w_avg * (del_j ** 2)
        P_sp = sp.diags(p_diag, format="csc")
        sign_obj = +1.0
    else:
        raise ValueError(f"Unknown SDP obj_kind={obj_kind}")

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-11
    settings.tol_gap_rel = 1e-11
    settings.tol_feas = 1e-11
    settings.max_iter = 300
    settings.equilibrate_enable = True

    solver = clarabel.DefaultSolver(P_sp, q_vec, A_sp, b_vec, cones, settings)
    sol = solver.solve()

    feasible = str(sol.status) in ("Solved", "AlmostSolved")
    if not feasible:
        return {
            "feasible": False,
            "status": str(sol.status),
            "obj_kind": obj_kind,
            "iterations": int(sol.iterations),
        }

    x_hat = np.asarray(sol.x, dtype=np.float64)[:n_x]
    x = x_hat * col_scales
    z_dual = np.asarray(sol.z, dtype=np.float64)

    primal_obj_raw = float(sol.obj_val)
    dual_obj_raw = float(sol.obj_val_dual)
    primal_val = float(sign_obj * primal_obj_raw)
    dual_val = float(sign_obj * dual_obj_raw)

    if obj_kind == "l2_absorption_core":
        primal_val /= qp_scale
        dual_val /= qp_scale

    rel_dual_gap = abs(primal_val - dual_val) / max(1.0, abs(primal_val), abs(dual_val))
    res_eq = A_eq_raw @ x - b_proj
    rel_eq_res = float(np.linalg.norm(res_eq) / max(np.linalg.norm(b_proj), 1e-15))

    rho_full = rho_lo.copy()
    if n_sc > 0:
        t_sc = np.clip(x[off_sc : off_sc + n_sc], 0.0, 1.0)
        rho_full[sc_idx] = rho_lo[sc_idx] + (rho_hi[sc_idx] - rho_lo[sc_idx]) * t_sc

    worst_psd_eig = 0.0
    max_rho_mix = 0.0
    for j, (idx0, idx4, _, _, lo_j, del_j) in enumerate(act_pairs):
        pj = float(x[off_p + j])
        qj = float(x[off_q + j])
        rj = float(x[off_r + j])
        rho_0p = lo_j + del_j * pj
        rho_4p = lo_j + del_j * qj
        rho_mx = del_j * rj
        rho_full[idx0] = rho_0p
        rho_full[idx4] = rho_4p
        max_rho_mix = max(max_rho_mix, abs(rho_mx))
        e_lo = 0.5 * (pj + qj - math.hypot(pj - qj, 2.0 * rj))
        e_hi = 0.5 * ((2.0 - pj - qj) - math.hypot(pj - qj, 2.0 * rj))
        worst_psd_eig = min(worst_psd_eig, e_lo, e_hi)

    y_pre = z_dual[:n_eq]
    y_proj = -T_back @ y_pre
    y_l2_orig = Q_keep @ y_proj
    c_func_l2 = y_l2_orig.copy() if sign_obj < 0 else -y_l2_orig.copy()

    return {
        "feasible": True,
        "status": str(sol.status),
        "obj_kind": obj_kind,
        "primal_val": primal_val,
        "dual_val": dual_val,
        "rel_dual_gap": rel_dual_gap,
        "rel_eq_res": rel_eq_res,
        "worst_psd_eig": worst_psd_eig,
        "max_rho_mix": max_rho_mix,
        "g0_val": float(x[off_g0]),
        "a3sq_val": float(fixed_a3sq if fixed_a3sq is not None else x[off_a3sq]),
        "a3_val": float(x[off_a3]),
        "f0_val": float(x[off_f0]),
        "rho": rho_full,
        "c_func_l2": c_func_l2,
        "iterations": int(sol.iterations),
        "n_sc": n_sc,
        "n_cp": n_cp,
    }


def evaluate_dual_on_vs(
    c_func: np.ndarray,
    v_vs_uv: np.ndarray,
    v_g0: np.ndarray,
    v_rhs: Optional[np.ndarray] = None,
    cols: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Evaluate optimal g0_max dual functional on Type II Virasoro-Shapiro UV vector."""
    if cols is not None:
        c_loc = c_func
        v_vs = v_vs_uv[cols]
        vg = v_g0[cols]
        vr = v_rhs[cols] if v_rhs is not None else None
    else:
        c_loc = c_func
        v_vs = v_vs_uv
        vg = v_g0
        vr = v_rhs
    dot_uv = float(c_loc @ v_vs)
    dot_sum = float(c_loc @ (v_vs + G0_VS * vg))
    norm_c = max(float(np.linalg.norm(c_loc)), 1e-30)
    out = {
        "c_dot_vs_uv": dot_uv,
        "c_dot_vs_sum": dot_sum,
        "c_dot_vs_uv_normed": dot_uv / norm_c,
        "c_dot_vs_sum_normed": dot_sum / norm_c,
        "c_dot_vg0": float(c_loc @ vg),
    }
    if vr is not None:
        out["c_dot_rhs"] = float(c_loc @ vr)
    return out


def _run_self_test() -> None:
    """Verify R=8 HiGHS LP & CLARABEL 2x2 SDP duality gap <= 1e-9 across G_N, Farkas, and VS containment."""
    t0 = time.time()
    basis = build_smearing_basis(R=8, p_ir=0.01, p_max=0.85)
    lp_worst_gap = 0.0
    for model_t in ("ir_full_plus_uv", "ir_rs_plus_uv"):
        for G_N_t in (0.001, 0.01, 0.1, 1.0):
            sys_t = build_residual_uv_system(
                basis, G_N=G_N_t, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=300.0, n_s_main=55, n_s_tail=15, j_disc_cap=60, b_bins_per_s=20
            )
            eik_t = build_dynamical_eikonal_vector(basis, G_N=G_N_t, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model=model_t)
            vr_t = basis.v_pole_l1 - eik_t["v_tot_l1"]
            rm = solve_lp_certified(sys_t, vr_t, obj_kind="g0_max")
            rn = solve_lp_certified(sys_t, vr_t, obj_kind="g0_min")
            ra = solve_lp_certified(sys_t, vr_t, obj_kind="a3sq_max")
            assert rm["feasible"] and rn["feasible"] and ra["feasible"], f"LP failed at G_N={G_N_t} {model_t}"
            g_loc = max(rm["rel_dual_gap"], rn["rel_dual_gap"], ra["rel_dual_gap"])
            lp_worst_gap = max(lp_worst_gap, g_loc)
            assert g_loc <= 1e-9, f"LP gap {g_loc} > 1e-9 at G_N={G_N_t} {model_t}"
            assert rm["rel_eq_res"] <= 1e-9, f"LP res {rm['rel_eq_res']} at G_N={G_N_t}"
            assert rn["primal_val"] - 1e-8 <= G0_VS <= rm["primal_val"] + 1e-8, f"VS outside LP at G_N={G_N_t}"

    # CLARABEL 2x2 PSD SDP checks across G_N in {0.01, 0.1, 1.0} (ir_rs_plus_uv, k_zero_max=3)
    sdp_worst_gap = 0.0
    sdp_worst_eig = 0.0
    rep_sdp = {}
    for G_N_s in (0.01, 0.1, 1.0):
        sys_s = build_residual_uv_system(
            basis, G_N=G_N_s, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=250.0, n_s_main=45, n_s_tail=12, j_disc_cap=50, b_bins_per_s=16
        )
        eik_s = build_dynamical_eikonal_vector(basis, G_N=G_N_s, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model="ir_rs_plus_uv")
        vr1 = basis.v_pole_l1 - eik_s["v_tot_l1"]
        vr2 = basis.v_pole_l2 - eik_s["v_tot_l2"]
        r_m = solve_lp_certified(sys_s, vr1, obj_kind="g0_max")
        s_m = solve_sdp_2x2_clarabel(sys_s, vr2, obj_kind="g0_max", k_zero_max=3)
        s_n = solve_sdp_2x2_clarabel(sys_s, vr2, obj_kind="g0_min", k_zero_max=3)
        s_a = solve_sdp_2x2_clarabel(sys_s, vr2, obj_kind="a3sq_max", k_zero_max=3)
        s_al = solve_sdp_2x2_clarabel(sys_s, vr2, obj_kind="a3_max_lin", k_zero_max=3)
        assert s_m["feasible"] and s_n["feasible"] and s_a["feasible"] and s_al["feasible"], f"SDP failed at G_N={G_N_s}"
        g_s = max(s_m["rel_dual_gap"], s_n["rel_dual_gap"], s_a["rel_dual_gap"], s_al["rel_dual_gap"])
        sdp_worst_gap = max(sdp_worst_gap, g_s)
        sdp_worst_eig = min(sdp_worst_eig, s_m["worst_psd_eig"], s_n["worst_psd_eig"], s_a["worst_psd_eig"], s_al["worst_psd_eig"])
        assert g_s <= 1e-9, f"SDP gap {g_s} > 1e-9 at G_N={G_N_s}"
        assert s_m["rel_eq_res"] <= 1e-9, f"SDP res {s_m['rel_eq_res']}"
        assert sdp_worst_eig >= -1e-9, f"SDP eig violation {sdp_worst_eig}"
        assert s_m["primal_val"] <= r_m["primal_val"] * 1.005, f"SDP upper exceeded LP significantly: {s_m['primal_val']} vs {r_m['primal_val']}"
        assert s_al["primal_val"] <= math.sqrt(max(s_a["primal_val"], 0.0)) + 1e-5
        assert s_n["primal_val"] <= G0_VS <= s_m["primal_val"], f"VS outside SDP at G_N={G_N_s}"
        if G_N_s == 0.1:
            rep_sdp = {"r_max": r_m["primal_val"], "s_min": s_n["primal_val"], "s_max": s_m["primal_val"], "s_a3": s_a["primal_val"], "s_a3_lin": s_al["primal_val"]}
            core_m = sys_s.b_over_rs <= 1.5
            r_l1c = solve_lp_certified(sys_s, vr1, obj_kind="l1_absorption_core", g0_floor=0.99 * r_m["primal_val"], core_mask=core_m)
            s_l2c = solve_sdp_2x2_clarabel(sys_s, vr2, obj_kind="l2_absorption_core", k_zero_max=3, g0_floor=0.99 * s_m["primal_val"], core_mask=core_m)
            assert r_l1c["feasible"] and s_l2c["feasible"]
            assert s_l2c["rel_dual_gap"] <= 1e-8 and s_l2c["worst_psd_eig"] >= -1e-9

    # Farkas infeasibility check (strict-gap G_N=2.0 uv_only above Planck wall)
    sys_inf = build_residual_uv_system(
        basis, G_N=2.0, r_min=3.0, b_min=2.0, j_eik_min=20, s_grid_max=250.0, n_s_main=30, n_s_tail=8, j_disc_cap=40, b_bins_per_s=12
    )
    eik_inf = build_dynamical_eikonal_vector(basis, G_N=2.0, r_min=3.0, b_min=2.0, j_eik_min=20, phase_mode="k0", eik_model="uv_only")
    r_inf = solve_lp_certified(sys_inf, basis.v_pole_l1 - eik_inf["v_tot_l1"], obj_kind="g0_max")
    assert not r_inf["feasible"] and r_inf["farkas"]["certified_infeasible"], f"Farkas failed: {r_inf}"

    append_decision(
        "Step3_Solvers",
        "Verify R=8 certified HiGHS LP + CLARABEL 2x2 PSD SDP (Curves 1,2,4,5) gap <= 1e-9 across G_N=0.001..1.0, Farkas, and VS containment",
        f"LP_worst_gap={lp_worst_gap:.2e}, SDP_worst_gap={sdp_worst_gap:.2e}, SDP_worst_eig={sdp_worst_eig:.2e}, R8_GN0.1_LP_g0max={rep_sdp['r_max']:.3f}, SDP_g0=[{rep_sdp['s_min']:.3f},{rep_sdp['s_max']:.3f}], a3_lin={rep_sdp['s_a3_lin']:.3f}",
        "PASS_CERTIFIED_SOLVERS",
        "Extend unrestricted_b in core_4d_eikonal_bootstrap and run Attack 2 campaign",
    )
    print(
        f"[solvers_lp_sdp PASS ({time.time() - t0:.2f}s)] "
        f"LP_worst_gap={lp_worst_gap:.2e} | SDP_worst_gap={sdp_worst_gap:.2e} eig={sdp_worst_eig:.2e} | "
        f"R=8 GN=0.1: LP_g0max={rep_sdp['r_max']:.4f}, SDP_g0=[{rep_sdp['s_min']:.4f}, {rep_sdp['s_max']:.4f}], "
        f"a3sq<={rep_sdp['s_a3']:.4f}, a3<={rep_sdp['s_a3_lin']:.4f}"
    )


if __name__ == "__main__":
    _run_self_test()
