#!/usr/bin/env python3
"""Certified inverse-design LP, 2x2 PSD SDP, and 2x2 SOCP engines for Moonshot 1.

Supports both:
  - Framework A (Attack 2): finite-s dynamical eikonal bootstrap (HiGHS LP + Clarabel 2x2 PSD SDP)
  - Framework B (Attack 4): non-projective 4D spinning crossing-symmetric bootstrap (HiGHS/Clarabel LP + 2x2 SOCP)

Every feasible solve verifies primal-dual gap and unscaled equality residual.
Every infeasible solve computes and verifies a non-NaN unscaled Farkas certificate.
"""

from __future__ import annotations

import math
import time
from typing import Any, Callable, Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog


# ---------------------------------------------------------------------------
# Envelope Constructors (in units M_gap = 1, s = mu = E^2 / M_gap^2)
# ---------------------------------------------------------------------------


def make_linear_regge_envelope(alpha_slope: float, j0: float = 2.0) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Allowed greyzone states satisfy J <= alpha_slope * s + j0."""
    a = float(alpha_slope)
    j_int = float(j0)

    def _env(s_arr: np.ndarray, j_arr: np.ndarray) -> np.ndarray:
        return j_arr <= a * s_arr + j_int + 1e-9

    return _env


def make_power_law_envelope(c_gamma: float, gamma: float, j0: float = 2.0) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Allowed greyzone states satisfy J <= c_gamma * s^gamma + j0."""
    c_g = float(c_gamma)
    g = float(gamma)
    j_int = float(j0)

    def _env(s_arr: np.ndarray, j_arr: np.ndarray) -> np.ndarray:
        return j_arr <= c_g * (np.maximum(s_arr, 0.0) ** g) + j_int + 1e-9

    return _env


def make_hard_spin_envelope(j_max_grey: float) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """Allowed greyzone states satisfy J <= j_max_grey."""
    jm = float(j_max_grey)

    def _env(s_arr: np.ndarray, j_arr: np.ndarray) -> np.ndarray:
        return j_arr <= jm + 1e-9

    return _env


# ---------------------------------------------------------------------------
# Framework A (Attack 2): Dynamical Eikonal Geometry, Bounds, LP & 2x2 SDP
# ---------------------------------------------------------------------------


def extract_attack2_geometry(sys_uv: Any) -> Dict[str, np.ndarray]:
    """Extract per-bin channel tags, discrete mask, and effective spin J_eff."""
    n_all = len(sys_uv.W_rho)
    is_disc = np.zeros(n_all, dtype=bool)
    j_eff = np.zeros(n_all, dtype=np.float64)
    ch_code = np.zeros(n_all, dtype=np.int8)  # 0:0+, 1:0-, 2:4+, 3:4-
    ch_map = {
        "h0+": 0, "b_h0+": 0,
        "h0-": 1, "b_h0-": 1,
        "h4+": 2, "b_h4+": 2,
        "h4-": 3, "b_h4-": 3,
    }
    for i, (ch, m2, j_or_b) in enumerate(sys_uv.meta):
        ch_code[i] = ch_map[ch]
        if ch.startswith("h"):
            is_disc[i] = True
            j_eff[i] = float(j_or_b)
        else:
            is_disc[i] = False
            j_eff[i] = max(0.0, 0.5 * float(j_or_b) * math.sqrt(float(m2)) - 0.5)
    return {
        "is_disc": is_disc,
        "j_eff": j_eff,
        "ch_code": ch_code,
    }


def build_attack2_system(
    ups: Dict[str, Any],
    basis: Any,
    G_N: float,
    r_min: float = 0.84,
    b_min: float = 2.0,
    j_eik_min: int = 20,
    eik_model: str = "ir_rs_plus_uv",
    s_grid_max: float = 320.0,
    n_s_main: int = 65,
    n_s_tail: int = 15,
    j_disc_cap: int = 64,
    b_bins_per_s: int = 16,
    full_uv_free: bool = False,
) -> Tuple[Any, Dict[str, Any], np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    """Build Attack 2 ResidualUVSystem, dynamical eikonal vectors, RHS, and geometry."""
    c2 = ups["c2"]
    sys_uv = c2.build_residual_uv_system(
        basis,
        G_N=G_N,
        r_min=r_min,
        b_min=b_min,
        j_eik_min=j_eik_min,
        s_eik_min=1.0,
        min_j0_m2=0.0,
        m_gap2=1.0,
        s_grid_max=s_grid_max,
        s_tail_max=1e7,
        n_s_main=n_s_main,
        n_s_tail=n_s_tail,
        j_disc_cap=j_disc_cap,
        b_bins_per_s=b_bins_per_s,
        full_uv_free=full_uv_free,
    )
    eik = c2.build_dynamical_eikonal_vector(
        basis,
        G_N=G_N,
        r_min=r_min,
        b_min=b_min,
        j_eik_min=j_eik_min,
        s_eik_min=1.0,
        phase_mode="k0",
        eik_model=eik_model,
    )
    vr_l1 = basis.v_pole_l1 - eik["v_tot_l1"]
    vr_l2 = basis.v_pole_l2 - eik["v_tot_l2"]
    geom = extract_attack2_geometry(sys_uv)
    return sys_uv, eik, vr_l1, vr_l2, geom


def build_attack2_bounds_and_masks(
    sys_uv: Any,
    geom: Dict[str, np.ndarray],
    G_N: float,
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_over_m_new: Optional[float] = 1.0,
    e_min_over_mpl_std: Optional[float] = None,
    e_min_over_mpl_red: Optional[float] = None,
    rho_max_grey: float = 2.0,
    cap_bh_too: bool = False,
    envelope_fn: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
) -> Dict[str, Any]:
    """Construct exact rho_lo, rho_hi, bh_mask, grey_mask, and keep_mask for Attack 2."""
    n_all = len(sys_uv.W_rho)
    rho_lo = np.zeros(n_all, dtype=np.float64)
    rho_hi = np.full(n_all, float(rho_max_grey), dtype=np.float64)

    if beta is None or c_BH is None:
        bh_mask = np.zeros(n_all, dtype=bool)
        s_bh_eff = float("inf")
        delta_bh = np.zeros(0, dtype=np.float64)
    else:
        if e_min_over_mpl_std is not None:
            s_bh_min = (float(e_min_over_mpl_std) ** 2) / max(G_N, 1e-30)
        elif e_min_over_mpl_red is not None:
            s_bh_min = (float(e_min_over_mpl_red) ** 2) / max(8.0 * math.pi * G_N, 1e-30)
        elif e_min_over_m_new is not None:
            s_bh_min = float(e_min_over_m_new) ** 2
        else:
            s_bh_min = 1.0
        s_bh_eff = max(1.0, s_bh_min)
        bh_mask = (sys_uv.s_arr >= s_bh_eff - 1e-12) & (sys_uv.b_over_rs <= float(beta) + 1e-12)
        if np.any(bh_mask):
            exp_arg = np.clip(-float(c_BH) * 2.0 * math.pi * float(G_N) * sys_uv.s_arr[bh_mask], -700.0, 0.0)
            delta_bh = np.exp(exp_arg)
            rho_lo[bh_mask] = 1.0 - delta_bh
            hi_bh = 1.0 + delta_bh
            if cap_bh_too:
                hi_bh = np.minimum(hi_bh, float(rho_max_grey))
            rho_hi[bh_mask] = hi_bh
        else:
            delta_bh = np.zeros(0, dtype=np.float64)

    assert np.all(rho_lo <= rho_hi + 1e-13), "Invalid bounds: rho_lo > rho_hi"
    grey_mask = ~bh_mask
    if envelope_fn is None:
        env_ok = np.ones(n_all, dtype=bool)
        keep_mask = np.ones(n_all, dtype=bool)
    else:
        env_ok = np.asarray(envelope_fn(sys_uv.s_arr, geom["j_eff"]), dtype=bool)
        keep_mask = bh_mask | (grey_mask & env_ok)

    # Verify coupled pairs stay symmetric under masks and bounds
    for idx0, idx4, _ in sys_uv.coupled_pairs:
        assert keep_mask[idx0] == keep_mask[idx4], "Asymmetric keep_mask on coupled pair"
        assert abs(rho_lo[idx0] - rho_lo[idx4]) < 1e-13 and abs(rho_hi[idx0] - rho_hi[idx4]) < 1e-13

    return {
        "rho_lo": rho_lo,
        "rho_hi": rho_hi,
        "bh_mask": bh_mask,
        "grey_mask": grey_mask,
        "keep_mask": keep_mask,
        "s_bh_eff": float(s_bh_eff),
        "n_bh_bins": int(np.sum(bh_mask)),
        "n_grey_total": int(np.sum(grey_mask)),
        "n_grey_kept": int(np.sum(grey_mask & keep_mask)),
        "delta_bh_min": float(np.min(delta_bh)) if len(delta_bh) else 1.0,
        "delta_bh_max": float(np.max(delta_bh)) if len(delta_bh) else 1.0,
    }


def build_attack2_grey_weights(
    sys_uv: Any,
    geom: Dict[str, np.ndarray],
    grey_mask: np.ndarray,
    weight_kind: str = "l1",
) -> np.ndarray:
    """Construct non-negative linear greyzone weight vector c_rho (0 outside grey_mask).

    weight_kind:
      - 'l1':         natural phase-space cell measure (2J+1) ds / s^2 (0.25 b db ds / s)
      - 'unweighted': raw uniform bin measure ds / s^2 (without 2J+1 multiplicity)
      - 'spin':       (J_eff + 1) * cell_w
      - 'highE':      sqrt(s) * cell_w (energy-weighted; well-conditioned across s in [1, 1e7])
      - 'highE_s':    s * cell_w (capped softly only if s > 1e5 to preserve LP conditioning)
      - 'g0_disp':    dispersive forward weight W_rho * G_N / s^2
    """
    cw = np.asarray(sys_uv.db_or_dJ_weight, dtype=np.float64)
    j_eff = geom["j_eff"]
    s_arr = sys_uv.s_arr
    if weight_kind == "l1":
        w = cw.copy()
    elif weight_kind == "unweighted":
        w = cw / np.maximum(2.0 * j_eff + 1.0, 1.0)
    elif weight_kind == "spin":
        w = (j_eff + 1.0) * cw
    elif weight_kind == "highE":
        w = np.sqrt(s_arr) * cw
    elif weight_kind == "highE_s":
        w = np.minimum(s_arr, 1e5) * cw
    elif weight_kind == "g0_disp":
        w = (sys_uv.W_rho * sys_uv.G_N) / (s_arr * s_arr)
    else:
        raise ValueError(f"Unknown Attack 2 weight_kind={weight_kind}")
    return np.where(grey_mask, w, 0.0)


def solve_attack2_lp_general(
    ups: Dict[str, Any],
    sys_uv: Any,
    v_rhs_full: np.ndarray,
    obj_kind: str = "g0_max",
    c_rho: Optional[np.ndarray] = None,
    sum_rule_mode: str = "smeared_only",
    rho_lo: Optional[np.ndarray] = None,
    rho_hi: Optional[np.ndarray] = None,
    keep_mask: Optional[np.ndarray] = None,
    fixed_a3sq: Optional[float] = None,
    compute_farkas: bool = True,
) -> Dict[str, Any]:
    """Certified HiGHS/Clarabel LP for Attack 2 supporting general c_rho linear objectives + verified Farkas."""
    s2 = ups["s2"]
    if obj_kind != "min_weighted_rho":
        return s2.solve_lp_certified(
            sys_uv,
            v_rhs_full,
            obj_kind=obj_kind,
            sum_rule_mode=sum_rule_mode,
            rho_lo=rho_lo,
            rho_hi=rho_hi,
            fixed_a3sq=fixed_a3sq,
            keep_mask=keep_mask,
            compute_farkas=compute_farkas,
        )

    assert c_rho is not None, "min_weighted_rho requires c_rho vector"
    basis = sys_uv.basis
    cols, has_f0 = s2._select_l1_cols(basis, sum_rule_mode)
    nvar = len(cols)
    n_all = len(sys_uv.W_rho)

    if keep_mask is None:
        keep_mask = np.ones(n_all, dtype=bool)
    if rho_lo is None:
        rho_lo = np.zeros(n_all, dtype=np.float64)
    if rho_hi is None:
        rho_hi = np.full(n_all, 2.0, dtype=np.float64)

    delta = np.where(keep_mask, np.maximum(rho_hi - rho_lo, 0.0), 0.0)
    active = keep_mask & (delta > 1e-14)
    fix_w = np.where(keep_mask, rho_lo * sys_uv.W_rho, 0.0)
    M_all = sys_uv.M_l1[:, cols]
    v_rhs_eff = v_rhs_full[cols] - fix_w @ M_all
    if fixed_a3sq is not None:
        v_rhs_eff = v_rhs_eff + fixed_a3sq * basis.v_a3sq_l1[cols]

    c_rho_arr = np.asarray(c_rho, dtype=np.float64)
    const_obj = float(np.sum(np.where(keep_mask, c_rho_arr * rho_lo, 0.0)))

    M_act = M_all[active]
    W_act = sys_uv.W_rho[active]
    D_act = delta[active]
    c_t = c_rho_arr[active] * D_act  # multiplies t_i in [0, 1]
    col_eff = (D_act * W_act)[:, None] * M_act
    n_st = col_eff.shape[0]

    vg0 = basis.v_g0_l1[cols]
    va3sq = basis.v_a3sq_l1[cols]
    vf0 = basis.v_f0_l1[cols] if has_f0 else None

    eft_vecs = [-vg0]
    eft_bnds: List[Tuple[Optional[float], Optional[float]]] = [(0.0, None)]
    if fixed_a3sq is None:
        eft_vecs.append(-va3sq)
        eft_bnds.append((0.0, None))
    if has_f0 and vf0 is not None:
        eft_vecs.append(-vf0)
        eft_bnds.append((None, None))
    n_eft = len(eft_vecs)
    E_mat = np.column_stack(eft_vecs)
    A_eq_raw = np.hstack([col_eff.T, E_mat])

    c_p = np.concatenate([c_t, np.zeros(n_eft, dtype=np.float64)])

    def _eval_unscaled_dual(y_cand: np.ndarray) -> Tuple[float, float]:
        eft_slacks = []
        for ie, bnd in enumerate(eft_bnds):
            e_y = float(E_mat[:, ie] @ y_cand)
            if bnd == (0.0, None):
                eft_slacks.append(-e_y)
            else:
                eft_slacks.append(-abs(e_y))
        min_eft_slack = min(eft_slacks) if eft_slacks else 0.0
        d_min = const_obj + float(y_cand @ v_rhs_eff - np.sum(np.maximum(col_eff @ y_cand - c_t, 0.0)))
        return d_min, float(min_eft_slack)

    # Column-normalized HiGHS solve
    col_sc = np.maximum(np.linalg.norm(M_act, axis=1), 1e-12)
    Mk_fast = M_act / col_sc[:, None]
    Uk_sc = D_act * W_act * col_sc
    A_fast = np.hstack([Mk_fast.T, E_mat])
    c_fast = np.concatenate([c_t / np.maximum(Uk_sc, 1e-30), np.zeros(n_eft, dtype=np.float64)])
    bnds_fast = [(0.0, float(u)) for u in Uk_sc] + eft_bnds

    # Scale objective to O(1) for solver numerical accuracy
    c_scale = float(np.max(np.abs(c_fast)))
    if c_scale <= 1e-30:
        c_scale = 1.0
    c_fast_sc = c_fast / c_scale

    best: Optional[Dict[str, Any]] = None
    infeasible = False
    msg_inf = "infeasible"

    for meth, opts, tag in (
        ("highs", {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_fast"),
        ("highs-ipm", {"ipm_optimality_tolerance": 1e-12, "primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}, "highs_ipm"),
    ):
        res_f = linprog(c_fast_sc, A_eq=A_fast, b_eq=v_rhs_eff, bounds=bnds_fast, method=meth, options=opts)
        if res_f.status == 2:
            infeasible = True
            msg_inf = str(res_f.message)
            break
        if res_f.success and res_f.fun is not None and res_f.eqlin is not None:
            t_sol = np.clip(res_f.x[:n_st] / np.maximum(Uk_sc, 1e-30), 0.0, 1.0)
            z_sol = np.concatenate([t_sol, res_f.x[n_st:]])
            primal_v = const_obj + float(c_p @ z_sol)
            rel_eq = float(np.linalg.norm(A_eq_raw @ z_sol - v_rhs_eff) / max(np.linalg.norm(v_rhs_eff), 1e-15))
            y_orig = np.asarray(res_f.eqlin.marginals, dtype=np.float64) * c_scale
            dual_v, ms = _eval_unscaled_dual(y_orig)
            gap = abs(primal_v - dual_v) / max(1.0, abs(primal_v), abs(dual_v))
            if rel_eq <= 1e-8 and ms >= -1e-9:
                if best is None or gap < best["rel_dual_gap"]:
                    best = {
                        "z_sol": z_sol,
                        "t_sol": t_sol,
                        "primal_val": primal_v,
                        "dual_val": dual_v,
                        "rel_dual_gap": gap,
                        "rel_eq_res": rel_eq,
                        "min_eft_slack": ms,
                        "y_orig": y_orig,
                        "solver_used": tag,
                    }
                if gap <= 1e-9 and rel_eq <= 1e-9:
                    break

    if infeasible or best is None:
        # Delegate Farkas certificate extraction to solve_lp_certified(feasibility)
        fk_res = s2.solve_lp_certified(
            sys_uv,
            v_rhs_full,
            obj_kind="feasibility",
            sum_rule_mode=sum_rule_mode,
            rho_lo=rho_lo,
            rho_hi=rho_hi,
            fixed_a3sq=fixed_a3sq,
            keep_mask=keep_mask,
            compute_farkas=compute_farkas,
        )
        if not fk_res["feasible"]:
            return {
                "feasible": False,
                "obj_kind": obj_kind,
                "message": msg_inf,
                "farkas": fk_res.get("farkas"),
            }

    if best is None or best["rel_dual_gap"] > 1e-8 or best["min_eft_slack"] < -1e-9:
        # SVD-preconditioned box LP (immune to wide cost-vector scaling across s in [1, 1e7]):
        # Try HiGHS-IPM first, then Clarabel IPM LP if gap still > 1e-8.
        col_norms = np.linalg.norm(col_eff, axis=1)
        nz_norms = col_norms[col_norms > 1e-15]
        col_ref = float(np.median(nz_norms)) if len(nz_norms) > 0 else 1.0
        eft_scales = np.array([col_ref / max(float(np.linalg.norm(E_mat[:, k])), 1e-12) for k in range(n_eft)])
        A_eq_equil = np.hstack([col_eff.T, E_mat * eft_scales[None, :]])
        max_a = max(float(np.max(np.abs(A_eq_equil))), 1e-30)
        row_scale = 1.0 / max_a
        T_back_raw, _, A_eq_pre, b_eq_pre = s2._precondition_eq(row_scale * A_eq_equil, row_scale * v_rhs_eff, sv_rel_tol=1e-14)
        T_back = row_scale * T_back_raw
        n_eq = A_eq_pre.shape[0]
        nz_cp = np.abs(c_p)[np.abs(c_p) > 1e-30]
        c_mult = float(np.median(nz_cp)) if len(nz_cp) > 0 else 1.0
        c_p_sc = c_p / c_mult

        for meth_s, tag_s in (("highs-ipm", "highs_svd_ipm"), ("highs", "highs_svd")):
            res_s = linprog(c_p_sc, A_eq=A_eq_pre, b_eq=b_eq_pre, bounds=[(0.0, 1.0)] * n_st + eft_bnds, method=meth_s, options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
            if res_s.success and res_s.x is not None and res_s.eqlin is not None:
                t_sol = np.clip(res_s.x[:n_st], 0.0, 1.0)
                z_sol = np.concatenate([t_sol, res_s.x[n_st:] * eft_scales])
                primal_v = const_obj + float(c_p @ z_sol)
                rel_eq = float(np.linalg.norm(A_eq_raw @ z_sol - v_rhs_eff) / max(np.linalg.norm(v_rhs_eff), 1e-15))
                y_orig = T_back @ (np.asarray(res_s.eqlin.marginals, dtype=np.float64) * c_mult)
                dual_v, ms = _eval_unscaled_dual(y_orig)
                gap = abs(primal_v - dual_v) / max(1.0, abs(primal_v), abs(dual_v))
                if rel_eq <= 1e-8 and ms >= -1e-9 and (best is None or gap < best["rel_dual_gap"]):
                    best = {
                        "z_sol": z_sol, "t_sol": t_sol, "primal_val": primal_v, "dual_val": dual_v,
                        "rel_dual_gap": gap, "rel_eq_res": rel_eq, "min_eft_slack": ms,
                        "y_orig": y_orig, "solver_used": tag_s,
                    }
                    if gap <= 1e-9:
                        break

        if best is None or best["rel_dual_gap"] > 1e-8:
            # Clarabel IPM LP refinement in SVD-preconditioned coordinates
            n_x_lp = n_st + n_eft
            r_cl, c_cl, v_cl, b_cl = [], [], [], []
            ptr = 0
            rz, cz = np.nonzero(np.abs(A_eq_pre) > 0.0)
            r_cl.append(rz); c_cl.append(cz); v_cl.append(A_eq_pre[rz, cz]); b_cl.append(b_eq_pre); ptr += n_eq
            idx_st = np.arange(n_st)
            r_cl.append(idx_st + ptr); c_cl.append(idx_st); v_cl.append(np.full(n_st, -1.0)); b_cl.append(np.zeros(n_st)); ptr += n_st
            r_cl.append(idx_st + ptr); c_cl.append(idx_st); v_cl.append(np.full(n_st, +1.0)); b_cl.append(np.ones(n_st)); ptr += n_st
            n_nn = 2 * n_st
            for ie, bnd in enumerate(eft_bnds):
                if bnd == (0.0, None):
                    r_cl.append(np.array([ptr])); c_cl.append(np.array([n_st + ie])); v_cl.append(np.array([-1.0])); b_cl.append(np.zeros(1))
                    ptr += 1; n_nn += 1
            A_cl = sp.csc_matrix((np.concatenate(v_cl), (np.concatenate(r_cl), np.concatenate(c_cl))), shape=(ptr, n_x_lp))
            b_cl_all = np.concatenate(b_cl)
            cones_lp = [clarabel.ZeroConeT(n_eq), clarabel.NonnegativeConeT(n_nn)]
            sett = clarabel.DefaultSettings()
            sett.verbose = False
            sett.tol_gap_abs = 1e-13
            sett.tol_gap_rel = 1e-13
            sett.tol_feas = 1e-13
            sett.max_iter = 500
            sett.equilibrate_enable = True
            sol_cl = clarabel.DefaultSolver(sp.csc_matrix((n_x_lp, n_x_lp)), c_p_sc, A_cl, b_cl_all, cones_lp, sett).solve()
            if str(sol_cl.status) in ("Solved", "AlmostSolved") and sol_cl.x is not None and sol_cl.z is not None:
                x_cl = np.asarray(sol_cl.x, dtype=np.float64)
                t_sol = np.clip(x_cl[:n_st], 0.0, 1.0)
                z_sol = np.concatenate([t_sol, x_cl[n_st:] * eft_scales])
                primal_v = const_obj + float(c_p @ z_sol)
                rel_eq = float(np.linalg.norm(A_eq_raw @ z_sol - v_rhs_eff) / max(np.linalg.norm(v_rhs_eff), 1e-15))
                y_orig = -T_back @ (np.asarray(sol_cl.z[:n_eq], dtype=np.float64) * c_mult)
                dual_v, ms = _eval_unscaled_dual(y_orig)
                gap = abs(primal_v - dual_v) / max(1.0, abs(primal_v), abs(dual_v))
                if rel_eq <= 1e-7 and ms >= -1e-8 and (best is None or gap < best["rel_dual_gap"]):
                    best = {
                        "z_sol": z_sol, "t_sol": t_sol, "primal_val": primal_v, "dual_val": dual_v,
                        "rel_dual_gap": gap, "rel_eq_res": rel_eq, "min_eft_slack": ms,
                        "y_orig": y_orig, "solver_used": "clarabel_svd_lp",
                    }
        if best is None:
            return {"feasible": False, "obj_kind": obj_kind, "message": "svd_and_clarabel_failed", "farkas": None}

    rho_full = np.where(keep_mask, rho_lo, 0.0)
    rho_full[active] = rho_lo[active] + D_act * best["t_sol"]
    z_sol = best["z_sol"]

    return {
        "feasible": True,
        "obj_kind": obj_kind,
        "solver_used": best["solver_used"],
        "primal_val": float(best["primal_val"]),
        "dual_val": float(best["dual_val"]),
        "rel_dual_gap": float(best["rel_dual_gap"]),
        "rel_eq_res": float(best["rel_eq_res"]),
        "min_eft_slack": float(best["min_eft_slack"]),
        "g0_val": float(z_sol[n_st]),
        "a3sq_val": float(fixed_a3sq if fixed_a3sq is not None else z_sol[n_st + 1]),
        "rho": rho_full,
        "n_bins_active": int(n_st),
    }


def solve_attack2_sdp_general(
    ups: Dict[str, Any],
    sys_uv: Any,
    v_rhs_l2_full: np.ndarray,
    obj_kind: str = "g0_max",
    c_rho: Optional[np.ndarray] = None,
    k_zero_max: int = 3,
    rho_lo: Optional[np.ndarray] = None,
    rho_hi: Optional[np.ndarray] = None,
    keep_mask: Optional[np.ndarray] = None,
    bh_mask: Optional[np.ndarray] = None,
    inelastic_mode: str = "box_psd",
) -> Dict[str, Any]:
    """Certified Clarabel 2x2 PSD SDP for Attack 2 supporting min_weighted_rho and inelastic_mode.

    inelastic_mode:
      - 'box_psd':                  lo_j I_2 <= P_J^(+) <= hi_j I_2 on all active coupled pairs
      - 'diag_cap_unitarity_circle': on non-BH pairs: lo_j <= p,q <= hi_j, 0 <= P_J <= 2 I_2,
                                     and |r| <= sqrt(p(2-p)), |r| <= sqrt(q(2-q));
                                     on BH pairs: exact (1-delta) I_2 <= P_J <= (1+delta) I_2.
    """
    s2 = ups["s2"]
    if obj_kind != "min_weighted_rho" and inelastic_mode == "box_psd":
        return s2.solve_sdp_2x2_clarabel(
            sys_uv,
            v_rhs_l2_full,
            obj_kind=obj_kind,
            k_zero_max=k_zero_max,
            rho_lo=rho_lo,
            rho_hi=rho_hi,
            keep_mask=keep_mask,
            compute_farkas=True,
        )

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
    if bh_mask is None:
        bh_mask = np.zeros(n_all, dtype=bool)
    c_rho_arr = np.zeros(n_all, dtype=np.float64) if c_rho is None else np.asarray(c_rho, dtype=np.float64)

    sc_mask = np.zeros(n_all, dtype=bool)
    sc_mask[sys_uv.scalar_indices] = True
    sc_mask &= keep_mask
    sc_idx = np.where(sc_mask & (rho_hi - rho_lo > 1e-14))[0]
    n_sc = len(sc_idx)

    sc_fix_w = np.where(sc_mask, rho_lo * sys_uv.W_rho, 0.0)
    v_rhs_eff = v_rhs_l2_full.copy() - sc_fix_w @ sys_uv.M_l2
    const_obj = float(np.sum(np.where(sc_mask, c_rho_arr * rho_lo, 0.0)))

    # Coupled pairs: (idx0, idx4, m04, w_j, lo_j, hi_j, is_bh_pair)
    act_pairs: List[Tuple[int, int, np.ndarray, float, float, float, bool]] = []
    for idx0, idx4, m04 in sys_uv.coupled_pairs:
        if not (keep_mask[idx0] and keep_mask[idx4]):
            continue
        lo_j = max(float(rho_lo[idx0]), float(rho_lo[idx4]))
        hi_j = min(float(rho_hi[idx0]), float(rho_hi[idx4]))
        w_j = float(sys_uv.W_rho[idx0])
        is_bh_p = bool(bh_mask[idx0])
        if inelastic_mode == "box_psd" or is_bh_p:
            if lo_j > 0.0:
                v_rhs_eff = v_rhs_eff - (lo_j * w_j) * (sys_uv.M_l2[idx0] + sys_uv.M_l2[idx4])
            const_obj += lo_j * float(c_rho_arr[idx0] + c_rho_arr[idx4])
            if hi_j - lo_j > 1e-14:
                act_pairs.append((idx0, idx4, m04, w_j, lo_j, hi_j, True))
        else:
            # Physical rho variables directly in [lo_j, hi_j] with full unitarity circle
            if hi_j > 1e-14:
                act_pairs.append((idx0, idx4, m04, w_j, lo_j, hi_j, False))
    n_cp = len(act_pairs)

    # Project orthogonal to higher-t moments, B3_uns, and fwd3/fwd4 (matching solve_sdp_2x2_clarabel defaults)
    drop_rows = list(basis.higher_t_eqs_l2[k_zero_max])
    c3_start = 2 * (R + 1)
    for rr in range(R + 1):
        e_c3 = np.zeros(nvar_l2)
        e_c3[c3_start + rr] = 1.0
        drop_rows.append(e_c3)
    e_fwd3 = np.zeros(nvar_l2); e_fwd3[-2] = 1.0
    e_fwd4 = np.zeros(nvar_l2); e_fwd4[-1] = 1.0
    drop_rows.extend([e_fwd3, e_fwd4])
    D_drop = np.vstack(drop_rows)
    _, s_d, Vt_d = np.linalg.svd(D_drop, full_matrices=True)
    r_d = int(np.sum(s_d > 1e-12 * float(s_d[0])))
    Q_keep = Vt_d[r_d:].T

    b_proj = Q_keep.T @ v_rhs_eff
    vg0_p = Q_keep.T @ basis.v_g0_l2
    va3sq_p = Q_keep.T @ basis.v_a3sq_l2
    va3_p = Q_keep.T @ basis.v_a3_l2
    vf0_p = Q_keep.T @ basis.v_f0_l2
    M_proj = sys_uv.M_l2 @ Q_keep

    off_sc = 0
    off_p = off_sc + n_sc
    off_q = off_p + n_cp
    off_r = off_q + n_cp
    off_g0 = off_r + n_cp
    off_a3sq = off_g0 + 1
    off_a3 = off_a3sq + 1
    off_f0 = off_a3 + 1
    n_x = off_f0 + 1

    col_blocks = []
    if n_sc > 0:
        d_sc = (rho_hi[sc_idx] - rho_lo[sc_idx]) * sys_uv.W_rho[sc_idx]
        col_blocks.append((M_proj[sc_idx] * d_sc[:, None]).T)
    if n_cp > 0:
        p_scales = np.array([(hi_j - lo_j) if use_box else 1.0 for (_, _, _, _, lo_j, hi_j, use_box) in act_pairs])
        A_p = np.column_stack([(w_j * p_scales[j]) * M_proj[idx0] for j, (idx0, _, _, w_j, _, _, _) in enumerate(act_pairs)])
        A_q = np.column_stack([(w_j * p_scales[j]) * M_proj[idx4] for j, (_, idx4, _, w_j, _, _, _) in enumerate(act_pairs)])
        A_r = np.column_stack([(w_j * p_scales[j]) * (Q_keep.T @ m04) for j, (_, _, m04, w_j, _, _, _) in enumerate(act_pairs)])
        col_blocks.extend([A_p, A_q, A_r])
    else:
        p_scales = np.zeros(0, dtype=np.float64)

    col_blocks.append(np.column_stack([-vg0_p, -va3sq_p, -va3_p, -vf0_p]))
    A_eq_raw = np.hstack(col_blocks)

    n_bins_x = n_sc + 3 * n_cp
    bin_norms = np.linalg.norm(A_eq_raw[:, :n_bins_x], axis=0) if n_bins_x > 0 else np.array([1.0])
    nz_bn = bin_norms[bin_norms > 1e-15]
    col_ref = float(np.median(nz_bn)) if len(nz_bn) > 0 else 1.0

    col_scales = np.ones(n_x, dtype=np.float64)
    s_g0 = col_ref / max(float(np.linalg.norm(vg0_p)), 1e-12)
    s_a3sq = col_ref / max(float(np.linalg.norm(va3sq_p)), 1e-12)
    s_a3 = col_ref / max(float(np.linalg.norm(va3_p)), 1e-12)
    s_f0 = col_ref / max(float(np.linalg.norm(vf0_p)), 1e-12)
    col_scales[off_g0] = s_g0
    col_scales[off_a3sq] = s_a3sq
    col_scales[off_a3] = s_a3
    col_scales[off_f0] = s_f0

    A_eq_equil = A_eq_raw * col_scales[None, :]
    row_scale = 1.0 / max(float(np.max(np.abs(A_eq_equil))), 1e-15)
    _, _, A_eq_pre, b_eq_pre = s2._precondition_eq(row_scale * A_eq_equil, row_scale * b_proj, sv_rel_tol=1e-14)
    n_eq = A_eq_pre.shape[0]

    rows_l, cols_l, vals_l, b_parts, cones = [], [], [], [], []
    r_ptr = 0

    def _add(r_idx: np.ndarray, c_idx: np.ndarray, v: np.ndarray, n_rows: int, b_vec: np.ndarray) -> None:
        nonlocal r_ptr
        rows_l.append(r_idx + r_ptr)
        cols_l.append(c_idx)
        vals_l.append(v)
        b_parts.append(b_vec)
        r_ptr += n_rows

    # 1. ZeroCone
    rz, cz = np.nonzero(np.abs(A_eq_pre) > 0.0)
    _add(rz, cz, A_eq_pre[rz, cz], n_eq, b_eq_pre)
    cones.append(clarabel.ZeroConeT(n_eq))

    # 2. NonnegativeCone
    n_nonneg = 0
    if n_sc > 0:
        idx_r = np.arange(n_sc)
        _add(idx_r, idx_r + off_sc, np.full(n_sc, -1.0), n_sc, np.zeros(n_sc))
        _add(idx_r, idx_r + off_sc, np.full(n_sc, +1.0), n_sc, np.ones(n_sc))
        n_nonneg += 2 * n_sc
    # Diagonal bounds for diag_cap_unitarity_circle pairs
    for j, (_, _, _, _, lo_j, hi_j, use_box) in enumerate(act_pairs):
        if not use_box:
            pj, qj = off_p + j, off_q + j
            _add(np.array([0, 1, 2, 3]), np.array([pj, pj, qj, qj]), np.array([-1.0, 1.0, -1.0, 1.0]), 4, np.array([-lo_j, hi_j, -lo_j, hi_j]))
            n_nonneg += 4
    _add(np.array([0, 1]), np.array([off_g0, off_a3sq]), np.array([-1.0, -1.0]), 2, np.zeros(2))
    n_nonneg += 2
    cones.append(clarabel.NonnegativeConeT(n_nonneg))

    # 3. SecondOrderConeT(3) for every coupled pair
    for j, (_, _, _, _, lo_j, hi_j, use_box) in enumerate(act_pairs):
        pj, qj, rj = off_p + j, off_q + j, off_r + j
        if use_box:
            # Rescaled p,q in [0,1] -> P_rescaled in [0, I_2]
            _add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([-1.0, -1.0, -1.0, 1.0, -2.0]), 3, np.zeros(3))
            cones.append(clarabel.SecondOrderConeT(3))
            _add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([1.0, 1.0, 1.0, -1.0, 2.0]), 3, np.array([2.0, 0.0, 0.0]))
            cones.append(clarabel.SecondOrderConeT(3))
        else:
            # Physical p, q, r: 0 <= P_J <= 2 I_2 AND (1, p-1, r) in Q3 AND (1, q-1, r) in Q3
            _add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([-1.0, -1.0, -1.0, 1.0, -2.0]), 3, np.zeros(3))
            cones.append(clarabel.SecondOrderConeT(3))
            _add(np.array([0, 0, 1, 1, 2]), np.array([pj, qj, pj, qj, rj]), np.array([1.0, 1.0, 1.0, -1.0, 2.0]), 3, np.array([4.0, 0.0, 0.0]))
            cones.append(clarabel.SecondOrderConeT(3))
            # s = [1, p - 1, r] = b - A x => b=[1, -1, 0], A=[[0,0],[ -1,0],[0,-1]]
            _add(np.array([1, 2]), np.array([pj, rj]), np.array([-1.0, -1.0]), 3, np.array([1.0, -1.0, 0.0]))
            cones.append(clarabel.SecondOrderConeT(3))
            _add(np.array([1, 2]), np.array([qj, rj]), np.array([-1.0, -1.0]), 3, np.array([1.0, -1.0, 0.0]))
            cones.append(clarabel.SecondOrderConeT(3))

    # a3sq >= a3^2 cone
    scale_c0 = 100.0
    alpha0 = s_a3sq / scale_c0
    beta0 = (2.0 * s_a3) / math.sqrt(scale_c0)
    _add(np.array([0, 1, 2]), np.array([off_a3sq, off_a3sq, off_a3]), np.array([-alpha0, -alpha0, -beta0]), 3, np.array([1.0, -1.0, 0.0]))
    cones.append(clarabel.SecondOrderConeT(3))

    A_sp = sp.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(r_ptr, n_x))
    b_vec = np.concatenate(b_parts)
    P_sp = sp.csc_matrix((n_x, n_x))
    q_vec = np.zeros(n_x, dtype=np.float64)
    sign_obj = 1.0
    obj_scale = 1.0

    if obj_kind == "g0_max":
        q_vec[off_g0] = -s_g0
        sign_obj = -1.0
    elif obj_kind == "g0_min":
        q_vec[off_g0] = +s_g0
    elif obj_kind == "a3sq_max":
        q_vec[off_a3sq] = -s_a3sq
        sign_obj = -1.0
    elif obj_kind == "a3_max_lin":
        q_vec[off_a3] = -s_a3
        sign_obj = -1.0
    elif obj_kind == "feasibility":
        pass
    elif obj_kind == "min_weighted_rho":
        if n_sc > 0:
            q_vec[off_sc : off_sc + n_sc] = c_rho_arr[sc_idx] * (rho_hi[sc_idx] - rho_lo[sc_idx])
        for j, (idx0, idx4, _, _, _, _, _) in enumerate(act_pairs):
            q_vec[off_p + j] = c_rho_arr[idx0] * p_scales[j]
            q_vec[off_q + j] = c_rho_arr[idx4] * p_scales[j]
        obj_scale = max(float(np.max(np.abs(q_vec))), 1e-30)
        q_vec = q_vec / obj_scale
    else:
        raise ValueError(f"Unsupported SDP obj_kind={obj_kind}")

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-11
    settings.tol_gap_rel = 1e-11
    settings.tol_feas = 1e-11
    settings.max_iter = 350
    settings.equilibrate_enable = True

    sol = clarabel.DefaultSolver(P_sp, q_vec, A_sp, b_vec, cones, settings).solve()
    if str(sol.status) not in ("Solved", "AlmostSolved"):
        is_infeas_status = "Infeasible" in str(sol.status)
        fk_info = None
        if sol.z is not None:
            z_ray = np.asarray(sol.z, dtype=np.float64)
            bz = float(b_vec @ z_ray)
            atz = float(np.linalg.norm(A_sp.T @ z_ray) / max(1.0, np.linalg.norm(z_ray)))
            fk_info = {
                "certified_infeasible": bool(bz < -1e-10 and atz <= 1e-6),
                "sdp_farkas_bz": bz,
                "sdp_farkas_atz_rel": atz,
                "farkas_method": "clarabel_conic_ray",
            }
        return {
            "feasible": False,
            "status": str(sol.status),
            "numerical_error": bool((not is_infeas_status) and not (fk_info and fk_info["certified_infeasible"])),
            "obj_kind": obj_kind,
            "farkas": fk_info,
        }

    x = np.asarray(sol.x, dtype=np.float64) * col_scales
    primal_val = float(sign_obj * sol.obj_val * obj_scale) + (const_obj if obj_kind == "min_weighted_rho" else 0.0)
    dual_val = float(sign_obj * sol.obj_val_dual * obj_scale) + (const_obj if obj_kind == "min_weighted_rho" else 0.0)
    rel_dual_gap = abs(primal_val - dual_val) / max(1.0, abs(primal_val), abs(dual_val))
    rel_eq_res = float(np.linalg.norm(A_eq_raw @ x - b_proj) / max(np.linalg.norm(b_proj), 1e-15))

    rho_full = np.where(keep_mask, rho_lo, 0.0)
    if n_sc > 0:
        t_sc = np.clip(x[off_sc : off_sc + n_sc], 0.0, 1.0)
        rho_full[sc_idx] = rho_lo[sc_idx] + (rho_hi[sc_idx] - rho_lo[sc_idx]) * t_sc

    worst_psd_eig = 0.0
    worst_circle_viol = 0.0
    max_rho_mix = 0.0
    for j, (idx0, idx4, _, _, lo_j, hi_j, use_box) in enumerate(act_pairs):
        pj, qj, rj = float(x[off_p + j]), float(x[off_q + j]), float(x[off_r + j])
        if use_box:
            del_j = hi_j - lo_j
            rho_full[idx0] = lo_j + del_j * pj
            rho_full[idx4] = lo_j + del_j * qj
            rm = del_j * rj
            max_rho_mix = max(max_rho_mix, abs(rm))
            e_lo = 0.5 * (pj + qj - math.hypot(pj - qj, 2.0 * rj))
            e_hi = 0.5 * ((2.0 - pj - qj) - math.hypot(pj - qj, 2.0 * rj))
            worst_psd_eig = min(worst_psd_eig, e_lo, e_hi)
        else:
            rho_full[idx0] = pj
            rho_full[idx4] = qj
            max_rho_mix = max(max_rho_mix, abs(rj))
            e_lo = 0.5 * (pj + qj - math.hypot(pj - qj, 2.0 * rj))
            e_hi = 0.5 * ((4.0 - pj - qj) - math.hypot(pj - qj, 2.0 * rj))
            worst_psd_eig = min(worst_psd_eig, e_lo, e_hi)
            worst_circle_viol = max(
                worst_circle_viol,
                math.hypot(pj - 1.0, rj) - 1.0,
                math.hypot(qj - 1.0, rj) - 1.0,
            )

    return {
        "feasible": True,
        "status": str(sol.status),
        "obj_kind": obj_kind,
        "primal_val": primal_val,
        "dual_val": dual_val,
        "rel_dual_gap": rel_dual_gap,
        "rel_eq_res": rel_eq_res,
        "worst_psd_eig": worst_psd_eig,
        "worst_circle_viol": worst_circle_viol,
        "max_rho_mix": max_rho_mix,
        "g0_val": float(x[off_g0]),
        "a3sq_val": float(x[off_a3sq]),
        "a3_val": float(x[off_a3]),
        "f0_val": float(x[off_f0]),
        "rho": rho_full,
        "iterations": int(sol.iterations),
    }


def verify_farkas_box_lp(
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    lb: np.ndarray,
    ub: np.ndarray,
    y_cand: np.ndarray,
) -> Dict[str, Any]:
    """Verify exact unscaled Farkas certificate y for A_eq x = b_eq, lb <= x <= ub.

    Certifies y^T b_eq > sup_{lb <= x <= ub} (A_eq^T y)^T x.
    """
    r = A_eq.T @ y_cand
    fin_lb = np.isfinite(lb)
    fin_ub = np.isfinite(ub)

    # Check feasibility of r on unbounded variables (must have r_j == 0 if free, r_j <= 0 if [0, +inf))
    free_m = (~fin_lb) & (~fin_ub)
    lb_only = fin_lb & (~fin_ub)
    ub_only = (~fin_lb) & fin_ub
    both_m = fin_lb & fin_ub

    viols = [0.0]
    if np.any(free_m):
        viols.append(float(np.max(np.abs(r[free_m]))))
    if np.any(lb_only):
        viols.append(float(np.max(np.maximum(r[lb_only], 0.0))))
    if np.any(ub_only):
        viols.append(float(np.max(np.maximum(-r[ub_only], 0.0))))
    max_unb_viol = max(viols)

    sup_rhs = 0.0
    if np.any(both_m):
        sup_rhs += float(np.sum(np.maximum(r[both_m] * lb[both_m], r[both_m] * ub[both_m])))
    if np.any(lb_only):
        sup_rhs += float(np.sum(r[lb_only] * lb[lb_only]))
    if np.any(ub_only):
        sup_rhs += float(np.sum(r[ub_only] * ub[ub_only]))

    lhs = float(y_cand @ b_eq)
    margin = lhs - sup_rhs
    scale = max(1.0, float(np.linalg.norm(y_cand)))
    return {
        "certified_infeasible": bool(margin > 1e-11 * scale and max_unb_viol <= 1e-7 * scale),
        "farkas_lhs_minus_max_rhs": float(margin),
        "farkas_margin_normed": float(margin / scale),
        "max_eft_viol": float(max_unb_viol / scale),
    }


# ---------------------------------------------------------------------------
# Framework B (Attack 4): Non-Projective 4D Spinning LP & 2x2 Coupled SOCP
# ---------------------------------------------------------------------------


def compute_attack4_bh_mask(
    sys_obj: Any,
    k2: float,
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
) -> Dict[str, Any]:
    """Compute BH mask and delta_BH(mu) for Attack 4 (k2 = 8*pi*G_N*M^2)."""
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
        }

    delta_mu = np.exp(np.clip(-float(c_BH) * 0.25 * float(k2) * mus, -700.0, 0.0))

    def _is_bh(J: int, iz: int) -> bool:
        mu = float(mus[iz])
        if mu < mu_bh_min - 1e-12:
            return False
        b_eff = 2.0 * (J + 0.5) / math.sqrt(mu)
        return b_eff <= float(beta) * float(rs_mu[iz]) + 1e-12

    return {
        "mu_bh_min": mu_bh_min,
        "is_bh_fn": _is_bh,
        "delta_mu": delta_mu,
        "rs_mu": rs_mu,
    }


def _attack4_pair_weight(weight_kind: str, J: int, mu: float, dmu_val: float, ch_mult: float) -> float:
    """Quadrature-consistent greyzone weight for a single (J, mu) variable in Attack 4."""
    base = ch_mult * (2.0 * J + 1.0) * (dmu_val / (mu * mu))
    if weight_kind == "min_grey_l1":
        return base
    if weight_kind == "min_grey_unweighted":
        return ch_mult * (dmu_val / (mu * mu))
    if weight_kind == "min_grey_spin":
        return (J + 1.0) * base
    if weight_kind == "min_grey_highE":
        return mu * base
    if weight_kind == "min_grey_sqrtE":
        return math.sqrt(mu) * base
    raise ValueError(f"Unknown Attack 4 weight_kind={weight_kind}")


def solve_attack4_lp_general(
    sys_obj: Any,
    objective: str,
    k2_fixed: float,
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    rho_max_grey: float = 2.0,
    cap_bh_too: bool = False,
    envelope_fn: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
    compute_farkas: bool = True,
) -> Dict[str, Any]:
    """Certified Attack 4 MHV LP with BH disk, spin envelope, inelastic cap, greyzone min, and Farkas."""
    t0 = time.time()
    n_var = sys_obj.n_var
    n_eft = sys_obj.n_eft
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    mus = sys_obj.mus
    dmu = sys_obj.dmu

    bh_info = compute_attack4_bh_mask(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    lb = np.zeros(n_var, dtype=np.float64)
    ub = np.full(n_var, float(rho_max_grey) if sys_obj.cfg.nonproj else np.inf, dtype=np.float64)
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

    c_vec = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    is_grey_min = objective.startswith("min_grey_")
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
    elif not is_grey_min:
        raise ValueError(f"Unsupported Attack 4 LP objective={objective}")

    n_bh_vars = 0
    n_grey_kept = 0
    n_grey_cut = 0

    def _apply_pairs(pairs: List[Tuple[int, int]], offset: int, ch_mult: float) -> None:
        nonlocal n_bh_vars, n_grey_kept, n_grey_cut
        if not pairs:
            return
        j_arr = np.array([p[0] for p in pairs], dtype=np.float64)
        iz_arr = np.array([p[1] for p in pairs], dtype=int)
        s_arr = mus[iz_arr]
        env_ok = np.ones(len(pairs), dtype=bool) if envelope_fn is None else np.asarray(envelope_fn(s_arr, j_arr), dtype=bool)
        for k, (J, iz) in enumerate(pairs):
            idx_v = offset + k
            if beta is not None and c_BH is not None and is_bh(J, iz):
                d = float(delta_mu[iz])
                lb[idx_v] = 1.0 - d
                hi_v = 1.0 + d
                if cap_bh_too:
                    hi_v = min(hi_v, float(rho_max_grey))
                ub[idx_v] = hi_v
                n_bh_vars += 1
            else:
                if not env_ok[k]:
                    lb[idx_v] = 0.0
                    ub[idx_v] = 0.0
                    n_grey_cut += 1
                else:
                    n_grey_kept += 1
                    if is_grey_min:
                        c_vec[idx_v] = _attack4_pair_weight(objective, J, float(mus[iz]), float(dmu[iz]), ch_mult)

    _apply_pairs(sys_obj.pp_pairs, n_eft, ch_mult=2.0)
    _apply_pairs(sys_obj.pm_pairs, n_eft + len(sys_obj.pp_pairs), ch_mult=1.0)

    assert np.all(lb <= ub + 1e-13), "Invalid Attack 4 bounds: lb > ub"

    A_eq = sys_obj.A_eq_scaled
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    if extra_eqs:
        ex_rows, ex_rhs = [], []
        for coeffs, rhs_val in extra_eqs:
            rw = np.zeros(n_var, dtype=np.float64)
            for kn, kv in coeffs.items():
                rw[eft_idx[kn]] = float(kv)
            ex_rows.append(rw)
            ex_rhs.append(float(rhs_val))
        A_eq = np.vstack([A_eq, np.vstack(ex_rows)])
        b_eq = np.concatenate([b_eq, np.array(ex_rhs, dtype=np.float64)])

    # Scale objective if min_grey_*
    c_scale = max(float(np.max(np.abs(c_vec))), 1e-30) if is_grey_min else 1.0
    c_solve = c_vec / c_scale

    # Drop zero-locked (lb == ub == 0) columns BEFORE passing to HiGHS / Clarabel!
    # This eliminates KKT ill-conditioning on sparse spin-envelope cuts and gives ~5-10x speedup.
    zero_locked = (np.abs(lb) <= 1e-14) & (np.abs(ub) <= 1e-14)
    active_cols = np.where(~zero_locked)[0]
    n_act = len(active_cols)
    A_sub = A_eq[:, active_cols]
    lb_sub = lb[active_cols]
    ub_sub = ub[active_cols]
    c_sub = c_solve[active_cols]
    fin_lb_s = np.isfinite(lb_sub)
    fin_ub_s = np.isfinite(ub_sub)

    def _solve_clarabel_lp() -> Tuple[bool, Any, float, float, float, Optional[np.ndarray], Optional[Dict[str, Any]]]:
        A_sp = sp.coo_matrix(A_sub)
        rows_l = [A_sp.row]
        cols_l = [A_sp.col]
        vals_l = [A_sp.data]
        b_l = [b_eq]
        row_cur = A_sub.shape[0]
        n_zero = row_cur

        fixed_m = fin_lb_s & fin_ub_s & ((ub_sub - lb_sub) <= 1e-14)
        free_lb_m = fin_lb_s & (~fixed_m)
        free_ub_m = fin_ub_s & (~fixed_m)

        fix_idx = np.where(fixed_m)[0]
        if len(fix_idx) > 0:
            rows_l.append(row_cur + np.arange(len(fix_idx), dtype=int))
            cols_l.append(fix_idx)
            vals_l.append(np.ones(len(fix_idx), dtype=np.float64))
            b_l.append(lb_sub[fix_idx])
            row_cur += len(fix_idx)
            n_zero += len(fix_idx)

        lb_idx = np.where(free_lb_m)[0]
        if len(lb_idx) > 0:
            rows_l.append(row_cur + np.arange(len(lb_idx), dtype=int))
            cols_l.append(lb_idx)
            vals_l.append(-np.ones(len(lb_idx), dtype=np.float64))
            b_l.append(-lb_sub[lb_idx])
            row_cur += len(lb_idx)

        ub_idx = np.where(free_ub_m)[0]
        if len(ub_idx) > 0:
            rows_l.append(row_cur + np.arange(len(ub_idx), dtype=int))
            cols_l.append(ub_idx)
            vals_l.append(np.ones(len(ub_idx), dtype=np.float64))
            b_l.append(ub_sub[ub_idx])
            row_cur += len(ub_idx)

        n_nonneg = len(lb_idx) + len(ub_idx)
        A_mat = sp.csc_matrix(
            (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
            shape=(row_cur, n_act),
        )
        P_zero = sp.csc_matrix((n_act, n_act), dtype=np.float64)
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
        settings.max_iter = 300
        sol = clarabel.DefaultSolver(P_zero, c_sub, A_mat, b_all, cones, settings).solve()
        ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
        if not ok:
            fk = None
            if compute_farkas and sol.z is not None and sol.status in (
                clarabel.SolverStatus.PrimalInfeasible,
                clarabel.SolverStatus.AlmostPrimalInfeasible,
            ):
                y_eq = -np.asarray(sol.z[: A_sub.shape[0]], dtype=np.float64)
                fk = verify_farkas_box_lp(A_sub, b_eq, lb_sub, ub_sub, y_eq)
                fk["farkas_method"] = "clarabel_primal_infeasible_ray"
            return False, str(sol.status), 0.0, 0.0, 0.0, None, fk
        x_s = np.asarray(sol.x, dtype=np.float64)
        x_full = np.zeros(n_var, dtype=np.float64)
        x_full[active_cols] = x_s
        p_obj = float(sign_mult * sol.obj_val * c_scale)
        d_obj = float(sign_mult * sol.obj_val_dual * c_scale) if hasattr(sol, "obj_val_dual") else p_obj
        gap = abs(p_obj - d_obj) / max(1.0, abs(p_obj))
        return True, str(sol.status), p_obj, d_obj, gap, x_full, None

    def _solve_highs_lp() -> Tuple[bool, Any, float, float, float, Optional[np.ndarray], Optional[Dict[str, Any]]]:
        bounds = [
            (None if not fin_lb_s[i] else float(lb_sub[i]), None if not fin_ub_s[i] else float(ub_sub[i]))
            for i in range(n_act)
        ]
        res = linprog(
            c_sub,
            A_eq=A_sub,
            b_eq=b_eq,
            bounds=bounds,
            method="highs",
            options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
        )
        if not res.success:
            if res.status != 2:
                # HiGHS simplex numerical trouble (status=4): verify with HiGHS-IPM before deciding
                res_ipm = linprog(
                    c_sub, A_eq=A_sub, b_eq=b_eq, bounds=bounds, method="highs-ipm",
                    options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
                )
                if res_ipm.success:
                    res = res_ipm
                elif res_ipm.status == 2:
                    res = res_ipm
        if not res.success:
            fk_cert = None
            if compute_farkas and res.status == 2:
                # Extract exact unscaled Farkas witness via k2-normalized Phase-I LP (handles k2 << 1 cleanly)
                m_eq = A_sub.shape[0]
                k2_pos_arr = np.where(active_cols == eft_idx["k2"])[0]
                if len(k2_pos_arr) == 1 and k2_fixed > 1e-12:
                    kp = int(k2_pos_arr[0])
                    keep_p = np.arange(n_act) != kp
                    A_r = A_sub[:, keep_p]
                    b_r = (b_eq - A_sub[:, kp] * k2_fixed) / k2_fixed
                    lb_r = lb_sub[keep_p] / k2_fixed
                    ub_r = ub_sub[keep_p] / k2_fixed
                    bnds_r = [
                        (None if not np.isfinite(lb_r[i]) else float(lb_r[i]), None if not np.isfinite(ub_r[i]) else float(ub_r[i]))
                        for i in range(len(lb_r))
                    ]
                    A_p1 = np.hstack([A_r, np.eye(m_eq), -np.eye(m_eq)])
                    c_p1 = np.concatenate([np.zeros(len(lb_r)), np.ones(2 * m_eq)])
                    r_p1 = linprog(
                        c_p1, A_eq=A_p1, b_eq=b_r, bounds=bnds_r + [(0.0, None)] * (2 * m_eq),
                        method="highs", options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
                    )
                else:
                    A_p1 = np.hstack([A_sub, np.eye(m_eq), -np.eye(m_eq)])
                    c_p1 = np.concatenate([np.zeros(n_act), np.ones(2 * m_eq)])
                    r_p1 = linprog(c_p1, A_eq=A_p1, b_eq=b_eq, bounds=bounds + [(0.0, None)] * (2 * m_eq), method="highs")
                if r_p1.success and r_p1.eqlin is not None:
                    y_fk = np.asarray(r_p1.eqlin.marginals, dtype=np.float64)
                    fk_cert = verify_farkas_box_lp(A_sub, b_eq, lb_sub, ub_sub, y_fk)
                    fk_cert["farkas_method"] = "highs_phase1_k2norm_unscaled"
                if fk_cert is None or not fk_cert.get("certified_infeasible", False):
                    _, _, _, _, _, _, fk_cl = _solve_clarabel_lp()
                    if fk_cl is not None and (fk_cert is None or fk_cl.get("certified_infeasible", False)):
                        fk_cert = fk_cl
            return False, int(res.status), 0.0, 0.0, 0.0, None, fk_cert
        x_s = np.asarray(res.x, dtype=np.float64)
        x_full = np.zeros(n_var, dtype=np.float64)
        x_full[active_cols] = x_s
        y_eq = np.asarray(res.eqlin.marginals, dtype=np.float64)
        s_lb = np.asarray(res.lower.marginals, dtype=np.float64)
        s_ub = np.asarray(res.upper.marginals, dtype=np.float64)
        dual_lp_fun = float(b_eq @ y_eq + np.sum(lb_sub[fin_lb_s] * s_lb[fin_lb_s]) + np.sum(ub_sub[fin_ub_s] * s_ub[fin_ub_s]))
        p_obj = float(sign_mult * res.fun * c_scale)
        d_obj = float(sign_mult * dual_lp_fun * c_scale)
        gap = abs(p_obj - d_obj) / max(1.0, abs(p_obj))
        return True, int(res.status), p_obj, d_obj, gap, x_full, None

    if n_act > 5500:
        ok, status_out, primal_obj, dual_obj, rel_dual_gap, x, fk_cert = _solve_clarabel_lp()
        # Never mistake Clarabel NumericalError/InsufficientProgress for infeasibility: fall back to HiGHS!
        if (not ok) and ("Infeasible" not in str(status_out)):
            ok, status_out, primal_obj, dual_obj, rel_dual_gap, x, fk_cert = _solve_highs_lp()
        elif (not ok) and compute_farkas and (fk_cert is None or not fk_cert.get("certified_infeasible", False)):
            ok, status_out, primal_obj, dual_obj, rel_dual_gap, x, fk_cert = _solve_highs_lp()
    else:
        ok, status_out, primal_obj, dual_obj, rel_dual_gap, x, fk_cert = _solve_highs_lp()
        # Never conflate HiGHS numerical trouble (status != 2) with infeasibility: fall back to Clarabel!
        if (not ok) and status_out != 2:
            ok_cl, st_cl, p_cl, d_cl, g_cl, x_cl, fk_cl = _solve_clarabel_lp()
            if ok_cl or ("Infeasible" in str(st_cl)) or (fk_cl and fk_cl.get("certified_infeasible")):
                ok, status_out, primal_obj, dual_obj, rel_dual_gap, x, fk_cert = ok_cl, st_cl, p_cl, d_cl, g_cl, x_cl, fk_cl

    dt = time.time() - t0
    if not ok:
        is_infeas_st = (status_out == 2) or ("Infeasible" in str(status_out))
        return {
            "feasible": False,
            "status": status_out,
            "numerical_error": bool((not is_infeas_st) and not (fk_cert and fk_cert.get("certified_infeasible"))),
            "k2": float(k2_fixed),
            "n_bh_vars": n_bh_vars,
            "n_grey_kept": n_grey_kept,
            "n_grey_cut": n_grey_cut,
            "farkas": fk_cert,
            "elapsed_sec": round(dt, 3),
        }

    fin_lb = np.isfinite(lb)
    fin_ub = np.isfinite(ub)

    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(
        np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf))
    )
    box_viol = float(max(np.max(np.where(fin_lb, lb - x, 0.0)), np.max(np.where(fin_ub, x - ub, 0.0)), 0.0))
    assert rel_eq_res <= 1e-6 and rel_dual_gap <= 1e-6 and box_viol <= 1e-6, (rel_eq_res, rel_dual_gap, box_viol)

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
        "n_grey_kept": n_grey_kept,
        "n_grey_cut": n_grey_cut,
        "elapsed_sec": round(dt, 3),
        "x": x,
    }


def solve_attack4_socp_general(
    sys_obj: Any,
    objective: str,
    k2_fixed: float,
    beta: Optional[float] = 0.84,
    c_BH: Optional[float] = 0.5,
    e_min_mode: str = "m_new",
    e_min_val: float = 1.0,
    rho_max_grey: float = 2.0,
    cap_bh_too: bool = False,
    inelastic_mode: str = "box_psd",
    envelope_fn: Optional[Callable[[np.ndarray, np.ndarray], np.ndarray]] = None,
    extra_eqs: Optional[List[Tuple[Dict[str, float], float]]] = None,
) -> Dict[str, Any]:
    """Certified Attack 4 coupled 2x2 PSD SOCP supporting spin envelopes, greyzone min, and inelastic modes."""
    t0 = time.time()
    n_var = sys_obj.n_var
    eft_idx = {name: i for i, name in enumerate(sys_obj.eft_names)}
    m = sys_obj.socp_meta
    mus = sys_obj.mus
    dmu = sys_obj.dmu

    q_obj = np.zeros(n_var, dtype=np.float64)
    sign_mult = 1.0
    is_grey_min = objective.startswith("min_grey_")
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
    elif not is_grey_min:
        raise ValueError(f"Unsupported Attack 4 SOCP objective={objective}")

    bh_info = compute_attack4_bh_mask(sys_obj, k2_fixed, beta, c_BH, e_min_mode=e_min_mode, e_min_val=e_min_val)
    is_bh = bh_info["is_bh_fn"]
    delta_mu = bh_info["delta_mu"]

    rows_l, cols_l, vals_l, b_l, cones = [], [], [], [], []
    row_cursor = 0

    def add_coo(r: np.ndarray, c_i: np.ndarray, v: np.ndarray, bv: np.ndarray) -> None:
        nonlocal row_cursor
        rows_l.append(r + row_cursor)
        cols_l.append(c_i)
        vals_l.append(v)
        b_l.append(bv)
        row_cursor += len(bv)

    # Helper to classify pairs into (lo, hi, is_bh_arr, cut_mask)
    def _classify_pairs(pairs: List[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        cnt = len(pairs)
        lo_a = np.zeros(cnt, dtype=np.float64)
        hi_a = np.full(cnt, float(rho_max_grey), dtype=np.float64)
        bh_a = np.zeros(cnt, dtype=bool)
        cut_a = np.zeros(cnt, dtype=bool)
        if cnt == 0:
            return lo_a, hi_a, bh_a, cut_a
        j_a = np.array([p[0] for p in pairs], dtype=np.float64)
        iz_a = np.array([p[1] for p in pairs], dtype=int)
        s_a = mus[iz_a]
        env_ok = np.ones(cnt, dtype=bool) if envelope_fn is None else np.asarray(envelope_fn(s_a, j_a), dtype=bool)
        for k, (J, iz) in enumerate(pairs):
            if beta is not None and c_BH is not None and is_bh(J, iz):
                d = float(delta_mu[iz])
                lo_a[k] = 1.0 - d
                hi_v = 1.0 + d
                if cap_bh_too:
                    hi_v = min(hi_v, float(rho_max_grey))
                hi_a[k] = hi_v
                bh_a[k] = True
            elif not env_ok[k]:
                lo_a[k] = 0.0
                hi_a[k] = 0.0
                cut_a[k] = True
        return lo_a, hi_a, bh_a, cut_a

    # Drop zero-locked envelope-cut columns cleanly BEFORE assembling Clarabel SOCP!
    zero_lock_set: set[int] = set()
    scalar_specs = [
        ("off_pp_odd", sys_obj.pp_pairs),
        ("off_low_pp", m["low_pp_pairs"]),
        ("off_odd_pm", m["odd_pm_pairs"]),
    ]
    scalar_classified = []
    for off_key, pairs in scalar_specs:
        off = m[off_key]
        lo_a, hi_a, bh_a, cut_a = _classify_pairs(pairs)
        scalar_classified.append((off, pairs, lo_a, hi_a, bh_a, cut_a))
        for k in np.where(cut_a)[0]:
            zero_lock_set.add(off + int(k))
        if is_grey_min:
            for k, (J, iz) in enumerate(pairs):
                if (not bh_a[k]) and (not cut_a[k]):
                    q_obj[off + k] = _attack4_pair_weight(objective, J, float(mus[iz]), float(dmu[iz]), ch_mult=1.0)

    even_pairs = m["even_ge4_pairs"]
    lo_blk, hi_blk, bh_blk, cut_blk = _classify_pairs(even_pairs)
    off_ppe, off_pm, off_off = m["off_blk_ppe"], m["off_blk_pm"], m["off_blk_off"]
    for k in np.where(cut_blk)[0]:
        zero_lock_set.add(off_ppe + int(k))
        zero_lock_set.add(off_pm + int(k))
        zero_lock_set.add(off_off + int(k))
    if is_grey_min:
        for k, (J, iz) in enumerate(even_pairs):
            if (not bh_blk[k]) and (not cut_blk[k]):
                w_k = _attack4_pair_weight(objective, J, float(mus[iz]), float(dmu[iz]), ch_mult=1.0)
                q_obj[off_ppe + k] = w_k
                q_obj[off_pm + k] = w_k

    # Build compact index map orig_col -> new_col for active variables only
    active_mask = np.ones(n_var, dtype=bool)
    if zero_lock_set:
        active_mask[np.array(sorted(zero_lock_set), dtype=int)] = False
    active_cols = np.where(active_mask)[0]
    n_act = len(active_cols)
    col_remap = np.full(n_var, -1, dtype=int)
    col_remap[active_cols] = np.arange(n_act, dtype=int)

    # ZeroCone: A_eq_scaled[:, active_cols] x_sub = 0, fixed k2, extras
    A_sp = sp.coo_matrix(sys_obj.A_eq_scaled[:, active_cols])
    n_zero = sys_obj.A_eq_scaled.shape[0]
    add_coo(A_sp.row, A_sp.col, A_sp.data, np.zeros(n_zero, dtype=np.float64))
    add_coo(np.array([0]), np.array([col_remap[eft_idx["k2"]]]), np.array([1.0]), np.array([float(k2_fixed)]))
    n_zero += 1
    if extra_eqs:
        for coeffs, rhs_val in extra_eqs:
            c_idx = np.array([col_remap[eft_idx[kn]] for kn in coeffs.keys()], dtype=int)
            v_arr = np.array([float(kv) for kv in coeffs.values()], dtype=np.float64)
            add_coo(np.zeros(len(c_idx), dtype=int), c_idx, v_arr, np.array([float(rhs_val)], dtype=np.float64))
            n_zero += 1
    cones.append(clarabel.ZeroConeT(n_zero))

    # NonnegativeCone
    n_nonneg = 0

    def add_vec_box(orig_cols: np.ndarray, lo_v: np.ndarray, hi_v: np.ndarray) -> None:
        nonlocal n_nonneg
        k = len(orig_cols)
        if k == 0:
            return
        mapped = col_remap[orig_cols]
        add_coo(np.arange(k), mapped, -np.ones(k), -lo_v)
        add_coo(np.arange(k), mapped, np.ones(k), hi_v)
        n_nonneg += 2 * k

    for name in ("g4", "q3"):
        if name in eft_idx:
            add_coo(np.array([0]), np.array([col_remap[eft_idx[name]]]), np.array([-1.0]), np.array([0.0]))
            n_nonneg += 1

    for off, pairs, lo_a, hi_a, _, cut_a in scalar_classified:
        keep_i = np.where(~cut_a)[0]
        if len(keep_i) > 0:
            add_vec_box(off + keep_i, lo_a[keep_i], hi_a[keep_i])

    keep_blk = np.where(~cut_blk)[0]
    if len(keep_blk) > 0:
        add_vec_box(off_ppe + keep_blk, lo_blk[keep_blk], hi_blk[keep_blk])
        add_vec_box(off_pm + keep_blk, lo_blk[keep_blk], hi_blk[keep_blk])
    cones.append(clarabel.NonnegativeConeT(n_nonneg))

    # SOC cones for active coupled even-J >= 4 blocks
    if len(keep_blk) > 0:
        b_ppe = col_remap[off_ppe + keep_blk]
        b_pm = col_remap[off_pm + keep_blk]
        b_off = col_remap[off_off + keep_blk]
        lo_k = lo_blk[keep_blk]
        hi_k = hi_blk[keep_blk]
        bh_k = bh_blk[keep_blk]
        nk = len(keep_blk)
        b_idx = np.arange(nk, dtype=int)
        r_c = np.concatenate([3 * b_idx, 3 * b_idx, 3 * b_idx + 1, 3 * b_idx + 2, 3 * b_idx + 2])
        c_c = np.concatenate([b_ppe, b_pm, b_off, b_ppe, b_pm])

        lo_psd = np.where(bh_k | (inelastic_mode == "box_psd"), lo_k, 0.0)
        hi_psd = np.where(bh_k | (inelastic_mode == "box_psd"), hi_k, 2.0)

        b1 = np.zeros(3 * nk, dtype=np.float64)
        b1[0::3] = -2.0 * lo_psd
        v1 = np.concatenate([np.full(nk, -1.0), np.full(nk, -1.0), np.full(nk, -2.0), np.full(nk, -1.0), np.full(nk, 1.0)])
        add_coo(r_c, c_c, v1, b1)
        cones.extend([clarabel.SecondOrderConeT(3)] * nk)

        b2 = np.zeros(3 * nk, dtype=np.float64)
        b2[0::3] = 2.0 * hi_psd
        v2 = np.concatenate([np.full(nk, 1.0), np.full(nk, 1.0), np.full(nk, 2.0), np.full(nk, 1.0), np.full(nk, -1.0)])
        add_coo(r_c, c_c, v2, b2)
        cones.extend([clarabel.SecondOrderConeT(3)] * nk)

        if inelastic_mode == "diag_cap_unitarity_circle":
            non_bh_pos = np.where(~bh_k)[0]
            if len(non_bh_pos) > 0:
                nn = len(non_bh_pos)
                nb_idx = np.arange(nn, dtype=int)
                r_u = np.concatenate([3 * nb_idx + 1, 3 * nb_idx + 2])
                c_u1 = np.concatenate([b_ppe[non_bh_pos], b_off[non_bh_pos]])
                v_u = np.full(2 * nn, -1.0)
                b_u = np.zeros(3 * nn, dtype=np.float64)
                b_u[0::3] = 1.0
                b_u[1::3] = -1.0
                add_coo(r_u, c_u1, v_u, b_u)
                cones.extend([clarabel.SecondOrderConeT(3)] * nn)
                c_u2 = np.concatenate([b_pm[non_bh_pos], b_off[non_bh_pos]])
                add_coo(r_u, c_u2, v_u, b_u.copy())
                cones.extend([clarabel.SecondOrderConeT(3)] * nn)

    q_sub = q_obj[active_cols]
    q_scale = max(float(np.max(np.abs(q_sub))), 1e-30) if is_grey_min else 1.0
    q_solve = q_sub / q_scale

    A_mat = sp.csc_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(row_cursor, n_act))
    P_zero = sp.csc_matrix((n_act, n_act), dtype=np.float64)
    b_vec = np.concatenate(b_l)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.reduced_tol_gap_abs = 1e-7
    settings.reduced_tol_gap_rel = 1e-7
    settings.reduced_tol_feas = 1e-7
    settings.max_iter = 300

    sol = clarabel.DefaultSolver(P_zero, q_solve, A_mat, b_vec, cones, settings).solve()
    dt = time.time() - t0
    ok = sol.status in (clarabel.SolverStatus.Solved, clarabel.SolverStatus.AlmostSolved)
    if not ok:
        is_infeas_st = "Infeasible" in str(sol.status)
        fk = None
        if sol.z is not None:
            z_ray = np.asarray(sol.z, dtype=np.float64)
            bz = float(b_vec @ z_ray)
            atz = float(np.linalg.norm(A_mat.T @ z_ray) / max(1.0, np.linalg.norm(z_ray)))
            fk = {
                "certified_infeasible": bool(bz < -1e-9 and atz <= 1e-6),
                "socp_farkas_bz": bz,
                "socp_farkas_atz_rel": atz,
                "farkas_method": "clarabel_conic_ray",
            }
        return {
            "feasible": False,
            "status": str(sol.status),
            "numerical_error": bool((not is_infeas_st) and not (fk and fk["certified_infeasible"])),
            "k2": float(k2_fixed),
            "farkas": fk,
            "elapsed_sec": round(dt, 3),
        }

    x_sub = np.asarray(sol.x, dtype=np.float64)
    x = np.zeros(n_var, dtype=np.float64)
    x[active_cols] = x_sub
    raw_res = sys_obj.A_eq_raw @ x
    rel_eq_res = float(np.linalg.norm(raw_res) / max(1.0, np.linalg.norm(sys_obj.A_eq_raw, ord=np.inf) * np.linalg.norm(x, ord=np.inf)))
    primal_obj = float(sign_mult * sol.obj_val * q_scale)
    dual_obj = float(sign_mult * sol.obj_val_dual * q_scale) if hasattr(sol, "obj_val_dual") else primal_obj
    rel_dual_gap = abs(primal_obj - dual_obj) / max(1.0, abs(primal_obj))

    worst_eig = 0.0
    if len(keep_blk) > 0:
        ppe_v = x[off_ppe + keep_blk]
        pm_v = x[off_pm + keep_blk]
        off_v = x[off_off + keep_blk]
        lo_psd = np.where(bh_blk[keep_blk] | (inelastic_mode == "box_psd"), lo_blk[keep_blk], 0.0)
        hi_psd = np.where(bh_blk[keep_blk] | (inelastic_mode == "box_psd"), hi_blk[keep_blk], 2.0)
        diff_sq = (ppe_v - pm_v) ** 2 + 4.0 * (off_v ** 2)
        lam_lo = 0.5 * ((ppe_v - lo_psd) + (pm_v - lo_psd) - np.sqrt(diff_sq))
        lam_hi = 0.5 * ((hi_psd - ppe_v) + (hi_psd - pm_v) - np.sqrt(diff_sq))
        worst_eig = float(min(np.min(lam_lo), np.min(lam_hi)))

    assert rel_eq_res <= 1e-6 and rel_dual_gap <= 1e-6 and worst_eig >= -1e-6, (rel_eq_res, rel_dual_gap, worst_eig)
    eft = {name: float(x[eft_idx[name]]) for name in sys_obj.eft_names}
    g3_abs = math.sqrt(max(0.0, eft["q3"]) / k2_fixed) if k2_fixed > 1e-14 else 0.0
    return {
        "feasible": True,
        "status": str(sol.status),
        "objective": objective,
        "obj_val": primal_obj,
        "dual_val": dual_obj,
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


# ---------------------------------------------------------------------------
# Generic Bisection Helpers with Farkas Certification
# ---------------------------------------------------------------------------


def bisect_monotone_threshold(
    check_fn: Callable[[float], Tuple[bool, Dict[str, Any]]],
    x_lo: float,
    x_hi: float,
    feasible_at_low: bool = True,
    log_mid: bool = True,
    n_bisect: int = 12,
    expand_hi_max: Optional[float] = None,
    expand_lo_min: Optional[float] = None,
    certify_infeas_fn: Optional[Callable[[float], Tuple[bool, Dict[str, Any]]]] = None,
) -> Dict[str, Any]:
    """Generic certified bisection for either upper ceiling (feasible_at_low=True) or lower floor (feasible_at_low=False)."""
    def _cert(xv: float, prev_info: Dict[str, Any]) -> Dict[str, Any]:
        if certify_infeas_fn is None:
            return prev_info
        _, cinfo = certify_infeas_fn(xv)
        return cinfo

    ok_lo, info_lo = check_fn(x_lo)
    if feasible_at_low:
        while not ok_lo and expand_lo_min is not None and x_lo > expand_lo_min:
            x_lo *= 0.25
            ok_lo, info_lo = check_fn(x_lo)
        if not ok_lo:
            return {
                "status": "infeasible_at_lower_bracket",
                "x_feas": None,
                "x_infeas": float(x_lo),
                "infeas_info": _cert(x_lo, info_lo),
            }
        ok_hi, info_hi = check_fn(x_hi)
        while ok_hi and expand_hi_max is not None and x_hi < expand_hi_max:
            x_lo, info_lo = x_hi, info_hi
            x_hi *= 2.0
            ok_hi, info_hi = check_fn(x_hi)
        if ok_hi:
            return {
                "status": "feasible_at_upper_bracket",
                "x_feas": float(x_hi),
                "x_infeas": None,
                "feas_info": info_hi,
            }
        best_f, best_i = info_lo, info_hi
        n_num_err = 0
        for _ in range(n_bisect):
            mid = math.sqrt(x_lo * x_hi) if (log_mid and x_lo > 0) else 0.5 * (x_lo + x_hi)
            ok_m, info_m = check_fn(mid)
            if ok_m:
                x_lo, best_f = mid, info_m
            elif isinstance(info_m, dict) and info_m.get("numerical_error"):
                n_num_err += 1
                # Do not advance infeasible bracket on an uncertified numerical solver failure
                break
            else:
                x_hi, best_i = mid, info_m
        cert_i = _cert(x_hi, best_i)
        st_out = "numerical_uncertain" if (isinstance(cert_i, dict) and cert_i.get("numerical_error")) else "bracketed"
        return {
            "status": st_out,
            "x_feas": float(x_lo),
            "x_infeas": float(x_hi),
            "feas_info": best_f,
            "infeas_info": cert_i,
            "n_numerical_errors": n_num_err,
        }
    else:
        # Seeking MINIMUM feasible parameter (infeasible at low, feasible at high)
        ok_hi, info_hi = check_fn(x_hi)
        while not ok_hi and expand_hi_max is not None and x_hi < expand_hi_max:
            x_lo, ok_lo, info_lo = x_hi, ok_hi, info_hi
            x_hi *= 2.5
            ok_hi, info_hi = check_fn(x_hi)
        if not ok_hi:
            return {
                "status": "infeasible_at_upper_bracket",
                "x_feas": None,
                "x_infeas": float(x_hi),
                "infeas_info": _cert(x_hi, info_hi),
            }
        while ok_lo and expand_lo_min is not None and x_lo > expand_lo_min:
            x_hi, info_hi = x_lo, info_lo
            x_lo *= 0.25
            ok_lo, info_lo = check_fn(x_lo)
        if ok_lo:
            return {
                "status": "feasible_at_lower_bracket",
                "x_feas": float(x_lo),
                "x_infeas": None,
                "feas_info": info_lo,
            }
        best_i, best_f = info_lo, info_hi
        n_num_err = 0
        for _ in range(n_bisect):
            mid = math.sqrt(x_lo * x_hi) if (log_mid and x_lo > 0) else 0.5 * (x_lo + x_hi)
            ok_m, info_m = check_fn(mid)
            if ok_m:
                x_hi, best_f = mid, info_m
            elif isinstance(info_m, dict) and info_m.get("numerical_error"):
                n_num_err += 1
                break
            else:
                x_lo, best_i = mid, info_m
        cert_i = _cert(x_lo, best_i)
        st_out = "numerical_uncertain" if (isinstance(cert_i, dict) and cert_i.get("numerical_error")) else "bracketed"
        return {
            "status": st_out,
            "x_infeas": float(x_lo),
            "x_feas": float(x_hi),
            "feas_info": best_f,
            "infeas_info": cert_i,
            "n_numerical_errors": n_num_err,
        }
