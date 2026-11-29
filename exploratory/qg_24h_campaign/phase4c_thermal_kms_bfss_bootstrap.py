"""Phase 4C: Certified Thermal KMS Matrix Bootstrap (Gauss-Radau Operator Relative Entropy LMIs).

Implements left-endpoint Gauss-Radau rational approximations of -log(y) to certify finite-T
Gibbs states via D_op(<O^dag O> || <O O^dag>) <= beta * <O^dag [H, O]> across:
  0. Unit Test 0: Exact Gauss-Radau moment & uniform lower-bound certification on [1e-3, 1e3].
  1. 1-Matrix Harmonic QM (g=0, T in {0.2, 0.5, 1.0, 2.0, 5.0}) vs exact 0.5*coth(1/(2T)).
  2. 1-Matrix Planar Anharmonic QM (g=1, T in {0.1, 0.25, 0.5, 1.0, 2.0, 4.0}).
  3. 2-Matrix Gauged Planar Mini-BFSS Black-Hole Thermodynamics (m=1,g=1 and m=0,g=1 across T=0.1..4.0).

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase4c_thermal_results.json
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import math
import os
import time
import warnings
from typing import Callable, Dict, List, Optional, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.special as sp_spec
import scs  # noqa: F401

from phase3c_planar_bfss_islands import (
    ARTIFACTS_DIR,
    build_block_sparse_F,
    log_decision,
    mul_len2_dicts,
)

OUT_JSON = ARTIFACTS_DIR / "phase4c_thermal_results.json"


def safe_solve_thermal(prob: cp.Problem) -> Tuple[str, Optional[float]]:
    """Bounded-iteration Clarabel (180 iters) + bounded SCS (1500 iters) thermal solver cascade."""
    attempts = (
        (
            cp.CLARABEL,
            {
                "chordal_decomposition_enable": False,
                "static_regularization_constant": 1e-7,
                "tol_gap_abs": 1e-6,
                "tol_feas": 1e-6,
                "max_iter": 180,
            },
        ),
        (cp.SCS, {"eps": 1e-5, "max_iters": 1500, "warm_start": True}),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for solver, kw in attempts:
            try:
                prob.solve(solver=solver, **kw)
                if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
                    return f"{solver}:{prob.status}", float(prob.value)
                if prob.status in ("infeasible", "infeasible_inaccurate"):
                    return f"{solver}:{prob.status}", None
            except BaseException as ex:
                if isinstance(ex, (KeyboardInterrupt, SystemExit)):
                    raise
                continue
    return "solver_error", None


# ---------------------------------------------------------------------------
# 0. Left-Endpoint Gauss-Radau Quadrature & Anti-Ordered Matrix Block
# ---------------------------------------------------------------------------

def gauss_radau_left_01(m: int) -> Tuple[np.ndarray, np.ndarray]:
    """Exact left-endpoint Gauss-Radau nodes t_1=0<t_2<...<t_m<1 and weights sum w_j t_j^k = 1/(k+1)."""
    x, w_tilde = sp_spec.roots_sh_jacobi(m - 1, 2, 2)
    t_int = np.asarray(x, dtype=np.float64)
    w_int = np.asarray(w_tilde, dtype=np.float64) / t_int
    t_nodes = np.concatenate(([0.0], t_int))
    w_weights = np.concatenate(([1.0 - float(np.sum(w_int))], w_int))
    return t_nodes, w_weights


def verify_gauss_radau_unit_test() -> Dict:
    """Verify m=10 quadrature moments k=0..18 and global R_10(1,y) <= -ln(y) bound."""
    m = 10
    t, w = gauss_radau_left_01(m)
    max_moment_err = max(
        abs(float(np.sum(w * (t ** k))) - 1.0 / (k + 1)) for k in range(2 * m - 1)
    )
    assert max_moment_err < 1e-14, f"Moment check failed: {max_moment_err}"

    ys_wide = np.logspace(-3, 3, 200)
    R_wide = w[0] * (1.0 - ys_wide) + sum(
        (w[j] / t[j]) * (1.0 / ((1.0 - t[j]) + t[j] * ys_wide) - 1.0) for j in range(1, m)
    )
    max_viol = float(np.max(R_wide - (-np.log(ys_wide))))
    assert max_viol <= 1e-14, f"Upper bound violation: {max_viol}"

    ys_mid = np.logspace(-1, 1, 200)
    R_mid = w[0] * (1.0 - ys_mid) + sum(
        (w[j] / t[j]) * (1.0 / ((1.0 - t[j]) + t[j] * ys_mid) - 1.0) for j in range(1, m)
    )
    max_err_mid = float(np.max(np.abs(-np.log(ys_mid) - R_mid)))
    assert max_err_mid < 2e-5, f"Midrange [0.1,10] error too large: {max_err_mid}"
    print(
        f"  [Unit Test 0 Gauss-Radau m={m}] moment_err={max_moment_err:.2e}, "
        f"max_viol={max_viol:.2e}, err_[0.1,10]={max_err_mid:.2e}"
    )
    return {
        "m": m,
        "t_nodes": t.tolist(),
        "w_weights": w.tolist(),
        "max_moment_err": max_moment_err,
        "max_global_violation": max_viol,
        "max_err_01_10": max_err_mid,
    }


def build_B_sparse_F(
    basis: List[Tuple[int, ...]],
    add_comb_fn: Callable,
    n_vars: int,
) -> Tuple[sp.csc_matrix, int]:
    """Assemble sparse matrix for anti-ordered correlator B_{ij} = <B_j B_i^dag>."""
    k = len(basis)
    n2 = 2 * k
    rows, cols, vals = [], [], []
    for i, A in enumerate(basis):
        Ad = A[::-1]
        for j, B in enumerate(basis):
            comb: Dict[int, complex] = {}
            add_comb_fn(comb, B + Ad, 1.0)
            for vi, c in comb.items():
                re_v = float(np.real(c))
                im_v = float(np.imag(c))
                if abs(re_v) > 1e-14:
                    rows.extend([i * n2 + j, (k + i) * n2 + (k + j)])
                    cols.extend([vi, vi])
                    vals.extend([re_v, re_v])
                if abs(im_v) > 1e-14:
                    rows.extend([i * n2 + (k + j), (k + i) * n2 + j])
                    cols.extend([vi, vi])
                    vals.extend([-im_v, im_v])
    return sp.csc_matrix((vals, (rows, cols)), shape=(n2 * n2, n_vars)), n2


def build_thermal_kms_engine(
    A_raw: np.ndarray,
    B_raw: np.ndarray,
    blocks_psd: List[Tuple[sp.csc_matrix, int]],
    blocks_kms: List[Tuple[sp.csc_matrix, sp.csc_matrix, sp.csc_matrix, int, int]],
    n_vars: int,
) -> Dict:
    """Thin-SVD + QR nullspace + per-T 100%-DPP compiled Gauss-Radau KMS SDP engine."""
    U, S, Vt = np.linalg.svd(A_raw, full_matrices=(A_raw.shape[0] < A_raw.shape[1]))
    rk = int(np.sum(S > 1e-10 * S[0])) if len(S) > 0 and S[0] > 0 else 0
    V0_mat = (Vt[:rk, :].T / S[:rk]) @ (U[:, :rk].T @ B_raw)
    if A_raw.shape[0] > rk:
        _, cons_res_mat = np.linalg.qr(A_raw @ V0_mat - B_raw, mode="reduced")
    else:
        cons_res_mat = np.zeros((0, B_raw.shape[1]))
    N_null = Vt[rk:, :].T
    n_free = N_null.shape[1]

    quad_cache: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}
    for _, _, _, _, m_q in blocks_kms:
        if m_q not in quad_cache:
            quad_cache[m_q] = gauss_radau_left_01(m_q)

    prob_cache: Dict[float, Tuple[cp.Problem, cp.Parameter]] = {}

    def _get_prob(T_val: float) -> Tuple[cp.Problem, cp.Parameter]:
        Tk = round(float(T_val), 8)
        if Tk in prob_cache:
            return prob_cache[Tk]
        beta = 1.0 / Tk
        denom = max(1.0, beta)
        s_beta = beta / denom
        s_rhs = 1.0 / denom

        z = cp.Variable(n_free)
        t_sl = cp.Variable()
        v0_p = cp.Parameter(n_vars)
        v_expr = v0_p + N_null @ z

        cons = [t_sl <= 0.1]
        for F_csc, n2 in blocks_psd:
            M = cp.reshape(F_csc @ v_expr, (n2, n2), order="C")
            cons.append(M - t_sl * np.eye(n2) >> 0)

        for FA, FB, FC, n2, m_q in blocks_kms:
            tq, wq = quad_cache[m_q]
            Am = cp.reshape(FA @ v_expr, (n2, n2), order="C")
            Bm = cp.reshape(FB @ v_expr, (n2, n2), order="C")
            Cm = cp.reshape(FC @ v_expr, (n2, n2), order="C")
            cons.append(Am - t_sl * np.eye(n2) >> 0)
            cons.append(Bm - t_sl * np.eye(n2) >> 0)
            rhs = wq[0] * (Am - Bm)
            for j in range(1, m_q):
                Zj = cp.Variable((n2, n2), symmetric=True)
                cons.append(cp.bmat([[Zj, Am], [Am, (1.0 - tq[j]) * Am + tq[j] * Bm]]) >> 0)
                rhs = rhs + (wq[j] / tq[j]) * (Zj - Am)
            cons.append(s_beta * Cm - s_rhs * rhs - t_sl * np.eye(n2) >> 0)

        prob = cp.Problem(cp.Maximize(t_sl), cons)
        prob_cache[Tk] = (prob, v0_p)
        return prob, v0_p

    def eval_margin(x2: float, p2: float, T_val: float, exact: bool = True) -> Dict:
        th = np.array([1.0, x2, p2, x2 * p2, x2 * x2, p2 * p2])
        lin_res = float(np.linalg.norm(cons_res_mat @ th)) if cons_res_mat.shape[0] > 0 else 0.0
        if lin_res > 1e-3:
            return {"feasible": False, "status": "lin_incompat", "lin_res": lin_res, "margin": -lin_res}
        prob, v0_p = _get_prob(T_val)
        v0_p.value = V0_mat @ th
        st, mg = safe_solve_thermal(prob)
        if mg is None:
            return {"feasible": False, "status": st, "lin_res": lin_res, "margin": -1.0}
        return {"feasible": bool(lin_res < 1e-4 and mg >= -2e-4), "status": st, "lin_res": lin_res, "margin": float(mg)}

    return {"n_vars": n_vars, "rank": rk, "n_free": n_free, "eval_margin": eval_margin}


def trace_thermal_ridge(
    eng: Dict,
    T_val: float,
    x_grid: np.ndarray,
    p_bounds: Tuple[float, float],
    energy_fn: Callable[[float, float], float],
    cond_fn: Callable[[float, float], float],
    label: str,
    maxiter_b: int = 7,
    expand_bounds: bool = True,
    x_cap: float = 10.0,
    p_min_fn: Optional[Callable[[float], float]] = None,
) -> Dict:
    """Trace feasible (x2, p2) filament at fixed temperature T_val with virial pruning & cached solves."""
    ev = eng["eval_margin"]

    def scan_x(xs: np.ndarray, pb: Tuple[float, float], n_iter: int = maxiter_b) -> List[Dict]:
        rows = []
        for x2 in xs:
            xf = float(x2)
            p_lo_eff = max(pb[0], float(p_min_fn(xf))) if p_min_fn is not None else float(pb[0])
            if p_lo_eff >= pb[1] - 1e-4:
                rows.append(
                    {
                        "x2": xf,
                        "p2": p_lo_eff,
                        "margin": -1.0,
                        "status": "virial_pruned",
                        "feasible": False,
                        "E": float(energy_fn(xf, p_lo_eff)),
                        "comm_condensate": float(cond_fn(xf, p_lo_eff)),
                    }
                )
                continue
            best = {"p2": 0.5 * (p_lo_eff + pb[1]), "r": None}

            def obj(p: float) -> float:
                pf = float(p)
                r = ev(xf, pf, T_val, exact=True)
                if best["r"] is None or r["margin"] > best["r"]["margin"]:
                    best["p2"] = pf
                    best["r"] = r
                return -float(r["margin"])

            opt.minimize_scalar(
                obj,
                bounds=(p_lo_eff, pb[1]),
                method="bounded",
                options={"maxiter": n_iter, "xatol": 3e-4},
            )
            ps = float(best["p2"])
            r = best["r"] if best["r"] is not None else ev(xf, ps, T_val, exact=True)
            rows.append(
                {
                    "x2": xf,
                    "p2": ps,
                    "margin": float(r["margin"]),
                    "status": r["status"],
                    "feasible": bool(r["feasible"]),
                    "E": float(energy_fn(xf, ps)),
                    "comm_condensate": float(cond_fn(xf, ps)),
                }
            )
        return rows

    def merge_rows(base: List[Dict], extra: List[Dict]) -> List[Dict]:
        merged = {round(q["x2"], 6): q for q in base}
        for q in extra:
            k = round(q["x2"], 6)
            if k not in merged or q["margin"] > merged[k]["margin"]:
                merged[k] = q
        return sorted(merged.values(), key=lambda q: q["x2"])

    ridge = scan_x(x_grid, p_bounds)
    feas = [q for q in ridge if q["feasible"]]
    dx = abs(float(x_grid[1] - x_grid[0])) if len(x_grid) >= 2 else 0.05

    if len(feas) == 0:
        solved_rows = [q for q in ridge if q["status"] != "virial_pruned"]
        best = max(solved_rows if solved_rows else ridge, key=lambda q: q["margin"])
        hw = max(0.010, 1.1 * dx)
        span_p = max(0.06, 0.25 * best["p2"])
        pb_z = (max(0.05, best["p2"] - span_p), best["p2"] + span_p)
        zrows = scan_x(
            np.linspace(max(0.05, best["x2"] - hw), min(x_cap, best["x2"] + hw), 7),
            pb_z,
            n_iter=maxiter_b + 2,
        )
        ridge = merge_rows(ridge, zrows)
        feas = [q for q in ridge if q["feasible"]]

    if expand_bounds and feas:
        # Left boundary expansion (capped at 4 steps, maxiter=6) if lowest x2 is feasible
        for step_idx in range(4):
            if not ridge[0]["feasible"] or ridge[0]["x2"] <= 0.055:
                break
            x_cur = ridge[0]["x2"]
            ref_p = ridge[0]["p2"]
            x_next = 0.05 if step_idx == 3 else max(0.05, x_cur - max(dx, 0.25 * x_cur))
            if x_next >= x_cur - 1e-6:
                break
            pb_l = (max(0.05, min(p_bounds[0], ref_p * 0.65)), max(p_bounds[1], ref_p * 1.45))
            lrows = scan_x(np.array([x_next]), pb_l, n_iter=6)
            ridge = merge_rows(ridge, lrows)
            if not lrows[0]["feasible"]:
                break

        # Right boundary expansion (capped at 4 steps, step 4 jumps to x_cap) if highest x2 is feasible
        for step_idx in range(4):
            if not ridge[-1]["feasible"] or ridge[-1]["x2"] >= x_cap - 1e-6:
                break
            x_cur = ridge[-1]["x2"]
            ref_p = ridge[-1]["p2"]
            x_next = x_cap if step_idx == 3 else min(x_cap, x_cur + max(dx, 0.35 * x_cur))
            if x_next <= x_cur + 1e-6:
                break
            pb_r = (max(0.05, min(p_bounds[0], ref_p * 0.65)), max(p_bounds[1], ref_p * 1.60))
            rrows = scan_x(np.array([x_next]), pb_r, n_iter=6)
            ridge = merge_rows(ridge, rrows)
            if not rrows[0]["feasible"]:
                break

        feas = [q for q in ridge if q["feasible"]]

    best_pt = max(ridge, key=lambda q: q["margin"])
    if best_pt["margin"] < -2e-3:
        raise RuntimeError(f"[{label} T={T_val}] No feasible point found: best={best_pt}")

    x2_upper_open = bool(ridge[-1]["feasible"] and ridge[-1]["x2"] >= x_cap - 1e-6)
    x2_lower_open = bool(ridge[0]["feasible"] and ridge[0]["x2"] <= 0.06)

    target_pts = feas if feas else [best_pt]
    xs_f = [q["x2"] for q in target_pts]
    ps_f = [q["p2"] for q in target_pts]
    es_f = [q["E"] for q in target_pts]
    cs_f = [q["comm_condensate"] for q in target_pts]
    peak_pt = max(target_pts, key=lambda q: q["margin"])
    return {
        "T": float(T_val),
        "n_ridge_pts": len(ridge),
        "n_feasible_pts": len(feas),
        "x2_lower_open": x2_lower_open,
        "x2_upper_open": x2_upper_open,
        "x2_bounds": [min(xs_f), max(xs_f)],
        "p2_bounds": [min(ps_f), max(ps_f)],
        "E_bounds": [min(es_f), max(es_f)],
        "R_H_bounds": [math.sqrt(min(xs_f)), math.sqrt(max(xs_f))],
        "comm_cond_bounds": [min(cs_f), max(cs_f)],
        "peak_point": peak_pt,
    }


# ---------------------------------------------------------------------------
# 1 & 2. 1-Matrix Thermal Engines (g=0 calibration & g=1 anharmonic)
# ---------------------------------------------------------------------------

def build_1mat_thermal_engine(g: float) -> Dict:
    max_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}
    for L in range(0, max_len + 1, 2):
        for w in itertools.product((0, 1), repeat=L):
            if w in canon_map:
                continue
            is_imag = w.count(1) % 2 == 1
            rw = w[::-1]
            if rw == w and is_imag:
                canon_map[w] = (-1, 0.0)
                continue
            rep = min(w, rw)
            vid = len(var_words)
            var_words.append((rep, is_imag))
            canon_map[rep] = (vid, 1.0)
            if rw != rep:
                canon_map[rw] = (vid, -1.0 if is_imag else 1.0)
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map:
            return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or len(w) % 2 == 1:
            return
        vid, val = wc(w)
        if vid >= 0:
            dst[vid] = dst.get(vid, 0.0j) + fac * val

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items():
            rr[vi] += float(np.real(c))
            ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br
        bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12:
            eqA.append(rr); eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12:
            eqA.append(ri); eqB.append(bi)

    def l2d(w2):
        if w2 == (0, 0): return {"x2": 1.0 + 0j}
        if w2 == (1, 1): return {"p2": 1.0 + 0j}
        if w2 == (0, 1): return {"1": 0.5j}
        if w2 == (1, 0): return {"1": -0.5j}
        return {}

    for L_w in (1, 3, 5):
        for W in itertools.product((0, 1), repeat=L_w):
            for m_ch, p_ch, si, sc_s in ((1, 0, -1j, +1j), (0, 1, +1j, -1j)):
                comb = {}; ac(comb, W + (m_ch,), 1.0); ac(comb, (m_ch,) + W, -1.0)
                br, bi = np.zeros(6), np.zeros(6)
                for pos in range(L_w):
                    if W[pos] == p_ch:
                        Lf, Rf = W[:pos], W[pos + 1:]
                        if len(Lf) % 2 == 1:
                            continue
                        if len(Lf) == 0: ac(comb, Rf, si)
                        elif len(Rf) == 0: ac(comb, Lf, si)
                        elif len(Lf) == 2 and len(Rf) == 2:
                            dr, di = mul_len2_dicts(l2d(Lf), l2d(Rf), sc_s)
                            br += dr; bi += di
                push(comb, br, bi)

    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1), repeat=L_w):
            for side in (0, 1):
                c1 = {}
                ac(c1, W + (0, 1) if side == 0 else (0, 1) + W, 1.0)
                ac(c1, W + (1, 0) if side == 0 else (1, 0) + W, -1.0)
                ac(c1, W, -1j); push(c1)

    def aH(word):
        terms = []
        for pos, ch in enumerate(word):
            pr, sf = word[:pos], word[pos + 1:]
            if ch == 0:
                terms.append((-1j, pr + (1,) + sf))
            else:
                terms.append((+1j, pr + (0,) + sf))
                if g != 0.0:
                    terms.append((1j * g, pr + (0, 0, 0) + sf))
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1), repeat=L_w):
            cH = {}
            for fac, nw in aH(W):
                ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((1, 1), 2)):
        r = np.zeros(n_vars); r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6); b[ci] = 1.0; eqA.append(r); eqB.append(b)

    blk_even = [(), (0, 0), (0, 1), (1, 1)]
    blk_odd1 = [(0,), (1,)]
    blk_odd3 = [(0,), (1,), (0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]

    FA_e, n2e = build_block_sparse_F(blk_even, aH, ac, n_vars, False)
    FB_e, _ = build_B_sparse_F(blk_even, ac, n_vars)
    FC_e, _ = build_block_sparse_F(blk_even, aH, ac, n_vars, True)
    FA_o1, n2o1 = build_block_sparse_F(blk_odd1, aH, ac, n_vars, False)
    FB_o1, _ = build_B_sparse_F(blk_odd1, ac, n_vars)
    FC_o1, _ = build_block_sparse_F(blk_odd1, aH, ac, n_vars, True)
    FA_o3, n2o3 = build_block_sparse_F(blk_odd3, aH, ac, n_vars, False)

    return build_thermal_kms_engine(
        np.array(eqA),
        np.array(eqB),
        blocks_psd=[(FA_o3, n2o3)],
        blocks_kms=[(FA_e, FB_e, FC_e, n2e, 6), (FA_o1, FB_o1, FC_o1, n2o1, 10)],
        n_vars=n_vars,
    )


def _run_1mat_anh_T(Tv: float) -> Dict:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    e1 = build_1mat_thermal_engine(1.0)
    brackets = {
        0.1: (0.370, 0.394, 0.640, 0.685),
        0.25: (0.372, 0.412, 0.640, 0.720),
        0.5: (0.405, 0.475, 0.720, 0.880),
        1.0: (0.550, 0.650, 1.120, 1.340),
        2.0: (0.840, 0.960, 2.000, 2.350),
        4.0: (1.280, 1.420, 3.850, 4.300),
    }
    x_lo, x_hi, p_lo, p_hi = brackets[Tv]
    tr = trace_thermal_ridge(
        e1,
        Tv,
        np.linspace(x_lo, x_hi, 11),
        (p_lo, p_hi),
        energy_fn=lambda x, p: 0.75 * p + 0.25 * x,
        cond_fn=lambda x, p: 0.0,
        label="1-Mat g=1",
        maxiter_b=11,
        expand_bounds=True,
        x_cap=10.0,
    )
    return tr


def run_1mat_thermal() -> Dict:
    t0 = time.time()
    # 1. Exact Harmonic Calibration g=0 (linearly independent operator bases)
    e0 = build_1mat_thermal_engine(0.0)
    cal_rows = []
    for Tv in (0.2, 0.5, 1.0, 2.0, 5.0):
        ex = 0.5 / math.tanh(0.5 / Tv)
        r_ex = e0["eval_margin"](ex, ex, Tv, exact=True)
        assert r_ex["feasible"] and "CLARABEL:optimal" in r_ex["status"], f"T={Tv} exact failed: {r_ex}"
        half_w = max(0.015, 0.03 * ex)
        grid = np.linspace(ex - half_w, ex + half_w, 21)
        ok_pts = [float(x) for x in grid if e0["eval_margin"](float(x), float(x), Tv, exact=True)["feasible"]]
        assert ok_pts, f"Harmonic T={Tv} calibration missed exact={ex}"
        lo_ok, hi_ok = min(ok_pts), max(ok_pts)
        # Refine boundaries by bisection
        lo_out = lo_ok - (grid[1] - grid[0])
        for _ in range(14):
            mid = 0.5 * (lo_out + lo_ok)
            if e0["eval_margin"](mid, mid, Tv, exact=True)["feasible"]:
                lo_ok = mid
            else:
                lo_out = mid
        hi_out = hi_ok + (grid[1] - grid[0])
        for _ in range(14):
            mid = 0.5 * (hi_ok + hi_out)
            if e0["eval_margin"](mid, mid, Tv, exact=True)["feasible"]:
                hi_ok = mid
            else:
                hi_out = mid
        width = hi_ok - lo_ok
        assert lo_ok - 1e-4 <= ex <= hi_ok + 1e-4 and width < max(1e-2, 0.005 * ex), f"T={Tv}: [{lo_ok}, {hi_ok}] vs {ex}"
        cal_rows.append({"T": Tv, "E_min": lo_ok, "E_max": hi_ok, "E_exact": ex, "width": width, "status": r_ex["status"]})
        print(f"  [1-Mat Harmonic T={Tv:4.1f}] E in [{lo_ok:.6f}, {hi_ok:.6f}] (exact={ex:.6f}, width={width:.2e}, {r_ex['status']})")

    # 2. Anharmonic g=1 Thermal Curve (parallel across 6 workers)
    temps_anh = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0]
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        anh_rows = list(pool.map(_run_1mat_anh_T, temps_anh))
    anh_rows.sort(key=lambda r: r["T"])
    for tr in anh_rows:
        print(
            f"  [1-Mat g=1 T={tr['T']:4.2f}] feas={tr['n_feasible_pts']}/{tr['n_ridge_pts']} | "
            f"E in [{tr['E_bounds'][0]:.5f}, {tr['E_bounds'][1]:.5f}] | x2 in [{tr['x2_bounds'][0]:.4f}, {tr['x2_bounds'][1]:.4f}]"
        )
    return {"harmonic_g0_cal": cal_rows, "anharmonic_g1": anh_rows, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# 3. 2-Matrix Gauged Planar Mini-BFSS Thermal Black-Hole Bootstrap
# ---------------------------------------------------------------------------

def build_2mat_thermal_engine(m: float, g: float) -> Dict:
    max_trace_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}

    def sym_reps(w):
        sw_map = {0: 1, 1: 0, 2: 3, 3: 2}
        sw = tuple(sw_map[x] for x in w)
        rsgn = -1 if ((w.count(2) + w.count(3)) % 2 == 1) else 1
        return [(w, 1), (sw, 1), (w[::-1], rsgn), (sw[::-1], rsgn)]

    for L in range(0, max_trace_len + 1, 2):
        for w in itertools.product((0, 1, 2, 3), repeat=L):
            if (w.count(0) + w.count(2)) % 2 != 0 or (w.count(1) + w.count(3)) % 2 != 0 or w in canon_map:
                continue
            is_imag = (w.count(2) + w.count(3)) % 2 == 1
            seen = {}; van = False
            for fw, sgn in sym_reps(w):
                if fw in seen and seen[fw] != sgn:
                    van = True; break
                seen[fw] = sgn
            if van:
                for fw in seen:
                    canon_map[fw] = (-1, 0.0)
                continue
            rep = min(seen.keys()); rsg = seen[rep]; vid = len(var_words)
            var_words.append((rep, is_imag))
            for fw, sgn in seen.items():
                canon_map[fw] = (vid, float(sgn * rsg))
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map:
            return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or (w.count(0) + w.count(2)) % 2 != 0 or (w.count(1) + w.count(3)) % 2 != 0:
            return
        vid, val = wc(w)
        if vid >= 0:
            dst[vid] = dst.get(vid, 0.0j) + fac * val

    def len2_d(w2):
        if w2 in ((0, 0), (1, 1)): return {"x2": 1.0 + 0j}
        if w2 in ((2, 2), (3, 3)): return {"p2": 1.0 + 0j}
        if w2 in ((0, 2), (1, 3)): return {"1": 0.5j}
        if w2 in ((2, 0), (3, 1)): return {"1": -0.5j}
        return {}

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items():
            rr[vi] += float(np.real(c)); ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br
        bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12:
            eqA.append(rr); eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12:
            eqA.append(ri); eqB.append(bi)

    for L_w in (1, 3, 5):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            for a in (0, 1):
                if (W.count(a) + W.count(a + 2)) % 2 == 0:
                    continue
                xa, pa = a, a + 2
                for m_ch, p_ch, si in ((pa, xa, -1j), (xa, pa, +1j)):
                    comb = {}; ac(comb, W + (m_ch,), 1.0); ac(comb, (m_ch,) + W, -1.0)
                    br, bi = np.zeros(6), np.zeros(6)
                    for pos in range(L_w):
                        if W[pos] == p_ch:
                            Lf, Rf = W[:pos], W[pos + 1:]
                            if len(Lf) % 2 == 1:
                                continue
                            if len(Lf) == 0: ac(comb, Rf, si)
                            elif len(Rf) == 0: ac(comb, Lf, si)
                            elif len(Lf) == 2 and len(Rf) == 2:
                                dr, di = mul_len2_dicts(len2_d(Lf), len2_d(Rf), -si)
                                br += dr; bi += di
                    push(comb, br, bi)

    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0:
                continue
            for side in (0, 1):
                cg = {}
                for a in (0, 1):
                    pa = a + 2
                    ac(cg, W + (a, pa) if side == 0 else (a, pa) + W, 1.0)
                    ac(cg, W + (pa, a) if side == 0 else (pa, a) + W, -1.0)
                ac(cg, W, -2j); push(cg)

    def aH2(word):
        terms = []
        g2 = 0.5 * (g ** 2)
        for pos, ch in enumerate(word):
            pr, sf = word[:pos], word[pos + 1:]
            if ch <= 1:
                terms.append((-1j, pr + (ch + 2,) + sf))
            else:
                a = ch - 2; b = 1 - a
                if m != 0.0:
                    terms.append((1j * (m ** 2), pr + (a,) + sf))
                if g2 != 0.0:
                    terms.extend(
                        [(1j * g2, pr + (a, b, b) + sf), (1j * g2, pr + (b, b, a) + sf), (-2j * g2, pr + (b, a, b) + sf)]
                    )
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0:
                continue
            cH = {}
            for fac, nw in aH2(W):
                ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((2, 2), 2)):
        r = np.zeros(n_vars); r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6); b[ci] = 1.0; eqA.append(r); eqB.append(b)

    blk_00 = [(), (0, 0), (0, 2), (2, 2), (1, 1), (1, 3), (3, 3)]
    blk_10_L1 = [(0,), (2,)]
    blk_10_L3_clean = [
        (0,), (2,), (0, 0, 0), (2, 2, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0),
        (0, 0, 2), (0, 2, 2), (2, 1, 1), (0, 3, 3), (2, 3, 3),
    ]
    blk_11_full = [(a, b) for a in (0, 2) for b in (1, 3)] + [(b, a) for a in (0, 2) for b in (1, 3)]
    blk_11_kms = [(0, 1), (1, 0), (0, 3), (2, 1)]

    FA_00, n2_00 = build_block_sparse_F(blk_00, aH2, ac, n_vars, False)
    FB_00, _ = build_B_sparse_F(blk_00, ac, n_vars)
    FC_00, _ = build_block_sparse_F(blk_00, aH2, ac, n_vars, True)
    FA_10, n2_10 = build_block_sparse_F(blk_10_L1, aH2, ac, n_vars, False)
    FB_10, _ = build_B_sparse_F(blk_10_L1, ac, n_vars)
    FC_10, _ = build_block_sparse_F(blk_10_L1, aH2, ac, n_vars, True)
    FA_11k, n2_11k = build_block_sparse_F(blk_11_kms, aH2, ac, n_vars, False)
    FB_11k, _ = build_B_sparse_F(blk_11_kms, ac, n_vars)
    FC_11k, _ = build_block_sparse_F(blk_11_kms, aH2, ac, n_vars, True)
    FA_11f, n2_11f = build_block_sparse_F(blk_11_full, aH2, ac, n_vars, False)
    FB_11f, _ = build_B_sparse_F(blk_11_full, ac, n_vars)
    FA_10_L3, n2_L3 = build_block_sparse_F(blk_10_L3_clean, aH2, ac, n_vars, False)

    return build_thermal_kms_engine(
        np.array(eqA),
        np.array(eqB),
        blocks_psd=[(FA_10_L3, n2_L3), (FA_11f, n2_11f), (FB_11f, n2_11f)],
        blocks_kms=[
            (FA_00, FB_00, FC_00, n2_00, 2),
            (FA_10, FB_10, FC_10, n2_10, 10),
            (FA_11k, FB_11k, FC_11k, n2_11k, 2),
        ],
        n_vars=n_vars,
    )


def _run_2mat_single_T(args: Tuple[float, float, float]) -> Tuple[float, float, int, int, Dict]:
    t_task0 = time.time()
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    mv, gv, Tv = args
    eng = build_2mat_thermal_engine(mv, gv)
    if mv == 1.0:
        bmap = {
            0.1: (0.38, 0.56, 0.50, 0.72),
            0.25: (0.40, 0.62, 0.52, 0.82),
            0.5: (0.44, 0.72, 0.62, 0.95),
            1.0: (0.60, 1.15, 1.02, 1.45),
            2.0: (1.05, 1.95, 1.95, 2.55),
            4.0: (1.80, 3.85, 3.85, 4.75),
        }
    elif mv == 0.5:
        bmap = {
            0.1: (0.50, 1.10, 0.40, 0.68),
            0.25: (0.55, 1.25, 0.45, 0.78),
            0.5: (0.65, 1.55, 0.55, 0.95),
            1.0: (0.95, 2.35, 0.95, 1.45),
            2.0: (1.50, 4.20, 1.92, 2.55),
            4.0: (2.20, 15.00, 3.85, 4.85),
        }
    else:
        bmap = {
            0.1: (0.58, 1.35, 0.38, 0.62),
            0.25: (0.65, 1.55, 0.42, 0.72),
            0.5: (0.75, 1.85, 0.54, 0.88),
            1.0: (1.05, 2.45, 0.96, 1.40),
            2.0: (1.55, 3.45, 1.95, 2.50),
            4.0: (2.20, 5.00, 3.85, 4.70),
        }
    x_lo, x_hi, p_lo, p_hi = bmap[Tv]
    p_min_fn = (lambda x, mv=mv: (mv ** 2) * x - 1e-4) if mv > 0.0 else None
    tr = trace_thermal_ridge(
        eng,
        Tv,
        np.linspace(x_lo, x_hi, 8),
        (p_lo, p_hi),
        energy_fn=lambda x, p, mv=mv: 1.5 * p + 0.5 * (mv ** 2) * x,
        cond_fn=lambda x, p, mv=mv, gv=gv: 2.0 * (p - (mv ** 2) * x) / (gv ** 2),
        label=f"2-Mat m={mv} g={gv}",
        maxiter_b=7,
        expand_bounds=True,
        x_cap=20.0 if mv > 0.0 else 10.0,
        p_min_fn=p_min_fn,
    )
    tr["_task_sec"] = round(time.time() - t_task0, 2)
    return mv, gv, eng["n_vars"], eng["n_free"], tr


def run_2mat_thermal_blackhole() -> Dict:
    t0 = time.time()
    # Unit Test 1b: Virial / Commutator Positivity Gate (rejects p2 < m^2 * x2)
    e_gate = build_2mat_thermal_engine(1.0, 1.0)
    r_gate = e_gate["eval_margin"](2.2, 2.04, 2.0, exact=True)
    assert (not r_gate["feasible"]) and r_gate["margin"] < -0.5, f"Virial positivity gate failed: {r_gate}"
    vir_gate = {
        "m": 1.0,
        "g": 1.0,
        "T": 2.0,
        "x2": 2.2,
        "p2": 2.04,
        "feasible": bool(r_gate["feasible"]),
        "status": r_gate["status"],
        "margin": float(r_gate["margin"]),
    }
    print(
        f"  [Unit Test 1b Virial/Commutator Gate] m=1, T=2.0, (x2=2.2, p2=2.04): "
        f"feasible={vir_gate['feasible']}, status={vir_gate['status']}, margin={vir_gate['margin']:.3f}",
        flush=True,
    )

    temps = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0]
    model_specs = [(1.0, 1.0), (0.5, 1.0), (0.0, 1.0)]
    tasks = [(mv, gv, Tv) for mv, gv in model_specs for Tv in temps]
    flat_res = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=8) as pool:
        futs = [pool.submit(_run_2mat_single_T, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            mv, gv, nv, nf, tr = fut.result()
            dt_task = tr.pop("_task_sec", 0.0)
            tag = " [OPEN_UPPER]" if tr["x2_upper_open"] else ""
            print(
                f"  [live m={mv:.1f},g={gv:.0f} T={tr['T']:4.2f}] dt={dt_task:5.1f}s | feas={tr['n_feasible_pts']}/{tr['n_ridge_pts']}{tag} | "
                f"E in [{tr['E_bounds'][0]:.4f}, {tr['E_bounds'][1]:.4f}] | "
                f"R_H in [{tr['R_H_bounds'][0]:.4f}, {tr['R_H_bounds'][1]:.4f}] | "
                f"comm in [{tr['comm_cond_bounds'][0]:.4f}, {tr['comm_cond_bounds'][1]:.4f}]",
                flush=True,
            )
            flat_res.append((mv, gv, nv, nf, tr))

    models = []
    for mv, gv in model_specs:
        sub = [item for item in flat_res if item[0] == mv and item[1] == gv]
        sub.sort(key=lambda item: item[4]["T"])
        nv, nf = sub[0][2], sub[0][3]
        rows = [item[4] for item in sub]
        if mv > 0.0:
            for tr in rows:
                assert (not tr["x2_upper_open"]) and (not tr["x2_lower_open"]), f"Expected closed BMN island at m={mv}, T={tr['T']}: {tr}"

        hi_rows = [r for r in rows if r["T"] >= 1.0]
        Ts_hi = np.array([r["T"] for r in hi_rows])
        Es_mid = np.array([0.5 * (r["E_bounds"][0] + r["E_bounds"][1]) for r in hi_rows])
        Rs_mid = np.array([0.5 * (r["R_H_bounds"][0] + r["R_H_bounds"][1]) for r in hi_rows])
        Es_min = np.array([r["E_bounds"][0] for r in hi_rows])
        Rs_min = np.array([r["R_H_bounds"][0] for r in hi_rows])
        dE_dT = float(np.polyfit(Ts_hi, Es_mid, 1)[0])
        rh_pow = float(np.polyfit(np.log(Ts_hi), np.log(Rs_mid), 1)[0])
        dE_min_dT = float(np.polyfit(Ts_hi, Es_min, 1)[0])
        rh_min_pow = float(np.polyfit(np.log(Ts_hi), np.log(Rs_min), 1)[0])
        n_open = sum(1 for r in rows if r["x2_upper_open"])
        print(
            f"  [2-Mat Thermal Summary m={mv:.1f}] open_upper={n_open}/{len(rows)} | "
            f"high-T dE_mid/dT={dE_dT:.4f}, R_H_mid~T^{rh_pow:.4f} | "
            f"dE_min/dT={dE_min_dT:.4f}, R_H_min~T^{rh_min_pow:.4f}"
        )
        models.append(
            {
                "m": mv,
                "g": gv,
                "n_vars": nv,
                "n_free": nf,
                "n_open_upper": n_open,
                "temps": rows,
                "highT_dE_dT": dE_dT,
                "highT_RH_power": rh_pow,
                "highT_E_min_dE_dT": dE_min_dT,
                "highT_RH_min_power": rh_min_pow,
            }
        )
    return {"virial_positivity_gate": vir_gate, "models": models, "elapsed_sec": time.time() - t0}


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 4C] Certified Thermal KMS Matrix Bootstrap ===")

    print("[0/3] Certifying left-endpoint Gauss-Radau m=10 relative-entropy LMI...")
    r_quad = verify_gauss_radau_unit_test()

    print("[1/3] 1-Matrix Harmonic Calibration & Anharmonic Thermal Curve...")
    r_1m = run_1mat_thermal()

    print("[2/3] 2-Matrix Gauged Planar Mini-BFSS Black-Hole Thermodynamics (m=1, 0.5, 0, g=1)...")
    r_2m = run_2mat_thermal_blackhole()
    vir_gate = r_2m.pop("virial_positivity_gate")

    out = {
        "quadrature_unit_test": r_quad,
        "virial_positivity_gate": vir_gate,
        "thermal_1mat": r_1m,
        "thermal_2mat_bfss": r_2m,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    m1 = next(x for x in r_2m["models"] if x["m"] == 1.0)
    m05 = next(x for x in r_2m["models"] if x["m"] == 0.5)
    m0 = next(x for x in r_2m["models"] if x["m"] == 0.0)
    log_decision(
        "Phase4C",
        "Clean Gauss-Radau KMS LMI + blk_11 positivity on 1-Mat & 2-Mat BFSS (m=1, 0.5, 0)",
        f"1mat_g0_T5=[{r_1m['harmonic_g0_cal'][-1]['E_min']:.5f},{r_1m['harmonic_g0_cal'][-1]['E_max']:.5f}]; "
        f"m1_dE={m1['highT_dE_dT']:.3f}_RH~T^{m1['highT_RH_power']:.3f}; "
        f"m05_dE={m05['highT_dE_dT']:.3f}_RH~T^{m05['highT_RH_power']:.3f}; "
        f"m0_open={m0['n_open_upper']}/6_dEmin={m0['highT_E_min_dE_dT']:.3f}_RHmin~T^{m0['highT_RH_min_power']:.3f}",
        "VERIFIED",
        "Update fig13 & audit fig11-13, update master_report.md & decisions.tsv, and commit Phase 4",
    )


if __name__ == "__main__":
    main()
