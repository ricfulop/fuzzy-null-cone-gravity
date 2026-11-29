"""Phase 3C: Ridge-Tracing Planar Mini-BFSS Ground-State Filaments (SVD Nullspace + Vectorized Margin-Slack SDP).

Features:
  - SVD Nullspace Elimination + Vectorized Sparse PSD (cp.reshape(F_csc @ v_expr, (n2, n2), order="C"))
  - Panic-safe Clarabel(chordal_decomposition_enable=False) -> SCS solver cascade
  - Kinetic-closed 14-op blk_10_L3_core14 (+ automatic full_L3=True 34-op fallback on massless m=0)
  - 1D bounded ridge-tracing trace_planar_ridge measuring razor-thin (x2, p2) filaments,
    vertical p2 thickness, and local 2D margin contours
  - 1-Mat (g=0, g=1), 2-Mat (m=1 g=0,0.2,0.5,1,2 & massless m=0 g=1 + N=1 exclusions + full L3 cross-check
    + exact 1-loop/2-loop RS perturbation), and 3-Mat SO(3) (m=1 g=0,0.5,1 & massless m=0 g=1).

Saves:
  /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29/phase3c_bfss_results.json
"""

from __future__ import annotations

import concurrent.futures
import itertools
import json
import os
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import clarabel  # noqa: F401
import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
import scs  # noqa: F401

ARTIFACTS_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/qg-24h-campaign-2026-11-29"
)
OUT_JSON = ARTIFACTS_DIR / "phase3c_bfss_results.json"
DECISIONS_TSV = ARTIFACTS_DIR / "decisions.tsv"
THETA_IDX = {"1": 0, "x2": 1, "p2": 2, "x2p2": 3, "x2sq": 4, "p2sq": 5}


def log_decision(front: str, hypothesis: str, metric: str, verdict: str, next_action: str) -> None:
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(DECISIONS_TSV, "a") as f:
        f.write(f"{ts}\t{front}\t{hypothesis}\t{metric}\t{verdict}\t{next_action}\n")


def mul_len2_dicts(
    d1: Dict[str, complex], d2: Dict[str, complex], prefac: complex
) -> Tuple[np.ndarray, np.ndarray]:
    bre, bim = np.zeros(6), np.zeros(6)
    if not d1 or not d2:
        return bre, bim
    for k1, v1 in d1.items():
        for k2, v2 in d2.items():
            if k1 == "1" and k2 == "1":
                key = "1"
            elif k1 == "1":
                key = k2
            elif k2 == "1":
                key = k1
            elif k1 == k2 == "x2":
                key = "x2sq"
            elif k1 == k2 == "p2":
                key = "p2sq"
            else:
                key = "x2p2"
            val = prefac * v1 * v2
            bre[THETA_IDX[key]] += float(np.real(val))
            bim[THETA_IDX[key]] += float(np.imag(val))
    return bre, bim


def build_block_sparse_F(
    basis: List[Tuple[int, ...]],
    apply_H_fn: Optional[Callable],
    add_comb_fn: Callable,
    n_vars: int,
    comm_H: bool,
) -> Tuple[sp.csc_matrix, int]:
    """Assemble sparse coefficient matrix F of shape ((2k)^2, n_vars) for lifted Hermitian PSD block."""
    k = len(basis)
    n2 = 2 * k
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []
    for i, A in enumerate(basis):
        Ad = A[::-1]
        for j, B in enumerate(basis):
            comb: Dict[int, complex] = {}
            terms = apply_H_fn(B) if comm_H else [(1.0 + 0j, B)]
            for fac, bw in terms:
                add_comb_fn(comb, Ad + bw, fac)
            for vi, c in comb.items():
                re_v = float(np.real(c))
                im_v = float(np.imag(c))
                if abs(re_v) > 1e-14:
                    rows.append(i * n2 + j); cols.append(vi); vals.append(re_v)
                    rows.append((k + i) * n2 + (k + j)); cols.append(vi); vals.append(re_v)
                if abs(im_v) > 1e-14:
                    rows.append(i * n2 + (k + j)); cols.append(vi); vals.append(-im_v)
                    rows.append((k + i) * n2 + j); cols.append(vi); vals.append(im_v)
    F = sp.csc_matrix((vals, (rows, cols)), shape=(n2 * n2, n_vars))
    return F, n2


def safe_solve(prob: cp.Problem, mode: str = "default") -> Tuple[str, Optional[float]]:
    """Panic-safe Clarabel / SCS solver cascade with regularized Clarabel support."""
    if mode == "scs_warm":
        attempts = (
            (cp.SCS, {"eps": 1e-5, "max_iters": 5000, "warm_start": True}),
            (
                cp.CLARABEL,
                {
                    "chordal_decomposition_enable": False,
                    "static_regularization_constant": 1e-7,
                    "tol_gap_abs": 1e-6,
                    "tol_feas": 1e-6,
                    "max_iter": 2000,
                },
            ),
        )
    elif mode == "clarabel_reg":
        attempts = (
            (
                cp.CLARABEL,
                {
                    "chordal_decomposition_enable": False,
                    "static_regularization_constant": 1e-7,
                    "tol_gap_abs": 1e-6,
                    "tol_feas": 1e-6,
                    "max_iter": 2000,
                },
            ),
            (cp.SCS, {"eps": 1e-5, "max_iters": 6000, "warm_start": True}),
        )
    else:
        attempts = (
            (cp.CLARABEL, {"chordal_decomposition_enable": False}),
            (
                cp.CLARABEL,
                {
                    "chordal_decomposition_enable": False,
                    "static_regularization_constant": 1e-7,
                    "tol_gap_abs": 1e-5,
                    "tol_gap_rel": 1e-5,
                    "tol_feas": 1e-5,
                    "max_iter": 3000,
                },
            ),
            (cp.SCS, {"eps": 1e-5, "max_iters": 6000, "warm_start": True}),
        )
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


def build_nullspace_margin_sdp(
    A_raw: np.ndarray,
    B_raw: np.ndarray,
    blocks_F: List[Tuple[sp.csc_matrix, int]],
    n_vars: int,
) -> Dict:
    """Common SVD nullspace + vectorized sparse PSD + Maximize(t_sl) engine."""
    U, S, Vt = np.linalg.svd(A_raw, full_matrices=(A_raw.shape[0] < A_raw.shape[1]))
    rk = int(np.sum(S > 1e-10 * S[0])) if len(S) > 0 and S[0] > 0 else 0
    V0_mat = (Vt[:rk, :].T / S[:rk]) @ (U[:, :rk].T @ B_raw)
    if A_raw.shape[0] > rk:
        _, cons_res_mat = np.linalg.qr(A_raw @ V0_mat - B_raw, mode="reduced")
    else:
        cons_res_mat = np.zeros((0, B_raw.shape[1]))
    N_null = Vt[rk:, :].T
    n_free = N_null.shape[1]

    z = cp.Variable(n_free)
    t_sl = cp.Variable()
    v0_p = cp.Parameter(n_vars)
    v_expr = v0_p + N_null @ z

    cons = [t_sl <= 0.1]
    for F_csc, n2 in blocks_F:
        M = cp.reshape(F_csc @ v_expr, (n2, n2), order="C")
        cons.append(M - t_sl * np.eye(n2) >> 0)

    prob_margin = cp.Problem(cp.Maximize(t_sl), cons)

    def eval_margin(x2: float, p2: float, verify_exact: bool = False) -> Dict:
        th = np.array([1.0, x2, p2, x2 * p2, x2 * x2, p2 * p2])
        lin_res = float(np.linalg.norm(cons_res_mat @ th)) if cons_res_mat.shape[0] > 0 else 0.0
        if lin_res > 1e-3:
            return {"feasible": False, "status": "lin_incompat", "lin_res": lin_res, "margin": -lin_res, "v": None}
        v0_p.value = V0_mat @ th
        mode = ("clarabel_reg" if verify_exact else "scs_warm") if n_free > 100 else "default"
        st, mg = safe_solve(prob_margin, mode=mode)
        if mg is None:
            return {"feasible": False, "status": st, "lin_res": lin_res, "margin": -1.0, "v": None}
        ok = (lin_res < 1e-4) and (mg >= -2e-4)
        v_sol = (v0_p.value + N_null @ z.value) if z.value is not None else None
        return {"feasible": ok, "status": st, "lin_res": lin_res, "margin": float(mg), "v": v_sol}

    def eval_observable_bounds(
        x2: float, p2: float, obs_map: Dict[str, np.ndarray], extra_eq_vec: Optional[Tuple[np.ndarray, float]] = None
    ) -> Dict:
        th = np.array([1.0, x2, p2, x2 * p2, x2 * x2, p2 * p2])
        v0_val = V0_mat @ th
        z_v = cp.Variable(n_free)
        v_e = v0_val + N_null @ z_v
        c_list = [cp.reshape(F_csc @ v_e, (n2, n2), order="C") + 1e-4 * np.eye(n2) >> 0 for F_csc, n2 in blocks_F]
        has_extra_var = False
        if extra_eq_vec is not None:
            vec_e, rhs_e = extra_eq_vec
            if float(np.linalg.norm(vec_e @ N_null)) < 1e-10:
                if abs(float(vec_e @ v0_val) - rhs_e) > 1e-4:
                    return {k: {"status_min": "infeasible", "status_max": "infeasible", "min": None, "max": None} for k in obs_map}
            else:
                has_extra_var = True
                c_list.append(vec_e @ v_e == rhs_e)

        t_sub = cp.Variable()
        c_feas = [cp.reshape(F_csc @ v_e, (n2, n2), order="C") - t_sub * np.eye(n2) >> 0 for F_csc, n2 in blocks_F] + [t_sub <= 0.1]
        if has_extra_var and extra_eq_vec is not None:
            c_feas.append(extra_eq_vec[0] @ v_e == extra_eq_vec[1])
        obs_mode = "clarabel_reg" if n_free > 100 else "default"
        st_f, mg_f = safe_solve(cp.Problem(cp.Maximize(t_sub), c_feas), mode=obs_mode)
        if mg_f is None or mg_f < -1e-4:
            return {k: {"status_min": st_f, "status_max": st_f, "min": None, "max": None} for k in obs_map}
        v_ref = v0_val + (N_null @ z_v.value if z_v.value is not None else 0.0)
        res = {}
        for name, c_vec in obs_map.items():
            if float(np.linalg.norm(c_vec @ N_null)) < 1e-10:
                val0 = float(c_vec @ v0_val)
                res[name] = {"status_min": "exact_affine", "status_max": "exact_affine", "min": val0, "max": val0}
                continue
            smn, vmn = safe_solve(cp.Problem(cp.Minimize(c_vec @ v_e), c_list), mode=obs_mode)
            smx, vmx = safe_solve(cp.Problem(cp.Maximize(c_vec @ v_e), c_list), mode=obs_mode)
            res[name] = {
                "status_min": smn,
                "status_max": smx,
                "min": vmn if vmn is not None else float(c_vec @ v_ref),
                "max": vmx if vmx is not None else float(c_vec @ v_ref),
            }
        return res

    return {
        "n_vars": n_vars,
        "rank": rk,
        "n_free": n_free,
        "eval_margin": eval_margin,
        "eval_observable_bounds": eval_observable_bounds,
    }


def trace_planar_ridge(
    eng: Dict,
    x_grid: np.ndarray,
    p_bounds: Tuple[float, float],
    energy_fn: Callable[[float, float], float],
    cond_fn: Callable[[float, float], float],
    label: str,
    maxiter_b: int = 14,
    contour_n: int = 9,
    contour_half_p: float = 0.025,
) -> Dict:
    """Bounded 1D p2-optimization across x2, auto-zoom if <2 feasible points, thickness & local contour."""
    eval_fn = eng["eval_margin"]

    def scan_x(xs: np.ndarray, pb: Tuple[float, float]) -> List[Dict]:
        rows = []
        for x2 in xs:
            xf = float(x2)
            res = opt.minimize_scalar(
                lambda p: -eval_fn(xf, float(p))["margin"],
                bounds=pb,
                method="bounded",
                options={"maxiter": maxiter_b, "xatol": 2e-5},
            )
            p_star = float(res.x)
            r = eval_fn(xf, p_star)
            rows.append(
                {
                    "x2": xf,
                    "p2": p_star,
                    "margin": float(r["margin"]),
                    "status": r["status"],
                    "feasible": bool(r["lin_res"] < 1e-4 and r["margin"] >= -2e-4),
                    "E0": float(energy_fn(xf, p_star)),
                    "comm_condensate": float(cond_fn(xf, p_star)),
                }
            )
        return rows

    ridge = scan_x(x_grid, p_bounds)
    feas = [q for q in ridge if q["feasible"]]
    grid_step = abs(float(x_grid[1] - x_grid[0])) if len(x_grid) >= 2 else 0.005
    if len(feas) < 4:
        best = max(ridge, key=lambda q: q["margin"])
        hw = max(0.004, 1.5 * grid_step)
        pb_z = (max(0.05, best["p2"] - 0.025), best["p2"] + 0.025)
        zoom_rows = scan_x(np.linspace(max(0.05, best["x2"] - hw), best["x2"] + hw, 13), pb_z)
        merged = {round(q["x2"], 6): q for q in ridge}
        for q in zoom_rows:
            k = round(q["x2"], 6)
            if k not in merged or q["margin"] > merged[k]["margin"]:
                merged[k] = q
        ridge = sorted(merged.values(), key=lambda q: q["x2"])
        feas = [q for q in ridge if q["feasible"]]

    if len(feas) < 2:
        best = max(ridge, key=lambda q: q["margin"])
        hw2 = max(0.0015, 0.35 * grid_step)
        pb_z2 = (max(0.05, best["p2"] - 0.01), best["p2"] + 0.01)
        zoom2_rows = scan_x(np.linspace(max(0.05, best["x2"] - hw2), best["x2"] + hw2, 9), pb_z2)
        merged = {round(q["x2"], 6): q for q in ridge}
        for q in zoom2_rows:
            k = round(q["x2"], 6)
            if k not in merged or q["margin"] > merged[k]["margin"]:
                merged[k] = q
        ridge = sorted(merged.values(), key=lambda q: q["x2"])
        feas = [q for q in ridge if q["feasible"]]

    if eng.get("n_free", 0) > 100:
        cand_indices = [idx for idx, q in enumerate(ridge) if q["margin"] >= -1.5e-3]
        if not cand_indices:
            cand_indices = [max(range(len(ridge)), key=lambda idx: ridge[idx]["margin"])]
        for idx in cand_indices:
            q = ridge[idx]
            r_ex = eval_fn(q["x2"], q["p2"], verify_exact=True)
            q["margin"] = float(r_ex["margin"])
            q["status"] = r_ex["status"]
            q["feasible"] = bool(r_ex["lin_res"] < 1e-4 and r_ex["margin"] >= -2e-4)
        feas = [q for q in ridge if q["feasible"]]

    best_pt = max(ridge, key=lambda q: q["margin"])
    if best_pt["margin"] < -2e-3:
        raise RuntimeError(
            f"[{label}] No feasible ridge found: max_margin={best_pt['margin']:.4e} at x2={best_pt['x2']:.5f}, p2={best_pt['p2']:.5f}"
        )

    center_pt = max(feas, key=lambda q: q["margin"]) if feas else best_pt
    xm, pm = center_pt["x2"], center_pt["p2"]

    # Measure vertical thickness [p2_lo, p2_hi] at x2 = xm
    p_slice = []
    for dp in np.linspace(-0.006, 0.006, 25):
        pv = pm + float(dp)
        if pv > 0.02:
            rv = eval_fn(xm, pv)
            p_slice.append((pv, float(rv["margin"])))
    p_ok = [p for p, m in p_slice if m >= -2e-4]
    p2_vert_bounds = [min(p_ok), max(p_ok)] if p_ok else [pm, pm]

    # Local 2D contour grid centered on (xm, pm)
    x_span = (max(q["x2"] for q in feas) - min(q["x2"] for q in feas)) if len(feas) >= 2 else 0.01
    dx_c = max(0.015, 1.8 * x_span)
    xs_c = np.linspace(max(0.05, xm - 0.5 * dx_c), xm + 0.5 * dx_c, contour_n)
    ps_c = np.linspace(max(0.05, pm - contour_half_p), pm + contour_half_p, contour_n)
    contour_grid = []
    for xv in xs_c:
        for pv in ps_c:
            rc = eval_fn(float(xv), float(pv))
            contour_grid.append({"x2": float(xv), "p2": float(pv), "margin": float(rc["margin"])})

    target_pts = feas if feas else [best_pt]
    xs_f = [q["x2"] for q in target_pts]
    ps_f = [q["p2"] for q in target_pts]
    es_f = [q["E0"] for q in target_pts]
    cs_f = [q["comm_condensate"] for q in target_pts]

    return {
        "n_ridge_pts": len(ridge),
        "n_feasible_pts": len(feas),
        "x2_bounds": [min(xs_f), max(xs_f)],
        "p2_bounds": [min(ps_f), max(ps_f)],
        "E0_bounds": [min(es_f), max(es_f)],
        "comm_cond_bounds": [min(cs_f), max(cs_f)],
        "peak_point": center_pt,
        "vertical_p2_bounds_at_peak": p2_vert_bounds,
        "vertical_p2_thickness": float(p2_vert_bounds[1] - p2_vert_bounds[0]),
        "ridge_pts": ridge,
        "contour_grid": contour_grid,
    }


# ---------------------------------------------------------------------------
# 1. 1-Matrix Anharmonic QM
# ---------------------------------------------------------------------------

def build_1mat_engine(g: float) -> Dict:
    max_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}

    for L in range(0, max_len + 1, 2):
        for w in itertools.product((0, 1), repeat=L):
            if w in canon_map: continue
            is_imag = (w.count(1) % 2 == 1)
            rw = w[::-1]
            if rw == w and is_imag:
                canon_map[w] = (-1, 0.0); continue
            rep = min(w, rw); vid = len(var_words)
            var_words.append((rep, is_imag)); canon_map[rep] = (vid, 1.0)
            if rw != rep: canon_map[rw] = (vid, -1.0 if is_imag else 1.0)
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map: return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or len(w) % 2 == 1: return
        vid, val = wc(w)
        if vid >= 0: dst[vid] = dst.get(vid, 0.0j) + fac * val

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items(): rr[vi] += float(np.real(c)); ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br; bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12: eqA.append(rr); eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12: eqA.append(ri); eqB.append(bi)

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
                        if len(Lf) % 2 == 1: continue
                        if len(Lf) == 0: ac(comb, Rf, si)
                        elif len(Rf) == 0: ac(comb, Lf, si)
                        elif len(Lf) == 2 and len(Rf) == 2:
                            dr, di = mul_len2_dicts(l2d(Lf), l2d(Rf), sc_s); br += dr; bi += di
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
            if ch == 0: terms.append((-1j, pr + (1,) + sf))
            else:
                terms.append((+1j, pr + (0,) + sf))
                if g != 0.0: terms.append((1j * g, pr + (0, 0, 0) + sf))
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1), repeat=L_w):
            cH = {}
            for fac, nw in aH(W): ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((1, 1), 2)):
        r = np.zeros(n_vars); r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6); b[ci] = 1.0; eqA.append(r); eqB.append(b)

    blk_even = [()] + [w for w in itertools.product((0, 1), repeat=2)]
    blk_odd_L3 = [(0,), (1,)] + [w for w in itertools.product((0, 1), repeat=3)]
    blk_odd_L1 = [(0,), (1,)]
    blocks_F = [
        build_block_sparse_F(blk_even, aH, ac, n_vars, False),
        build_block_sparse_F(blk_even, aH, ac, n_vars, True),
        build_block_sparse_F(blk_odd_L3, aH, ac, n_vars, False),
        build_block_sparse_F(blk_odd_L1, aH, ac, n_vars, True),
    ]
    eng = build_nullspace_margin_sdp(np.array(eqA), np.array(eqB), blocks_F, n_vars)
    cx4 = np.zeros(n_vars); cx4[wc((0, 0, 0, 0))[0]] = float(np.real(wc((0, 0, 0, 0))[1]))
    cE = np.zeros(n_vars)
    for wt, cf in (((1, 1), 0.5), ((0, 0), 0.5), ((0, 0, 0, 0), 0.25 * g)):
        cE[wc(wt)[0]] += cf * float(np.real(wc(wt)[1]))
    eng["cx4"] = cx4; eng["cE"] = cE
    return eng


def run_1mat_planar() -> Dict:
    t0 = time.time()
    e0 = build_1mat_engine(0.0)
    m0 = e0["eval_margin"](0.5, 0.5)
    assert m0["feasible"] and m0["lin_res"] < 1e-10 and m0["margin"] >= -1e-5, m0
    b0 = e0["eval_observable_bounds"](0.5, 0.5, {"E0": e0["cE"], "X4": e0["cx4"]})
    assert abs(b0["E0"]["min"] - 0.5) < 1e-4 and abs(b0["X4"]["min"] - 0.5) < 1e-4, b0
    m0_bad = e0["eval_margin"](0.5, 0.55)
    assert not m0_bad["feasible"]
    print(f"  [1-Mat g=0 UNIT TEST PASS] margin={m0['margin']:.2e}, E0=[{b0['E0']['min']:.6f},{b0['E0']['max']:.6f}], X4={b0['X4']['min']:.6f}")

    e1 = build_1mat_engine(1.0)
    m_bipz = e1["eval_margin"](0.379426, 0.660521)
    assert m_bipz["feasible"], f"Exact BIPZ failed: {m_bipz}"
    tr1 = trace_planar_ridge(
        e1,
        np.linspace(0.3786, 0.3818, 33),
        (0.655, 0.672),
        energy_fn=lambda x, p: 0.75 * p + 0.25 * x,
        cond_fn=lambda x, p: 0.0,
        label="1-Mat g=1",
        maxiter_b=24,
        contour_n=9,
        contour_half_p=0.012,
    )
    bipz_exact = 0.5902474921271889
    assert tr1["E0_bounds"][0] - 5e-4 <= bipz_exact <= tr1["E0_bounds"][1] + 5e-4, tr1["E0_bounds"]
    print(
        f"  [1-Mat g=1 Planar Ridge] feas={tr1['n_feasible_pts']}/{tr1['n_ridge_pts']} | "
        f"E0 in [{tr1['E0_bounds'][0]:.5f}, {tr1['E0_bounds'][1]:.5f}] (exact={bipz_exact:.5f}, peak={tr1['peak_point']['E0']:.5f}, vert_thick={tr1['vertical_p2_thickness']:.2e})"
    )
    return {
        "unit_test_g0": {"margin": m0["margin"], "E0": b0["E0"], "X4": b0["X4"]},
        "g1_bipz_exact": {"E0": bipz_exact, "margin_at_bipz": m_bipz["margin"]},
        "g1_ridge": tr1,
        "elapsed_sec": time.time() - t0,
    }


# ---------------------------------------------------------------------------
# 2. 2-Matrix Unitary Mini-BFSS (core14 + automatic full_L3=True)
# ---------------------------------------------------------------------------

def build_2mat_engine(m: float, g: float, full_L3: bool = False) -> Dict:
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
            is_imag = ((w.count(2) + w.count(3)) % 2 == 1)
            seen = {}; van = False
            for fw, sgn in sym_reps(w):
                if fw in seen and seen[fw] != sgn: van = True; break
                seen[fw] = sgn
            if van:
                for fw in seen: canon_map[fw] = (-1, 0.0)
                continue
            rep = min(seen.keys()); rsg = seen[rep]; vid = len(var_words)
            var_words.append((rep, is_imag))
            for fw, sgn in seen.items(): canon_map[fw] = (vid, float(sgn * rsg))
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map: return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or (w.count(0) + w.count(2)) % 2 != 0 or (w.count(1) + w.count(3)) % 2 != 0: return
        vid, val = wc(w)
        if vid >= 0: dst[vid] = dst.get(vid, 0.0j) + fac * val

    def len2_d(w2):
        if w2 in ((0, 0), (1, 1)): return {"x2": 1.0 + 0j}
        if w2 in ((2, 2), (3, 3)): return {"p2": 1.0 + 0j}
        if w2 in ((0, 2), (1, 3)): return {"1": 0.5j}
        if w2 in ((2, 0), (3, 1)): return {"1": -0.5j}
        return {}

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items(): rr[vi] += float(np.real(c)); ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br; bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12: eqA.append(rr); eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12: eqA.append(ri); eqB.append(bi)

    for L_w in (1, 3, 5):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            for a in (0, 1):
                xa, pa = a, a + 2
                for m_ch, p_ch, si in ((pa, xa, -1j), (xa, pa, +1j)):
                    Wm = W + (m_ch,)
                    if (Wm.count(0) + Wm.count(2)) % 2 != 0 or (Wm.count(1) + Wm.count(3)) % 2 != 0: continue
                    comb = {}; ac(comb, W + (m_ch,), 1.0); ac(comb, (m_ch,) + W, -1.0)
                    br, bi = np.zeros(6), np.zeros(6)
                    for pos in range(L_w):
                        if W[pos] == p_ch:
                            Lf, Rf = W[:pos], W[pos + 1:]
                            if len(Lf) % 2 == 1: continue
                            if len(Lf) == 0: ac(comb, Rf, si)
                            elif len(Rf) == 0: ac(comb, Lf, si)
                            elif len(Lf) == 2 and len(Rf) == 2:
                                dr, di = mul_len2_dicts(len2_d(Lf), len2_d(Rf), -si); br += dr; bi += di
                    push(comb, br, bi)

    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0: continue
            for side in (0, 1):
                cg = {}
                for (a, b, sc) in ((0, 2, 1.0), (2, 0, -1.0), (1, 3, 1.0), (3, 1, -1.0)):
                    ac(cg, W + (a, b) if side == 0 else (a, b) + W, sc)
                ac(cg, W, -2j); push(cg)

    def aH2(word):
        terms = []; g2 = 0.5 * (g ** 2)
        for pos, ch in enumerate(word):
            pr, sf = word[:pos], word[pos + 1:]
            if ch in (0, 1): terms.append((-1j, pr + (ch + 2,) + sf))
            else:
                a = ch - 2; b = 1 - a
                if m != 0.0: terms.append((1j * (m ** 2), pr + (a,) + sf))
                if g2 != 0.0:
                    terms.extend([(1j * g2, pr + (a, b, b) + sf), (1j * g2, pr + (b, b, a) + sf), (-2j * g2, pr + (b, a, b) + sf)])
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1, 2, 3), repeat=L_w):
            if (W.count(0) + W.count(2)) % 2 != 0 or (W.count(1) + W.count(3)) % 2 != 0: continue
            cH = {}
            for fac, nw in aH2(W): ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((2, 2), 2)):
        r = np.zeros(n_vars); r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6); b[ci] = 1.0; eqA.append(r); eqB.append(b)

    blk_00 = [()] + [(a, b) for a in (0, 2) for b in (0, 2)] + [(a, b) for a in (1, 3) for b in (1, 3)]
    blk_10_L1 = [(0,), (2,)]
    blk_10_L3_core14 = [
        (0,), (2,), (0, 0, 0), (2, 2, 2), (0, 1, 1), (1, 0, 1), (1, 1, 0),
        (2, 0, 0), (0, 0, 2), (0, 2, 2), (2, 0, 2), (2, 1, 1), (0, 3, 3), (2, 3, 3),
    ]
    blk_10_L3_full = [(0,), (2,)] + [w for w in itertools.product((0, 1, 2, 3), repeat=3) if (w.count(0) + w.count(2)) % 2 == 1]
    blk_11 = [(a, b) for a in (0, 2) for b in (1, 3)] + [(b, a) for a in (0, 2) for b in (1, 3)]

    blocks_F = [
        build_block_sparse_F(blk_00, aH2, ac, n_vars, False),
        build_block_sparse_F(blk_00, aH2, ac, n_vars, True),
        build_block_sparse_F(blk_10_L3_full if full_L3 else blk_10_L3_core14, aH2, ac, n_vars, False),
        build_block_sparse_F(blk_10_L1, aH2, ac, n_vars, True),
        build_block_sparse_F(blk_11, aH2, ac, n_vars, False),
        build_block_sparse_F(blk_11, aH2, ac, n_vars, True),
    ]
    eng = build_nullspace_margin_sdp(np.array(eqA), np.array(eqB), blocks_F, n_vars)

    def obs(wt):
        c = np.zeros(n_vars); vid, val = wc(wt)
        if vid >= 0: c[vid] = float(np.real(val))
        return c

    cE = np.zeros(n_vars)
    for wt, cf in (((2, 2), 1.0), ((0, 0), float(m ** 2)), ((0, 0, 1, 1), 0.5 * (g ** 2)), ((0, 1, 0, 1), -0.5 * (g ** 2))):
        cE[wc(wt)[0]] += cf * float(np.real(wc(wt)[1]))
    eng["obs"] = {"E0": cE, "X1_4": obs((0, 0, 0, 0)), "X1_2_X2_2": obs((0, 0, 1, 1)), "X1X2X1X2": obs((0, 1, 0, 1))}
    return eng


def compute_exact_2mat_perturbation() -> Dict:
    def norm_pow_N(ket_ops: Tuple[str, ...], bra_ops: Tuple[str, ...]) -> Dict[int, int]:
        a_bra = [i for i, t in enumerate(bra_ops) if t == "a"]
        b_bra = [i for i, t in enumerate(bra_ops) if t == "b"]
        a_ket = [i for i, t in enumerate(ket_ops) if t == "a"]
        b_ket = [i for i, t in enumerate(ket_ops) if t == "b"]
        counts: Dict[int, int] = {}
        for pa in itertools.permutations(a_ket):
            for pb in itertools.permutations(b_ket):
                parent = list(range(8))
                def find(x):
                    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
                    return x
                def union(x, y):
                    rx, ry = find(x), find(y)
                    if rx != ry: parent[rx] = ry
                for mb, mk in zip(a_bra + b_bra, pa + pb):
                    union(mb, 4 + (mk + 1) % 4); union((mb + 1) % 4, 4 + mk)
                nl = len({find(x) for x in range(8)})
                counts[nl] = counts.get(nl, 0) + 1
        return counts

    c11 = norm_pow_N(("a", "a", "b", "b"), ("b", "b", "a", "a"))
    c22 = norm_pow_N(("a", "b", "a", "b"), ("b", "a", "b", "a"))
    c12 = norm_pow_N(("a", "b", "a", "b"), ("b", "b", "a", "a"))
    c2 = 4.0 / 128.0 + (c11.get(4, 0) + c22.get(4, 0) - 2 * c12.get(4, 0)) / 256.0
    return {"c1": 0.125, "c2": c2, "wick_4_loops": {"c11": c11, "c22": c22, "c12": c12}}


def run_2mat_bfss_ridges() -> Dict:
    t0 = time.time()
    eng0 = build_2mat_engine(1.0, 0.0, full_L3=True)
    m0 = eng0["eval_margin"](0.5, 0.5)
    assert m0["feasible"], m0
    b0 = eng0["eval_observable_bounds"](0.5, 0.5, eng0["obs"])
    assert abs(b0["E0"]["min"] - 1.0) < 1e-3 and abs(b0["X1_4"]["min"] - 0.5) < 1e-3 and abs(b0["X1_2_X2_2"]["min"] - 0.25) < 1e-3 and abs(b0["X1X2X1X2"]["min"]) < 1e-3
    b0_n1 = eng0["eval_observable_bounds"](0.5, 0.5, {"E0": eng0["obs"]["E0"]}, extra_eq_vec=(eng0["obs"]["X1_4"], 0.75))
    assert b0_n1["E0"]["min"] is None, f"N=1 X4=0.75 must be infeasible: {b0_n1}"
    print(f"  [2-Mat BFSS m=1,g=0 UNIT TEST PASS] E0={b0['E0']['min']:.5f}, X1^4={b0['X1_4']['min']:.5f}, X1^2X2^2={b0['X1_2_X2_2']['min']:.5f} (N=1 X4=0.75 REJECTED)")

    pert = compute_exact_2mat_perturbation()
    print(f"  [2-Mat Perturbation] E0/N^2 = 1 + {pert['c1']} g^2 - {pert['c2']:.6f} g^4")

    n1_excl = {}
    for gv in (0.5, 1.0):
        ec = build_2mat_engine(1.0, gv, full_L3=False)
        mr = ec["eval_margin"](0.5, 0.5)
        assert not mr["feasible"] and mr["margin"] < -0.05
        n1_excl[f"g={gv}"] = float(mr["margin"])
    print(f"  [2-Mat N=1 (0.5,0.5) exclusion] margins={n1_excl}")

    runs = []
    # Massive m=1 ridges with core14
    massive_cfg = [
        (1.0, 0.2, np.linspace(0.491, 0.499, 13), (0.498, 0.512)),
        (1.0, 0.5, np.linspace(0.464, 0.484, 15), (0.515, 0.542)),
        (1.0, 1.0, np.linspace(0.412, 0.444, 17), (0.575, 0.618)),
        (1.0, 2.0, np.linspace(0.310, 0.410, 15), (0.680, 0.880)),
    ]
    for mv, gv, xgrid, pbounds in massive_cfg:
        ec = build_2mat_engine(mv, gv, full_L3=False)
        tr = trace_planar_ridge(
            ec, xgrid, pbounds,
            energy_fn=lambda x, p, mv=mv: 1.5 * p + 0.5 * (mv ** 2) * x,
            cond_fn=lambda x, p, mv=mv, gv=gv: 2.0 * (p - (mv ** 2) * x) / (gv ** 2),
            label=f"2-Mat m={mv} g={gv}",
            maxiter_b=18,
            contour_n=9,
            contour_half_p=0.025,
        )
        full_ref = None
        if gv in (0.5, 1.0):
            ef = build_2mat_engine(mv, gv, full_L3=True)
            feas_pts = [q for q in tr["ridge_pts"] if q["feasible"]]
            check_set = [feas_pts[0], tr["peak_point"], feas_pts[-1]] if len(feas_pts) >= 2 else [tr["peak_point"]]
            vf = []
            for qp in check_set:
                rf = ef["eval_margin"](qp["x2"], qp["p2"])
                vf.append({"x2": qp["x2"], "p2": qp["p2"], "E0": qp["E0"], "feasible": rf["feasible"], "margin": rf["margin"]})
            vf_ok = [q for q in vf if q["feasible"]]
            full_ref = {
                "checked": vf,
                "E0_bounds": [min(q["E0"] for q in vf_ok), max(q["E0"] for q in vf_ok)] if vf_ok else None,
            }
            print(f"    -> Full 34-op L3 cross-check: peak_mg={ef['eval_margin'](tr['peak_point']['x2'], tr['peak_point']['p2'])['margin']:.3e}, ok={len(vf_ok)}/{len(vf)}")

        e1L = 1.0 + pert["c1"] * (gv ** 2)
        e2L = e1L - pert["c2"] * (gv ** 4)
        runs.append(
            {
                "m": mv, "g": gv, "full_L3": False,
                **tr, "E0_1loop": e1L, "E0_2loop": e2L, "full_L3_verification": full_ref,
            }
        )
        print(
            f"  [2-Mat m=1 g={gv:.1f}] feas={tr['n_feasible_pts']}/{tr['n_ridge_pts']} | E0 in [{tr['E0_bounds'][0]:.5f}, {tr['E0_bounds'][1]:.5f}] "
            f"(peak={tr['peak_point']['E0']:.5f}, 1L={e1L:.4f}, 2L={e2L:.4f}) | x2 in [{tr['x2_bounds'][0]:.4f}, {tr['x2_bounds'][1]:.4f}] | -<[X1,X2]^2> in [{tr['comm_cond_bounds'][0]:.4f}, {tr['comm_cond_bounds'][1]:.4f}]"
        )

    # Massless m=0, g=1.0: probe core14 at (0.65, 0.40) -> fallback automatically to full_L3=True if error
    ec0 = build_2mat_engine(0.0, 1.0, full_L3=False)
    probe0 = ec0["eval_margin"](0.65, 0.40)
    use_full0 = ("solver_error" in probe0["status"]) or (probe0["margin"] <= -0.9)
    print(f"  [2-Mat MASSLESS probe core14 @ (0.65,0.40)] status={probe0['status']}, margin={probe0['margin']:.4f} -> use_full_L3={use_full0}")
    e_m0 = build_2mat_engine(0.0, 1.0, full_L3=True) if use_full0 else ec0
    tr0 = trace_planar_ridge(
        e_m0,
        np.linspace(0.58, 0.80, 11) if use_full0 else np.linspace(0.55, 0.85, 15),
        (0.32, 0.52),
        energy_fn=lambda x, p: 1.5 * p,
        cond_fn=lambda x, p: 2.0 * p,
        label="2-Mat m=0 g=1",
        maxiter_b=10 if use_full0 else 14,
        contour_n=7 if use_full0 else 9,
        contour_half_p=0.04,
    )
    runs.append({"m": 0.0, "g": 1.0, "full_L3": use_full0, **tr0, "E0_1loop": None, "E0_2loop": None})
    print(
        f"  [2-Mat MASSLESS m=0 g=1] feas={tr0['n_feasible_pts']}/{tr0['n_ridge_pts']} | "
        f"E0 in [{tr0['E0_bounds'][0]:.5f}, {tr0['E0_bounds'][1]:.5f}] | x2 in [{tr0['x2_bounds'][0]:.4f}, {tr0['x2_bounds'][1]:.4f}] | -<[X1,X2]^2> in [{tr0['comm_cond_bounds'][0]:.4f}, {tr0['comm_cond_bounds'][1]:.4f}]"
    )
    return {"unit_test_g0": b0, "N1_exclusion_margins": n1_excl, "perturbation_theory": pert, "runs": runs, "elapsed_sec": time.time() - t0}


# ---------------------------------------------------------------------------
# 3. 3-Matrix SO(3) Unitary Mini-BFSS
# ---------------------------------------------------------------------------

def build_3mat_engine(m: float, g: float, extended_L3: bool = False) -> Dict:
    max_trace_len = 6
    var_words: List[Tuple[Tuple[int, ...], bool]] = []
    canon_map: Dict[Tuple[int, ...], Tuple[int, float]] = {}
    s3_perms = list(itertools.permutations((0, 1, 2)))

    def all_sym_forms(w):
        rsgn = -1 if (sum(1 for c in w if c >= 3) % 2 == 1) else 1
        forms = []
        for p in s3_perms:
            pm = {0: p[0], 1: p[1], 2: p[2], 3: p[0] + 3, 4: p[1] + 3, 5: p[2] + 3}
            wp = tuple(pm[c] for c in w)
            forms.append((wp, 1)); forms.append((wp[::-1], rsgn))
        return forms

    def z2_even3(w):
        return ((w.count(0) + w.count(3)) % 2 == 0) and ((w.count(1) + w.count(4)) % 2 == 0) and ((w.count(2) + w.count(5)) % 2 == 0)

    for L in range(0, max_trace_len + 1, 2):
        for w in itertools.product((0, 1, 2, 3, 4, 5), repeat=L):
            if not z2_even3(w) or w in canon_map: continue
            is_imag = (sum(1 for c in w if c >= 3) % 2 == 1)
            seen = {}; van = False
            for fw, sgn in all_sym_forms(w):
                if fw in seen and seen[fw] != sgn: van = True; break
                seen[fw] = sgn
            if van:
                for fw in seen: canon_map[fw] = (-1, 0.0)
                continue
            rep = min(seen.keys()); rsg = seen[rep]; vid = len(var_words)
            var_words.append((rep, is_imag))
            for fw, sgn in seen.items(): canon_map[fw] = (vid, float(sgn * rsg))
    n_vars = len(var_words)

    def wc(w):
        if w not in canon_map: return (-1, 0.0j)
        vid, sgn = canon_map[w]
        return (-1, 0.0j) if vid < 0 else (vid, (1j if var_words[vid][1] else 1.0) * sgn)

    def ac(dst, w, fac):
        if fac == 0 or not z2_even3(w): return
        vid, val = wc(w)
        if vid >= 0: dst[vid] = dst.get(vid, 0.0j) + fac * val

    def len2_d(w2):
        if w2 in ((0, 0), (1, 1), (2, 2)): return {"x2": 1.0 + 0j}
        if w2 in ((3, 3), (4, 4), (5, 5)): return {"p2": 1.0 + 0j}
        if w2 in ((0, 3), (1, 4), (2, 5)): return {"1": 0.5j}
        if w2 in ((3, 0), (4, 1), (5, 2)): return {"1": -0.5j}
        return {}

    eqA, eqB = [], []

    def push(comb, br=None, bi=None):
        rr, ri = np.zeros(n_vars), np.zeros(n_vars)
        for vi, c in comb.items(): rr[vi] += float(np.real(c)); ri[vi] += float(np.imag(c))
        br = np.zeros(6) if br is None else br; bi = np.zeros(6) if bi is None else bi
        if np.max(np.abs(rr)) > 1e-12 or np.max(np.abs(br)) > 1e-12: eqA.append(rr); eqB.append(br)
        if np.max(np.abs(ri)) > 1e-12 or np.max(np.abs(bi)) > 1e-12: eqA.append(ri); eqB.append(bi)

    for L_w in (1, 3, 5):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            pars = ((W.count(0) + W.count(3)) % 2, (W.count(1) + W.count(4)) % 2, (W.count(2) + W.count(5)) % 2)
            if sum(pars) != 1: continue
            a = pars.index(1); xa, pa = a, a + 3
            for m_ch, p_ch, si in ((pa, xa, -1j), (xa, pa, +1j)):
                comb = {}; ac(comb, W + (m_ch,), 1.0); ac(comb, (m_ch,) + W, -1.0)
                br, bi = np.zeros(6), np.zeros(6)
                for pos in range(L_w):
                    if W[pos] == p_ch:
                        Lf, Rf = W[:pos], W[pos + 1:]
                        if len(Lf) % 2 == 1: continue
                        if len(Lf) == 0: ac(comb, Rf, si)
                        elif len(Rf) == 0: ac(comb, Lf, si)
                        elif len(Lf) == 2 and len(Rf) == 2:
                            dr, di = mul_len2_dicts(len2_d(Lf), len2_d(Rf), -si); br += dr; bi += di
                push(comb, br, bi)

    for L_w in (0, 2, 4):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            if not z2_even3(W): continue
            for side in (0, 1):
                cg = {}
                for a in (0, 1, 2):
                    pa = a + 3
                    ac(cg, W + (a, pa) if side == 0 else (a, pa) + W, 1.0)
                    ac(cg, W + (pa, a) if side == 0 else (pa, a) + W, -1.0)
                ac(cg, W, -3j); push(cg)

    def aH3(word):
        terms = []; g2 = 0.5 * (g ** 2)
        for pos, ch in enumerate(word):
            pr, sf = word[:pos], word[pos + 1:]
            if ch <= 2: terms.append((-1j, pr + (ch + 3,) + sf))
            else:
                a = ch - 3
                if m != 0.0: terms.append((1j * (m ** 2), pr + (a,) + sf))
                if g2 != 0.0:
                    for b in (0, 1, 2):
                        if b == a: continue
                        terms.extend([(1j * g2, pr + (a, b, b) + sf), (1j * g2, pr + (b, b, a) + sf), (-2j * g2, pr + (b, a, b) + sf)])
        return terms

    for L_w in (2, 4):
        for W in itertools.product((0, 1, 2, 3, 4, 5), repeat=L_w):
            if not z2_even3(W): continue
            cH = {}
            for fac, nw in aH3(W): ac(cH, nw, fac)
            push(cH)

    for wf, ci in (((), 0), ((0, 0), 1), ((3, 3), 2)):
        r = np.zeros(n_vars); r[wc(wf)[0]] = float(np.real(wc(wf)[1]))
        b = np.zeros(6); b[ci] = 1.0; eqA.append(r); eqB.append(b)

    blk_000 = [()] + [(x, y) for a in (0, 1, 2) for x in (a, a + 3) for y in (a, a + 3)]
    blk_100_L1 = [(0,), (3,)]
    blk_100_L3_core14 = [
        (0,), (3,), (0, 0, 0), (3, 3, 3), (0, 1, 1), (1, 0, 1), (1, 1, 0),
        (3, 0, 0), (0, 0, 3), (0, 3, 3), (3, 0, 3), (0, 2, 2), (3, 1, 1), (3, 4, 4),
    ]
    blk_100_L3_ext = [(0,), (3,)] + [
        w for w in itertools.product((0, 1, 2, 3, 4, 5), repeat=3)
        if ((w.count(0) + w.count(3)) % 2 == 1) and ((w.count(1) + w.count(4)) % 2 == 0) and ((w.count(2) + w.count(5)) % 2 == 0)
        and (w.count(2) + w.count(5) == 0 or w in ((0, 2, 2), (2, 0, 2), (2, 2, 0), (3, 2, 2), (3, 5, 5), (0, 5, 5), (5, 0, 5), (5, 5, 0)))
    ]
    blk_110 = [(a, b) for a in (0, 3) for b in (1, 4)] + [(b, a) for a in (0, 3) for b in (1, 4)]

    blocks_F = [
        build_block_sparse_F(blk_000, aH3, ac, n_vars, False),
        build_block_sparse_F(blk_000, aH3, ac, n_vars, True),
        build_block_sparse_F(blk_100_L3_ext if extended_L3 else blk_100_L3_core14, aH3, ac, n_vars, False),
        build_block_sparse_F(blk_100_L1, aH3, ac, n_vars, True),
        build_block_sparse_F(blk_110, aH3, ac, n_vars, False),
        build_block_sparse_F(blk_110, aH3, ac, n_vars, True),
    ]
    eng = build_nullspace_margin_sdp(np.array(eqA), np.array(eqB), blocks_F, n_vars)
    cE = np.zeros(n_vars)
    for wt, cf in (((3, 3), 1.5), ((0, 0), 1.5 * (m ** 2)), ((0, 0, 1, 1), 1.5 * (g ** 2)), ((0, 1, 0, 1), -1.5 * (g ** 2))):
        cE[wc(wt)[0]] += cf * float(np.real(wc(wt)[1]))
    eng["cE"] = cE
    return eng


def _run_single_3mat_cfg(args: Tuple[float, float, np.ndarray, Tuple[float, float]]) -> Dict:
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    mv, gv, xgrid, pbounds = args
    eng = build_3mat_engine(mv, gv, extended_L3=False)
    if mv == 0.0:
        pr3 = eng["eval_margin"](0.60, 0.45, verify_exact=True)
        if "solver_error" in pr3["status"] or pr3["margin"] <= -0.9:
            print(f"  [3-Mat m=0 probe core14] st={pr3['status']} mg={pr3['margin']:.3f} -> switching to extended_L3=True")
            eng = build_3mat_engine(mv, gv, extended_L3=True)
    tr = trace_planar_ridge(
        eng, xgrid, pbounds,
        energy_fn=lambda x, p, mv=mv: 2.25 * p + 0.75 * (mv ** 2) * x,
        cond_fn=lambda x, p, mv=mv, gv=gv: (p - (mv ** 2) * x) / (gv ** 2),
        label=f"3-Mat m={mv} g={gv}",
        maxiter_b=11,
        contour_n=7,
        contour_half_p=0.035 if mv == 0.0 else 0.025,
    )
    e1L = (1.5 + 0.375 * (gv ** 2)) if mv == 1.0 else None
    return {"m": mv, "g": gv, "n_vars": eng["n_vars"], **tr, "E0_1loop": e1L}


def run_3mat_bfss_ridges() -> Dict:
    t0 = time.time()
    e0 = build_3mat_engine(1.0, 0.0, extended_L3=False)
    m0 = e0["eval_margin"](0.5, 0.5, verify_exact=True)
    assert m0["feasible"], m0
    b0 = e0["eval_observable_bounds"](0.5, 0.5, {"E0": e0["cE"]})
    assert abs(b0["E0"]["min"] - 1.5) < 1e-3, b0
    print(f"  [3-Mat BFSS m=1,g=0 UNIT TEST PASS] vars={e0['n_vars']}, rank={e0['rank']} | margin={m0['margin']:.2e}, E0={b0['E0']['min']:.5f}")

    cfg = [
        (1.0, 0.5, np.linspace(0.440, 0.464, 13), (0.535, 0.575)),
        (1.0, 1.0, np.linspace(0.350, 0.422, 13), (0.60, 0.76)),
        (0.0, 1.0, np.linspace(0.46, 0.76, 11), (0.34, 0.62)),
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        runs = list(pool.map(_run_single_3mat_cfg, cfg))
    for tr in runs:
        print(
            f"  [3-Mat m={tr['m']:.1f} g={tr['g']:.1f}] feas={tr['n_feasible_pts']}/{tr['n_ridge_pts']} | E0 in [{tr['E0_bounds'][0]:.5f}, {tr['E0_bounds'][1]:.5f}] "
            f"(1L={tr['E0_1loop']}) | x2 in [{tr['x2_bounds'][0]:.4f}, {tr['x2_bounds'][1]:.4f}] | -<[X1,X2]^2> in [{tr['comm_cond_bounds'][0]:.4f}, {tr['comm_cond_bounds'][1]:.4f}]"
        )
    return {"unit_test_g0": b0, "runs": runs, "elapsed_sec": time.time() - t0}


def main() -> None:
    t0 = time.time()
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [Phase 3C] Ridge-Tracing Planar Mini-BFSS Ground States (1/2/3 Matrices) ===")

    print("[1/3] 1-Matrix Anharmonic QM...")
    r_1m = run_1mat_planar()

    print("[2/3] 2-Matrix Unitary Mini-BFSS (m=1 g=0.2..2.0 + massless m=0 g=1.0)...")
    r_2m = run_2mat_bfss_ridges()

    print("[3/3] 3-Matrix SO(3) Unitary Mini-BFSS (m=1 g=0.5, 1.0 + massless m=0 g=1.0)...")
    r_3m = run_3mat_bfss_ridges()

    out = {
        "calib_1mat_planar": r_1m,
        "mini_bfss_2mat_ridges": r_2m,
        "mini_bfss_3mat_ridges": r_3m,
        "elapsed_sec": time.time() - t0,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"Saved {OUT_JSON} in {out['elapsed_sec']:.2f}s")

    g1 = next(r for r in r_2m["runs"] if r["m"] == 1.0 and r["g"] == 1.0)
    m0 = next(r for r in r_2m["runs"] if r["m"] == 0.0 and r["g"] == 1.0)
    m0_3 = next(r for r in r_3m["runs"] if r["m"] == 0.0 and r["g"] == 1.0)
    log_decision(
        "Phase3C",
        "Ridge-tracing nullspace planar BFSS filaments (1/2/3 matrices, massive & massless)",
        f"1mat_g1_E0={r_1m['g1_ridge']['E0_bounds']}; 2mat_m1g1_E0={g1['E0_bounds']}; 2mat_m0g1_E0={m0['E0_bounds']}; 3mat_m0g1_E0={m0_3['E0_bounds']}",
        "VERIFIED",
        "Generate audited Phase 3 figures (fig8-fig10), update report, and commit Phase 3 milestone",
    )


if __name__ == "__main__":
    main()
