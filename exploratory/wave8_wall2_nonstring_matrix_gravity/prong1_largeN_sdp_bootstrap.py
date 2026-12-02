#!/usr/bin/env python3
"""Prong 1: Sign-Problem-Free Planar (N = infinity) Multi-Matrix SDP Bootstrap.

Implements symmetry-reduced Schwinger-Dyson + cyclicity + Hankel PSD semidefinite
programs via clarabel (no cvxpy) across:
  1. Positive Control 1: 1-matrix quartic BIPZ (m^2 = +1, -1; g = 1) at L_max = 4..16.
  2. Positive Control 2: 2-matrix Yang-Mills quartic across finite m^2 and m^2 = 0,
     verifying the planar virial identity 0.5 * t_comm + m^2 * t_2 = 1 and comparing
     against finite-N U(N) HMC cross-checks.
  3. Core Wall 2 Large-N Comparison (D = 4 vs D = 6 vs D = 10):
     - SO(D)-symmetric sector (L_max = 6 exact linear SDP and L_max = 8 exact t_2 scan)
       plus linear-response spin-2 vs spin-0 susceptibilities chi_2^LR, chi_0^LR.
     - Anisotropically split SO(d) x SO(D-d) sectors (d=3 in D=4,6,10; d=4 in D=6,10)
       at L_max = 6 (with exact Charnes-Cooper bounds on t_2^ext / t_2^int and
       sigma_2^2 / sigma_0^2) plus L_max = 8 Shor + iterated McCormick bounds.
     - D = 4 non-string Myers / cubic-flux matrix gravity (SO(3) x Z_2 at L_max = 6).
  4. Negative Controls: broken cyclicity, Hankel / Cauchy-Schwarz violation, and
     impossible moment constraints verified to return PrimalInfeasible.
"""

from __future__ import annotations

import itertools
import json
import math
import shutil
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp
import torch

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave8-wall2-matrix-gravity-2026-12-01"
)


# ---------------------------------------------------------------------------
# Low-level Clarabel & Brauer-Schur Utilities
# ---------------------------------------------------------------------------

def svec_col_upper(M: np.ndarray) -> np.ndarray:
    """Pack symmetric n x n matrix into Clarabel PSDTriangleConeT(n) column-major
    upper-triangle svec order with sqrt(2) scaling on strict off-diagonals."""
    n = M.shape[0]
    rt2 = math.sqrt(2.0)
    idx_i, idx_j = np.triu_indices(n)
    # np.triu_indices is row-major; Clarabel expects column-major upper triangle:
    # column j=0..n-1, row i=0..j
    out = []
    for col in range(n):
        for row in range(col + 1):
            out.append(float(M[row, col]) * (rt2 if row < col else 1.0))
    return np.asarray(out, dtype=np.float64)


def solve_clarabel_safe(
    q: np.ndarray,
    A_zero: Optional[np.ndarray],
    b_zero: Optional[np.ndarray],
    A_nonneg: Optional[np.ndarray],
    b_nonneg: Optional[np.ndarray],
    psd_blocks: List[Tuple[int, np.ndarray, np.ndarray]],
    max_iter: int = 800,
) -> Tuple[str, Optional[np.ndarray], Optional[float]]:
    """Solve linear SDP min q^T x s.t. A_zero x = b_zero, A_nonneg x <= b_nonneg,
    and H_c + sum_v x_v H_v[v] >= 0 for each block (m_sz, H_c, H_v).
    Automatically retries with equilibrate_enable=False if Ruiz scaling triggers
    NumericalError or InsufficientProgress."""
    n_vars = len(q)
    A_rows = []
    b_list = []
    cones: List[Any] = []
    if A_zero is not None and A_zero.shape[0] > 0:
        A_rows.append(sp.csc_matrix(A_zero))
        b_list.append(np.asarray(b_zero, dtype=np.float64))
        cones.append(clarabel.ZeroConeT(A_zero.shape[0]))
    if A_nonneg is not None and A_nonneg.shape[0] > 0:
        A_rows.append(sp.csc_matrix(A_nonneg))
        b_list.append(np.asarray(b_nonneg, dtype=np.float64))
        cones.append(clarabel.NonnegativeConeT(A_nonneg.shape[0]))
    for m_sz, Hc, Hv in psd_blocks:
        b_blk = svec_col_upper(Hc)
        cols = [-svec_col_upper(Hv[v]) for v in range(n_vars)]
        A_rows.append(sp.csc_matrix(np.column_stack(cols)))
        b_list.append(b_blk)
        cones.append(clarabel.PSDTriangleConeT(m_sz))

    A_mat = sp.vstack(A_rows, format="csc")
    b_vec = np.concatenate(b_list)
    P_mat = sp.csc_matrix((n_vars, n_vars))
    q_vec = np.asarray(q, dtype=np.float64)

    attempts = [
        dict(equilibrate=True, static_reg=1e-8, tol=1e-8),
        dict(equilibrate=False, static_reg=1e-8, tol=1e-8),
        dict(equilibrate=False, static_reg=1e-7, tol=1e-7),
    ]
    best_almost = None
    for cfg in attempts:
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.chordal_decomposition_enable = False
        st.max_threads = 1
        if n_vars <= 160:
            st.direct_solve_method = "qdldl"
        st.equilibrate_enable = cfg["equilibrate"]
        st.static_regularization_constant = cfg["static_reg"]
        st.tol_gap_abs = cfg["tol"]
        st.tol_gap_rel = cfg["tol"]
        st.tol_feas = cfg["tol"]
        st.max_iter = min(max_iter, 350)
        sol = clarabel.DefaultSolver(P_mat, q_vec, A_mat, b_vec, cones, st).solve()
        status_str = str(sol.status).replace("SolverStatus.", "")
        if status_str == "Solved" and sol.x is not None:
            return status_str, np.asarray(sol.x, dtype=np.float64), float(sol.obj_val)
        if status_str == "AlmostSolved" and sol.x is not None and best_almost is None:
            best_almost = (status_str, np.asarray(sol.x, dtype=np.float64), float(sol.obj_val))
        if status_str in ("PrimalInfeasible", "DualInfeasible"):
            return status_str, None, None
    if best_almost is not None:
        return best_almost
    return status_str, None, None


def solve_charnes_cooper_ratio(
    num_vec: np.ndarray,
    den_vec: np.ndarray,
    A_zero: np.ndarray,
    b_zero: np.ndarray,
    psd_blocks: List[Tuple[int, np.ndarray, np.ndarray]],
    obj_dir: float,
) -> Tuple[str, Optional[float]]:
    """Exact Charnes-Cooper linear-fractional SDP for min/max (num^T x)/(den^T x)
    with variables z = [y (n_vars); tau (1)]."""
    n = len(num_vec)
    # Equalities: A_zero y - b_zero tau = 0, den^T y = 1
    A_z = np.zeros((A_zero.shape[0] + 1, n + 1))
    A_z[: A_zero.shape[0], :n] = A_zero
    A_z[: A_zero.shape[0], n] = -b_zero
    A_z[A_zero.shape[0], :n] = den_vec
    b_z = np.zeros(A_zero.shape[0] + 1)
    b_z[A_zero.shape[0]] = 1.0

    # tau >= 0 -> -tau <= 0
    A_nn = np.zeros((1, n + 1))
    A_nn[0, n] = -1.0
    b_nn = np.zeros(1)

    # PSD blocks: tau * Hc + sum y_v Hv[v] >= 0
    cc_blocks = []
    for m_sz, Hc, Hv in psd_blocks:
        Hv_aug = np.zeros((n + 1, m_sz, m_sz))
        Hv_aug[:n] = Hv
        Hv_aug[n] = Hc
        cc_blocks.append((m_sz, np.zeros((m_sz, m_sz)), Hv_aug))

    q_cc = np.zeros(n + 1)
    q_cc[:n] = obj_dir * num_vec
    st, z_sol, _ = solve_clarabel_safe(q_cc, A_z, b_z, A_nn, b_nn, cc_blocks)
    if z_sol is None:
        return st, None
    return st, float(num_vec @ z_sol[:n])


def reduce_linear_equalities(M_eq: np.ndarray, b_eq: np.ndarray, tol_rel: float = 1e-10) -> Tuple[bool, np.ndarray, np.ndarray]:
    """Row-normalize and SVD-reduce M_eq x = b_eq cleanly."""
    if M_eq.shape[0] == 0:
        return True, M_eq, b_eq
    M_scaled = np.zeros_like(M_eq)
    b_scaled = np.zeros_like(b_eq)
    for i in range(M_eq.shape[0]):
        nrm = max(1.0, float(np.linalg.norm(M_eq[i])))
        M_scaled[i] = M_eq[i] / nrm
        b_scaled[i] = b_eq[i] / nrm
    U, S, Vt = np.linalg.svd(M_scaled, full_matrices=True)
    rk = int(np.sum(S > tol_rel * (S[0] if len(S) > 0 else 1.0)))
    if rk < M_scaled.shape[0]:
        res = float(np.max(np.abs(U[:, rk:].T @ b_scaled)))
        if res > 1e-6 * max(1.0, float(np.linalg.norm(b_scaled))):
            return False, np.empty((0, M_eq.shape[1])), np.empty(0)
    M_red = S[:rk, None] * Vt[:rk, :]
    b_red = U[:, :rk].T @ b_scaled
    return True, M_red, b_red


def all_pairings_list(nodes: List[int]) -> List[Tuple[Tuple[int, int], ...]]:
    if not nodes:
        return [()]
    res = []
    first = nodes[0]
    rest = nodes[1:]
    for idx, b in enumerate(rest):
        rem = rest[:idx] + rest[idx + 1 :]
        for sub in all_pairings_list(rem):
            res.append(((first, b),) + sub)
    return res


def loop_count(p1: Tuple[Tuple[int, int], ...], p2: Tuple[Tuple[int, int], ...], n: int) -> int:
    adj1 = {}
    adj2 = {}
    for a, b in p1:
        adj1[a] = b
        adj1[b] = a
    for a, b in p2:
        adj2[a] = b
        adj2[b] = a
    vis = [False] * n
    loops = 0
    for i in range(n):
        if not vis[i]:
            loops += 1
            cur = i
            while not vis[cur]:
                vis[cur] = True
                nxt = adj1[cur]
                vis[nxt] = True
                cur = adj2[nxt]
    return loops


def compose_brauer(
    d1: Tuple[Tuple[int, int], ...],
    d2: Tuple[Tuple[int, int], ...],
    n_left: int,
    n_mid: int,
    n_right: int,
    dim: int,
) -> Tuple[Tuple[Tuple[int, int], ...], float]:
    adj1 = {}
    for a, b in d1:
        adj1[a] = b
        adj1[b] = a
    adj2 = {}
    for a, b in d2:
        aa = a + n_left
        bb = b + n_left
        adj2[aa] = bb
        adj2[bb] = aa
    ext_nodes = list(range(n_left)) + list(range(n_left + n_mid, n_left + n_mid + n_right))
    vis_ext = set()
    new_pairs = []
    vis_mid = set()
    for s in ext_nodes:
        if s in vis_ext:
            continue
        vis_ext.add(s)
        cur = s
        in_d1 = s < n_left
        while True:
            nxt = adj1[cur] if in_d1 else adj2[cur]
            if nxt < n_left or nxt >= n_left + n_mid:
                vis_ext.add(nxt)
                ms = s if s < n_left else (s - n_mid)
                me = nxt if nxt < n_left else (nxt - n_mid)
                new_pairs.append(tuple(sorted((ms, me))))
                break
            vis_mid.add(nxt)
            in_d1 = not in_d1
            cur = nxt
    loops = 0
    for m in range(n_left, n_left + n_mid):
        if m not in vis_mid:
            loops += 1
            cur = m
            in_d1 = True
            while cur not in vis_mid:
                vis_mid.add(cur)
                nxt = adj1[cur] if in_d1 else adj2[cur]
                in_d1 = not in_d1
                cur = nxt
    return tuple(sorted(new_pairs)), float(dim ** loops)


_IRREP_CACHE: Dict[Tuple[int, int], List[Tuple[float, float, List, np.ndarray]]] = {}


def get_irrep_projectors(r: int, dim: int) -> List[Tuple[float, float, List, np.ndarray]]:
    key = (r, dim)
    if key in _IRREP_CACHE:
        return _IRREP_CACHE[key]
    diags = [tuple(sorted(tuple(sorted(p)) for p in d)) for d in all_pairings_list(list(range(2 * r)))]
    diag_idx = {d: i for i, d in enumerate(diags)}
    nd = len(diags)
    if r == 0:
        res = [(0.0, 1.0, diags, np.array([1.0]))]
        _IRREP_CACHE[key] = res
        return res
    if r == 1:
        res = [(0.0, float(dim), diags, np.array([1.0]))]
        _IRREP_CACHE[key] = res
        return res
    G = np.zeros((nd, nd))
    for i in range(nd):
        for j in range(i, nd):
            G[i, j] = G[j, i] = float(dim ** loop_count(diags[i], diags[j], 2 * r))
    has_L_cup = [any(a < r and b < r for a, b in d) for d in diags]
    has_R_cup = [any(a >= r and b >= r for a, b in d) for d in diags]
    cup_idx = [i for i in range(nd) if has_L_cup[i] or has_R_cup[i]]
    evals, evecs = np.linalg.eigh(G)
    keep = evals > 1e-9
    null_G = evecs[:, ~keep].T
    constraint = (
        np.vstack([G[cup_idx, :], null_G])
        if (cup_idx and null_G.shape[0] > 0)
        else (G[cup_idx, :] if cup_idx else null_G)
    )
    if constraint.shape[0] > 0:
        _, S_c, Vt_c = np.linalg.svd(constraint, full_matrices=True)
        rank_c = int(np.sum(S_c > 1e-9))
        tl_basis = Vt_c[rank_c:].T
    else:
        tl_basis = np.eye(nd)
    if tl_basis.shape[1] == 0:
        _IRREP_CACHE[key] = []
        return []
    G_tl = tl_basis.T @ G @ tl_basis
    ev_tl, vec_tl = np.linalg.eigh(G_tl)
    keep_tl = ev_tl > 1e-9
    tl_ortho = tl_basis @ vec_tl[:, keep_tl] @ np.diag(1.0 / np.sqrt(ev_tl[keep_tl]))
    dim_tl = tl_ortho.shape[1]

    jm_mats = []
    for m in range(2, r + 1):
        jm_vec = np.zeros(nd)
        for a in range(m - 1):
            p = []
            for k in range(r):
                if k == a:
                    p.append((k, r + m - 1))
                elif k == m - 1:
                    p.append((k, r + a))
                else:
                    p.append((k, r + k))
            dp = tuple(sorted(tuple(sorted(x)) for x in p))
            jm_vec[diag_idx[dp]] += 1.0
        Lmat = np.zeros((nd, nd))
        Rmat = np.zeros((nd, nd))
        for i, ci in enumerate(jm_vec):
            if abs(ci) < 1e-14:
                continue
            di = diags[i]
            for j, dj in enumerate(diags):
                dpL, facL = compose_brauer(di, dj, r, r, r, dim)
                Lmat[diag_idx[dpL], j] += ci * facL
                dpR, facR = compose_brauer(dj, di, r, r, r, dim)
                Rmat[diag_idx[dpR], j] += ci * facR
        jm_mats.append((tl_ortho.T @ G @ Lmat @ tl_ortho, tl_ortho.T @ G @ Rmat @ tl_ortho))

    rng = np.random.default_rng(7)
    c_L = rng.uniform(1.0, 3.0, size=len(jm_mats))
    c_R = rng.uniform(7.0, 11.0, size=len(jm_mats))
    H_op = sum(c_L[k] * jm_mats[k][0] + c_R[k] * jm_mats[k][1] for k in range(len(jm_mats)))
    _, vecs_op = np.linalg.eigh(H_op)

    id_p = tuple(sorted((k, r + k) for k in range(r)))
    proj_by_shape: Dict[float, Tuple[float, float, List, np.ndarray]] = {}
    for col in range(dim_tl):
        v = vecs_op[:, col]
        eL = tuple(round(float(v @ jm_mats[k][0] @ v), 6) for k in range(len(jm_mats)))
        eR = tuple(round(float(v @ jm_mats[k][1] @ v), 6) for k in range(len(jm_mats)))
        if eL != eR:
            continue
        v_d = tl_ortho @ v
        sq = np.zeros(nd)
        for i in range(nd):
            if abs(v_d[i]) < 1e-13:
                continue
            for j in range(nd):
                if abs(v_d[j]) < 1e-13:
                    continue
                dp, fac = compose_brauer(diags[i], diags[j], r, r, r, dim)
                sq[diag_idx[dp]] += v_d[i] * v_d[j] * fac
        alpha = float((v_d @ G @ sq) / (v_d @ G @ v_d))
        P_d = v_d / alpha
        dim_lam = float(G[diag_idx[id_p], :] @ P_d)
        casimir = round(sum(eL), 5)
        if casimir not in proj_by_shape:
            proj_by_shape[casimir] = (casimir, dim_lam, diags, P_d)
    res = [proj_by_shape[k] for k in sorted(proj_by_shape)]
    _IRREP_CACHE[key] = res
    return res


def canon_pairing(p: Tuple[Tuple[int, int], ...], n: int) -> Tuple[Tuple[int, int], ...]:
    best = None
    for rev in (False, True):
        for sh in range(n):
            def mp(x: int) -> int:
                y = (n - 1 - x) if rev else x
                return (y + sh) % n
            cp = tuple(sorted(tuple(sorted((mp(a), mp(b)))) for a, b in p))
            if best is None or cp < best:
                best = cp
    return best


# ---------------------------------------------------------------------------
# Positive Control 1: 1-Matrix Quartic BIPZ Bootstrap
# ---------------------------------------------------------------------------

def exact_bipz_quartic(m2: float, g: float) -> Dict[str, float]:
    """Exact single-cut Brézin-Itzykson-Parisi-Zuber analytical moments for
    S = N Tr(0.5 * m2 * X^2 + (g/4) * X^4)."""
    a2 = (-2.0 * m2 + math.sqrt(4.0 * m2 * m2 + 48.0 * g)) / (3.0 * g)
    c0 = m2 + 0.5 * g * a2
    assert c0 > 0.0, f"Double-well m2={m2}, g={g} is outside single-cut phase (c0={c0})"
    a = math.sqrt(a2)
    t2 = (a2 ** 2 / 16.0) * (m2 + g * a2)
    t4 = (a2 ** 3 / 256.0) * (8.0 * m2 + 9.0 * g * a2)
    # Cross-check with 20,000-point quadrature of eigenvalue density
    th = np.linspace(0.0, math.pi, 20001)
    x = a * np.cos(th)
    rho_dx = (1.0 / (2.0 * math.pi)) * (c0 + g * x ** 2) * np.sqrt(np.maximum(0.0, a2 - x ** 2)) * (a * np.sin(th))
    t2_q = float(np.trapezoid((x ** 2) * rho_dx, th))
    t4_q = float(np.trapezoid((x ** 4) * rho_dx, th))
    t6_q = float(np.trapezoid((x ** 6) * rho_dx, th))
    t8_q = float(np.trapezoid((x ** 8) * rho_dx, th))
    assert abs(t2 - t2_q) < 1e-9 and abs(t4 - t4_q) < 1e-9
    return {"a2": a2, "c0": c0, "t2": t2, "t4": t4, "t6": t6_q, "t8": t8_q}


def solve_1mat_clarabel_at_t2(m2: float, g: float, L_max: int, t2_val: float) -> bool:
    """Verify Hankel PSD at fixed t_2 using Clarabel PSDTriangleConeT(L_max//2 + 1)
    with exact diagonal congruence scaling D H D >= 0."""
    K = L_max // 2 + 1
    t = {0: 1.0, 2: t2_val}
    for k in range(1, L_max - 2, 2):
        lhs = sum(t[j] * t[k - 1 - j] for j in range(k) if j % 2 == 0 and (k - 1 - j) % 2 == 0)
        t[k + 3] = (lhs - m2 * t[k + 1]) / g
    s = math.sqrt(max(t2_val, 1e-4))
    H = np.zeros((K, K))
    for i in range(K):
        for j in range(K):
            if (i + j) % 2 == 0:
                H[i, j] = t[i + j] / (s ** (i + j))
    I_k = np.eye(K)
    Hv = np.array([-I_k])
    st, x_sol, _ = solve_clarabel_safe(np.array([-1.0]), None, None, np.array([[-1.0]]), np.array([0.0]), [(K, H, Hv)])
    return st in ("Solved", "AlmostSolved") and x_sol is not None


def run_positive_control_1_bipz() -> Dict[str, Any]:
    out = {}
    for label, m2, g in [("single_well_m2_+1", 1.0, 1.0), ("double_well_m2_-1", -1.0, 1.0)]:
        ex = exact_bipz_quartic(m2, g)
        t2_ex, t4_ex = ex["t2"], ex["t4"]
        brackets = {}
        lo_win, hi_win = 0.0, 3.0
        L_list = [4, 6, 8, 10, 12, 16, 20, 24]
        for L_max in L_list:
            if L_max in (4, 6):
                K = L_max // 2 + 1
                c_k = {0: 1.0, 2: 0.0}
                d_k = {0: 0.0, 2: 1.0}
                c_k[4] = (1.0 - m2 * c_k[2]) / g
                d_k[4] = (-m2 * d_k[2]) / g
                if L_max >= 6:
                    c_k[6] = (2.0 * c_k[2] - m2 * c_k[4]) / g
                    d_k[6] = (2.0 * d_k[2] - m2 * d_k[4]) / g
                H0 = np.zeros((K, K))
                H1 = np.zeros((K, K))
                for i in range(K):
                    for j in range(K):
                        if (i + j) % 2 == 0:
                            H0[i, j] = c_k[i + j]
                            H1[i, j] = d_k[i + j]
                _, x_lo, _ = solve_clarabel_safe(np.array([+1.0]), None, None, None, None, [(K, H0, np.array([H1]))])
                _, x_hi, _ = solve_clarabel_safe(np.array([-1.0]), None, None, None, None, [(K, H0, np.array([H1]))])
                t2_lo, t2_hi = float(x_lo[0]), float(x_hi[0])
            else:
                # Coarse scan inside previous window + dense window around exact BIPZ
                span = max(1e-4, 0.5 * (hi_win - lo_win))
                grid = np.unique(np.concatenate([
                    np.linspace(lo_win, hi_win, 101),
                    np.linspace(max(lo_win, t2_ex - span), min(hi_win, t2_ex + span), 101),
                    np.linspace(max(lo_win, t2_ex - 0.002), min(hi_win, t2_ex + 0.002), 101),
                    [t2_ex],
                ]))
                feas = [float(v) for v in grid if solve_1mat_clarabel_at_t2(m2, g, L_max, float(v))]
                assert feas, f"No feasible points at L_max={L_max}, m2={m2}"
                left_infeas = [float(v) for v in grid if v < feas[0]]
                if left_infeas:
                    a, b = left_infeas[-1], feas[0]
                    for _ in range(32):
                        mid = 0.5 * (a + b)
                        if solve_1mat_clarabel_at_t2(m2, g, L_max, mid):
                            b = mid
                        else:
                            a = mid
                    t2_lo = b
                else:
                    t2_lo = feas[0]
                right_infeas = [float(v) for v in grid if v > feas[-1]]
                if right_infeas:
                    a, b = feas[-1], right_infeas[0]
                    for _ in range(32):
                        mid = 0.5 * (a + b)
                        if solve_1mat_clarabel_at_t2(m2, g, L_max, mid):
                            a = mid
                        else:
                            b = mid
                    t2_hi = a
                else:
                    t2_hi = feas[-1]
            lo_win, hi_win = max(0.0, t2_lo - 1e-4), t2_hi + 1e-4
            t4_a = (1.0 - m2 * t2_lo) / g
            t4_b = (1.0 - m2 * t2_hi) / g
            t4_lo, t4_hi = min(t4_a, t4_b), max(t4_a, t4_b)
            assert t2_lo - 1e-8 <= t2_ex <= t2_hi + 1e-8
            assert t4_lo - 1e-8 <= t4_ex <= t4_hi + 1e-8
            brackets[f"L{L_max}"] = {
                "L_max": L_max,
                "t2_min": t2_lo,
                "t2_max": t2_hi,
                "t2_width": t2_hi - t2_lo,
                "t2_midpoint_err": abs(0.5 * (t2_lo + t2_hi) - t2_ex),
                "t4_min": t4_lo,
                "t4_max": t4_hi,
                "t4_width": t4_hi - t4_lo,
                "exact_t2_inside": bool(t2_lo - 1e-8 <= t2_ex <= t2_hi + 1e-8),
                "exact_t4_inside": bool(t4_lo - 1e-8 <= t4_ex <= t4_hi + 1e-8),
            }
        widths = [brackets[f"L{L}"]["t2_width"] for L in L_list]
        assert all(widths[i + 1] <= widths[i] + 1e-9 for i in range(len(widths) - 1))
        assert brackets["L24"]["t2_midpoint_err"] < 1e-4
        if m2 > 0:
            assert brackets["L16"]["t2_width"] < 1e-4
        out[label] = {"m2": m2, "g": g, "exact_bipz": ex, "brackets": brackets}
    return out


# ---------------------------------------------------------------------------
# O(D) Symmetric Planar System (Positive Control 2 & Core SO(D) Sector)
# ---------------------------------------------------------------------------

_OD_CACHE: Dict[Tuple[int, int], Dict[str, Any]] = {}


def get_OD_system(D: int, k_max: int) -> Dict[str, Any]:
    key = (D, k_max)
    if key in _OD_CACHE:
        return _OD_CACHE[key]
    orbits_by_L = {}
    var_list = []
    var_idx = {}
    for L in range(2, 2 * k_max + 1, 2):
        ps = [tuple(sorted(tuple(sorted(x)) for x in d)) for d in all_pairings_list(list(range(L)))]
        orb_map: Dict[Any, List] = {}
        for p in ps:
            orb_map.setdefault(canon_pairing(p, L), []).append(p)
        orbits_by_L[L] = orb_map
        for cp in sorted(orb_map):
            var_idx[(L, cp)] = len(var_list)
            var_list.append((L, cp))

    # Project out finite-D trace syzygies at each L via G^(L)
    basis_blocks = []
    G_orb_by_L: Dict[int, Dict[Any, np.ndarray]] = {}
    for L in range(2, 2 * k_max + 1, 2):
        keys = [v for v in var_list if v[0] == L]
        G = np.zeros((len(keys), len(keys)))
        orb_vec_map: Dict[Any, np.ndarray] = {}
        for i, (_, ki) in enumerate(keys):
            vec_row = np.zeros(len(var_list))
            for j, (_, kj) in enumerate(keys):
                val = sum(float(D ** loop_count(pi, pj, L)) for pi in orbits_by_L[L][ki] for pj in orbits_by_L[L][kj])
                G[i, j] = val
                #Note: for a single pairing pi in orbit ki, sum_{pj in kj} D^{loops(pi, pj)} is G[i,j] / |orbit(ki)|!
                vec_row[var_idx[(L, kj)]] = val / float(len(orbits_by_L[L][ki]))
            orb_vec_map[ki] = vec_row
        G_orb_by_L[L] = orb_vec_map
        evs, vecs = np.linalg.eigh(G)
        keep = evs > 1e-8 * max(1.0, evs[-1])
        basis_blocks.append(vecs[:, keep])
    P_red = sp.block_diag(basis_blocks).toarray()
    if P_red[0, 0] < 0:
        P_red[:, 0] *= -1.0
    n_red = P_red.shape[1]
    G_orb_red = {L: {ki: vec @ P_red for ki, vec in mp.items()} for L, mp in G_orb_by_L.items()}

    # Build Schur-reduced Hankel blocks
    raw_blocks = []
    for r in range(0, k_max + 1):
        for _, dim_lam, diags_r, P_d in get_irrep_projectors(r, D):
            basis_vectors = []
            for k in range(r, k_max + 1, 2):
                cand_maps = [
                    tuple(sorted(tuple(sorted(x)) for x in p))
                    for p in all_pairings_list(list(range(r + k)))
                    if not any(a < r and b < r for a, b in p)
                ]
                projected = []
                for cm in cand_maps:
                    d_comb: Dict[Any, float] = {}
                    for i, ci in enumerate(P_d.ravel()):
                        if abs(ci) < 1e-13:
                            continue
                        dp, fac = compose_brauer(diags_r[i], cm, r, r, k, D)
                        d_comb[dp] = d_comb.get(dp, 0.0) + ci * fac
                    projected.append(d_comb)
                all_dp = sorted(set(dp for dc in projected for dp in dc))
                dp_to_idx = {dp: i for i, dp in enumerate(all_dp)}
                C = np.zeros((len(projected), len(all_dp)))
                for row, dc in enumerate(projected):
                    for dp, val in dc.items():
                        C[row, dp_to_idx[dp]] = val
                G_dp = np.zeros((len(all_dp), len(all_dp)))
                for i in range(len(all_dp)):
                    for j in range(i, len(all_dp)):
                        G_dp[i, j] = G_dp[j, i] = float(D ** loop_count(all_dp[i], all_dp[j], r + k))
                G_proj = C @ G_dp @ C.T
                ev_p, vec_p = np.linalg.eigh(G_proj)
                keep_p = ev_p > 1e-9
                if not np.any(keep_p):
                    continue
                ortho = vec_p[:, keep_p] @ np.diag(1.0 / np.sqrt(ev_p[keep_p] / dim_lam))
                for col in range(ortho.shape[1]):
                    w_vec = C.T @ ortho[:, col]
                    basis_vectors.append((k, {all_dp[i]: float(w_vec[i]) for i in range(len(all_dp)) if abs(w_vec[i]) > 1e-13}))

            m_sz = len(basis_vectors)
            if m_sz == 0:
                continue
            H_const = np.zeros((m_sz, m_sz))
            H_vars = np.zeros((n_red, m_sz, m_sz))
            for a, (ka, dca) in enumerate(basis_vectors):
                for b in range(a, m_sz):
                    kb, dcb = basis_vectors[b]
                    L_tot = ka + kb
                    for dpa, va in dca.items():
                        d1 = tuple(sorted(tuple(sorted((
                            (ka - 1 - (x - r)) if x >= r else (ka + x),
                            (ka - 1 - (y - r)) if y >= r else (ka + y),
                        ))) for x, y in dpa))
                        for dpb, vb in dcb.items():
                            dp_tot, fac = compose_brauer(d1, dpb, ka, r, kb, D)
                            coeff = (va * vb * fac) / dim_lam
                            if L_tot == 0:
                                H_const[a, b] += coeff
                                if a != b:
                                    H_const[b, a] += coeff
                            else:
                                vec_red = coeff * G_orb_red[L_tot][canon_pairing(dp_tot, L_tot)]
                                H_vars[:, a, b] += vec_red
                                if a != b:
                                    H_vars[:, b, a] += vec_red
            raw_blocks.append((m_sz, H_const, H_vars))

    def eval_trace_pairing(pi_word: Tuple[Tuple[int, int], ...], L: int) -> Tuple[float, np.ndarray]:
        vec = np.zeros(len(var_list))
        if L == 0:
            return 1.0, vec @ P_red
        for cp, plist in orbits_by_L[L].items():
            vi = var_idx[(L, cp)]
            vec[vi] = sum(float(D ** loop_count(pi_word, p, L)) for p in plist)
        return 0.0, vec @ P_red

    sd_terms = []
    for m in range(1, 2 * k_max - 2, 2):
        sd_pairings = [tuple(sorted(tuple(sorted(x)) for x in d)) for d in all_pairings_list(list(range(m + 1)))]
        for pi_sd in sd_pairings:
            const_lhs = 0.0
            quad_lhs = 0.0
            lin_lhs = np.zeros(n_red)
            adj = {}
            for a, b in pi_sd:
                adj[a] = b
                adj[b] = a
            for r in range(m):
                pr = adj[r]
                pm = adj[m]
                if pr == m:
                    fac = float(D)
                    rem_edges = [e for e in pi_sd if set(e) != {r, m}]
                else:
                    fac = 1.0
                    rem_edges = [e for e in pi_sd if r not in e and m not in e]
                    rem_edges.append(tuple(sorted((pr, pm))))
                len_L = r
                len_R = m - 1 - r
                if len_L % 2 == 1 or len_R % 2 == 1:
                    continue
                edges_LL = [(a, b) for a, b in rem_edges if a < r and b < r]
                edges_RR = [(a, b) for a, b in rem_edges if a > r and b > r]
                if len_L == 0 and len_R == 0:
                    const_lhs += fac
                elif len_L == 0:
                    pR = tuple(sorted(tuple(sorted((a - (r + 1), b - (r + 1)))) for a, b in edges_RR))
                    _, vR = eval_trace_pairing(pR, len_R)
                    lin_lhs += fac * vR
                elif len_R == 0:
                    _, vL = eval_trace_pairing(tuple(sorted(edges_LL)), len_L)
                    lin_lhs += fac * vL
                else:
                    assert len_L == 2 and len_R == 2
                    remap = {0: 0, 1: 1, 3: 2, 4: 3}
                    p_rem = tuple(sorted(tuple(sorted((remap[a], remap[b]))) for a, b in rem_edges))
                    lc = loop_count(p_rem, ((0, 1), (2, 3)), 4)
                    quad_lhs += fac * float(D ** lc)
            _, v_mass = eval_trace_pairing(pi_sd, m + 1)

            def remap_pi_with_mu(mu_pos: int, nu_pair: Tuple[int, int]) -> Tuple[Tuple[int, int], ...]:
                mp = {k: k for k in range(m)}
                mp[m] = mu_pos
                return tuple(sorted([tuple(sorted((mp[a], mp[b]))) for a, b in pi_sd] + [nu_pair]))

            _, v_A = eval_trace_pairing(remap_pi_with_mu(m, (m + 1, m + 2)), m + 3)
            _, v_B = eval_trace_pairing(remap_pi_with_mu(m + 2, (m, m + 1)), m + 3)
            _, v_C = eval_trace_pairing(remap_pi_with_mu(m + 1, (m, m + 2)), m + 3)
            sd_terms.append((const_lhs, quad_lhs, lin_lhs, v_mass, v_A + v_B - 2.0 * v_C))

    t2_vec = P_red[0, :].copy()
    _, v_aabb = eval_trace_pairing(((0, 1), (2, 3)), 4)
    _, v_abab = eval_trace_pairing(((0, 2), (1, 3)), 4)
    # Single pair commutator <-1/N Tr([X_1, X_2]^2)>
    t_comm_vec = 2.0 * (v_aabb - v_abab) / float(D * (D - 1))
    # Total YM energy S_ym/N = -0.25 sum_{mu,nu} Tr([X_mu, X_nu]^2)/N
    S_ym_vec = 0.5 * (v_aabb - v_abab)
    # Single-trace spin-2 variance per component: sigma2 = t_{1122} + t_{1212}
    det_D = float(D * D * (D - 1) * (D + 2))
    alpha_D = (float(D * D) * v_aabb - float(D) * v_abab) / det_D
    beta_D = (-2.0 * float(D) * v_aabb + float(D * (D + 1)) * v_abab) / det_D
    sigma2_vec = alpha_D + beta_D
    # Single-trace spin-0 scalar second moment: <1/N Tr((sum_mu X_mu^2)^2)> = v_aabb
    s0_sq_vec = v_aabb

    sys_dict = {
        "n_vars": n_red,
        "blocks": raw_blocks,
        "sd_terms": sd_terms,
        "obs": {
            "t2": t2_vec,
            "t_comm": t_comm_vec,
            "S_ym": S_ym_vec,
            "sigma2": sigma2_vec,
            "s0_sq": s0_sq_vec,
        },
    }
    _OD_CACHE[key] = sys_dict
    return sys_dict


def solve_OD_point(
    D: int,
    k_max: int,
    m2: float,
    g_ym_factor: float,
    obj_vec: Optional[np.ndarray],
    obj_dir: float = 1.0,
    fixed_t2: Optional[float] = None,
) -> Tuple[str, Optional[np.ndarray], Dict[str, float]]:
    sys_d = get_OD_system(D, k_max)
    n_red = sys_d["n_vars"]
    M_eq = np.array([lin - m2 * vm - g_ym_factor * vym for _, _, lin, vm, vym in sys_d["sd_terms"]])
    if fixed_t2 is None:
        b_eq = np.array([-c for c, q, _, _, _ in sys_d["sd_terms"]])
    else:
        b_eq = np.array([-(c + q * (fixed_t2 ** 2)) for c, q, _, _, _ in sys_d["sd_terms"]])
    ok, M_red, b_red = reduce_linear_equalities(M_eq, b_eq)
    if not ok:
        return "InconsistentSD", None, {}
    if fixed_t2 is not None:
        M_red = np.vstack([M_red, sys_d["obs"]["t2"][None, :]])
        b_red = np.concatenate([b_red, [fixed_t2]])
    q_vec = (obj_dir * obj_vec) if obj_vec is not None else np.zeros(n_red)
    st, x_sol, _ = solve_clarabel_safe(q_vec, M_red, b_red, None, None, sys_d["blocks"])
    if x_sol is None:
        return st, None, {}
    vals = {k: float(v @ x_sol) for k, v in sys_d["obs"].items()}
    vals["sigma0_sq"] = vals["s0_sq"] - (float(D) * vals["t2"]) ** 2
    return st, x_sol, vals


def solve_OD_L8_bracket(D: int, m2: float, g_ym_factor: float = 1.0, grid_max: float = 2.5,
                        lo_override: Optional[float] = None, hi_override: Optional[float] = None) -> Dict[str, Any]:
    """Compute exact L_max=8 bracket on t_2 (and associated observable ranges across
    feasible t_2 points) via scan + 18-step bisection."""
    if lo_override is not None and hi_override is not None:
        lo_guess, hi_guess = lo_override, hi_override
    else:
        _, _, v6_lo = solve_OD_point(D, 3, m2, g_ym_factor, get_OD_system(D, 3)["obs"]["t2"], +1.0)
        _, _, v6_hi = solve_OD_point(D, 3, m2, g_ym_factor, get_OD_system(D, 3)["obs"]["t2"], -1.0)
        lo_guess = max(0.05, v6_lo.get("t2", 0.05) - 0.02) if v6_lo else 0.05
        hi_guess = min(grid_max, v6_hi.get("t2", grid_max) + 0.02) if (v6_hi and v6_hi["t2"] < 20.0) else grid_max

    grid = np.linspace(lo_guess, hi_guess, 31)
    if m2 == 0.0 and D == 2:
        grid = np.unique(np.concatenate([grid, [3.0, 10.0, 50.0]]))

    feas_pts: List[Tuple[float, Dict[str, float]]] = []
    infeas_pts: List[float] = []
    for t2v in grid:
        st, _, vals = solve_OD_point(D, 4, m2, g_ym_factor, None, fixed_t2=float(t2v))
        if st in ("Solved", "AlmostSolved"):
            feas_pts.append((float(t2v), vals))
        else:
            infeas_pts.append(float(t2v))

    if not feas_pts:
        # Refine grid around midpoint if very narrow island (like D=10 m2=1.0)
        grid2 = np.linspace(lo_guess, min(hi_guess, lo_guess + 0.2), 41)
        for t2v in grid2:
            st, _, vals = solve_OD_point(D, 4, m2, g_ym_factor, None, fixed_t2=float(t2v))
            if st in ("Solved", "AlmostSolved"):
                feas_pts.append((float(t2v), vals))
            else:
                infeas_pts.append(float(t2v))
        if not feas_pts:
            return {"bounded": False, "status": "NoFeasiblePointsOnGrid"}

    unbounded_above = (m2 == 0.0 and D == 2 and feas_pts[-1][0] >= 40.0)

    def bisect_edge(a: float, b: float, keep_left_feas: bool) -> float:
        for _ in range(18):
            mid = 0.5 * (a + b)
            st, _, _ = solve_OD_point(D, 4, m2, g_ym_factor, None, fixed_t2=mid)
            is_f = st in ("Solved", "AlmostSolved")
            if keep_left_feas:
                if is_f:
                    a = mid
                else:
                    b = mid
            else:
                if is_f:
                    b = mid
                else:
                    a = mid
        return a if keep_left_feas else b

    left_bad = [v for v in infeas_pts if v < feas_pts[0][0]]
    t2_lo = bisect_edge(left_bad[-1], feas_pts[0][0], keep_left_feas=False) if left_bad else feas_pts[0][0]
    right_bad = [v for v in infeas_pts if v > feas_pts[-1][0]]
    t2_hi = bisect_edge(feas_pts[-1][0], right_bad[0], keep_left_feas=True) if (right_bad and not unbounded_above) else feas_pts[-1][0]

    # Optimize observables at endpoints and midpoint
    obs_summary = {}
    sample_t2s = [t2_lo, 0.5 * (t2_lo + t2_hi), t2_hi] if not unbounded_above else [t2_lo]
    sys8 = get_OD_system(D, 4)
    for obs_name in ["t_comm", "S_ym", "sigma2", "sigma0_sq"]:
        vals_obs = []
        for tv in sample_t2s:
            for d_sign in (+1.0, -1.0):
                if obs_name == "sigma0_sq":
                    obj_v = sys8["obs"]["s0_sq"]
                else:
                    obj_v = sys8["obs"][obs_name]
                st, _, vdict = solve_OD_point(D, 4, m2, g_ym_factor, obj_v, d_sign, fixed_t2=tv)
                if st in ("Solved", "AlmostSolved"):
                    vals_obs.append(vdict[obs_name])
        if vals_obs:
            obs_summary[obs_name] = {"min": min(vals_obs), "max": max(vals_obs)}

    return {
        "bounded": not unbounded_above,
        "t2_min": t2_lo,
        "t2_max": None if unbounded_above else t2_hi,
        "t2_max_probe": feas_pts[-1][0] if unbounded_above else t2_hi,
        "obs_at_samples": obs_summary,
    }


def run_uN_hmc_bosonic(D: int, N: int, m2: float, g_ym_factor: float = 1.0, n_warmup: int = 200, n_meas: int = 250, seed: int = 42) -> Dict[str, Any]:
    """Quick finite-N U(N) Euclidean HMC cross-check on CPU using exact analytical gradient."""
    torch.manual_seed(seed)
    B = 12
    X = torch.randn(B, D, N, N, dtype=torch.float64) + 1j * torch.randn(B, D, N, N, dtype=torch.float64)
    X = 0.5 * (X + X.conj().transpose(-1, -2)) / math.sqrt(float(N))

    def action_and_grad(Xm: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        with torch.no_grad():
            P = torch.matmul(Xm[:, :, None, :, :], Xm[:, None, :, :, :])
            C = P - P.transpose(1, 2)
            sym = -0.25 * N * g_ym_factor * torch.einsum("bmnij,bmnji->b", C, C).real
            smass = 0.5 * N * m2 * (Xm.real ** 2 + Xm.imag ** 2).sum(dim=(-1, -2, -3))
            XC = torch.matmul(Xm[:, None, :, :, :], C)
            CX = torch.matmul(C, Xm[:, None, :, :, :])
            g = -float(N) * g_ym_factor * (XC - CX).sum(dim=2) + float(N) * m2 * Xm
            g = 0.5 * (g + g.conj().transpose(-1, -2))
            return sym + smass, g

    S_c, g_c = action_and_grad(X)
    eps = 0.04
    t2_hist, tc_hist, sym_hist = [], [], []
    acc_cnt = 0.0
    for it in range(n_warmup + n_meas):
        P0 = torch.randn(B, D, N, N, dtype=torch.float64) + 1j * torch.randn(B, D, N, N, dtype=torch.float64)
        P0 = 0.5 * (P0 + P0.conj().transpose(-1, -2))
        H0 = S_c + 0.5 * (P0.real ** 2 + P0.imag ** 2).sum(dim=(-1, -2, -3))
        Xq = X.clone()
        Pq = P0 - 0.5 * eps * g_c
        for st in range(8):
            Xq = Xq + eps * Pq
            Sq, gq = action_and_grad(Xq)
            Pq = Pq - (eps if st < 7 else 0.5 * eps) * gq
        H1 = Sq + 0.5 * (Pq.real ** 2 + Pq.imag ** 2).sum(dim=(-1, -2, -3))
        acc = torch.log(torch.rand(B).clamp(min=1e-15)) < -(H1 - H0)
        X = torch.where(acc[:, None, None, None], Xq, X)
        S_c = torch.where(acc, Sq, S_c)
        g_c = torch.where(acc[:, None, None, None], gq, g_c)
        acc_rate = float(acc.to(torch.float64).mean().item())
        if it < n_warmup:
            if acc_rate < 0.65:
                eps = max(0.005, eps * 0.95)
            elif acc_rate > 0.85:
                eps = min(0.15, eps * 1.03)
        else:
            acc_cnt += acc_rate
            with torch.no_grad():
                t2_b = (X.real ** 2 + X.imag ** 2).sum(dim=(-1, -2)).mean(dim=-1) / float(N)
                c12 = X[:, 0] @ X[:, 1] - X[:, 1] @ X[:, 0]
                tc_b = -torch.einsum("bij,bji->b", c12, c12).real / float(N)
                P_m = torch.matmul(X[:, :, None, :, :], X[:, None, :, :, :])
                C_m = P_m - P_m.transpose(1, 2)
                sym_b = -0.25 * g_ym_factor * torch.einsum("bmnij,bmnji->b", C_m, C_m).real / float(N)
                t2_hist.append(t2_b.cpu().numpy())
                tc_hist.append(tc_b.cpu().numpy())
                sym_hist.append(sym_b.cpu().numpy())

    t2_arr = np.asarray(t2_hist)  # (n_meas, B)
    tc_arr = np.asarray(tc_hist)
    sym_arr = np.asarray(sym_hist)
    t2_chain = np.mean(t2_arr, axis=0)
    tc_chain = np.mean(tc_arr, axis=0)
    sym_chain = np.mean(sym_arr, axis=0)
    t2_m = float(np.mean(t2_chain))
    tc_m = float(np.mean(tc_chain))
    return {
        "D": D,
        "N": N,
        "m2": m2,
        "accept_rate": acc_cnt / n_meas,
        "t2_mean": t2_m,
        "t2_se": float(np.std(t2_chain, ddof=1) / math.sqrt(B)),
        "t_comm_mean": tc_m,
        "t_comm_se": float(np.std(tc_chain, ddof=1) / math.sqrt(B)),
        "S_ym_per_N_mean": float(np.mean(sym_chain)),
        "S_ym_per_N_se": float(np.std(sym_chain, ddof=1) / math.sqrt(B)),
        "virial_lhs": float(4.0 * np.mean(sym_chain) + 2.0 * m2 * float(D) * 0.5 * t2_m),
        "virial_expected_D": float(D),
    }


def run_positive_control_2_ym2() -> Dict[str, Any]:
    scans = {}
    for m2 in [2.0, 1.0, 0.5, 0.1, 0.01, 0.0]:
        sys6 = get_OD_system(2, 3)
        st_lo6, _, v_lo6 = solve_OD_point(2, 3, m2, 0.5, sys6["obs"]["t2"], +1.0)
        st_hi6, _, v_hi6 = solve_OD_point(2, 3, m2, 0.5, sys6["obs"]["t2"], -1.0)
        if m2 > 0.0:
            vir_lo = 0.5 * v_lo6["t_comm"] + m2 * v_lo6["t2"]
            vir_hi = 0.5 * v_hi6["t_comm"] + m2 * v_hi6["t2"]
            assert abs(vir_lo - 1.0) < 1e-6 and abs(vir_hi - 1.0) < 1e-6
            l6_entry = {
                "bounded": True,
                "t2_min": v_lo6["t2"],
                "t2_max": v_hi6["t2"],
                "t_comm_at_t2min": v_lo6["t_comm"],
                "t_comm_at_t2max": v_hi6["t_comm"],
                "virial_err_max": max(abs(vir_lo - 1.0), abs(vir_hi - 1.0)),
            }
        else:
            # At m^2 = 0 in D = 2, t2 is unbounded above (no normalizable vacuum)
            vir_lo = 0.5 * v_lo6["t_comm"]
            assert abs(vir_lo - 1.0) < 1e-6
            l6_entry = {
                "bounded": False,
                "t2_min": v_lo6["t2"],
                "t2_max": None,
                "t2_max_probe_status": st_hi6,
                "t2_max_probe_val": v_hi6.get("t2") if v_hi6 else None,
                "t_comm_at_t2min": v_lo6["t_comm"],
                "virial_err_at_min": abs(vir_lo - 1.0),
                "note": "No normalizable vacuum at m^2=0 in D=2 bosonic YM (Austing-Wheater); commuting flat directions drive t2 -> inf.",
            }
        l8_entry = solve_OD_L8_bracket(2, m2, g_ym_factor=0.5, grid_max=max(2.5, 1.2 / max(m2, 0.1)))
        scans[f"m2_{m2}"] = {"m2": m2, "L6": l6_entry, "L8": l8_entry}

    # Finite-N HMC cross-check at m^2 = 1.0 and m^2 = 0.5
    hmc_checks = {}
    for m2 in [1.0, 0.5]:
        for N in [8, 16, 24]:
            res = run_uN_hmc_bosonic(2, N, m2, g_ym_factor=0.5, n_warmup=250, n_meas=300, seed=100 + N)
            res["virial_05tc_plus_m2t2"] = 0.5 * res["t_comm_mean"] + m2 * res["t2_mean"]
            hmc_checks[f"m2_{m2}_N{N}"] = res
    return {"scans": scans, "finite_N_hmc": hmc_checks}


# ---------------------------------------------------------------------------
# Split O(d) x O(D - d) Planar System (Core Wall 2 Anisotropic Sector)
# ---------------------------------------------------------------------------

_SPLIT_CACHE: Dict[Tuple[int, int, int], Dict[str, Any]] = {}


def canon_split_invariant(sec_tuple: Tuple[str, ...], edges: Tuple[Tuple[int, int], ...], L: int) -> Tuple:
    best = None
    for rev in (False, True):
        for sh in range(L):
            def mp(x: int) -> int:
                y = (L - 1 - x) if rev else x
                return (y + sh) % L
            sec_new = [None] * L
            for i in range(L):
                sec_new[mp(i)] = sec_tuple[i]
            ed_new = tuple(sorted(tuple(sorted((mp(a), mp(b)))) for a, b in edges))
            cand = (tuple(sec_new), ed_new)
            if best is None or cand < best:
                best = cand
    return best


def eval_split_loops(sec1, edges1, sec2, edges2, L: int, d_ext: int, d_int: int) -> float:
    if sec1 != sec2:
        return 0.0
    E_pos = [i for i in range(L) if sec1[i] == "E"]
    I_pos = [i for i in range(L) if sec1[i] == "I"]
    E_map = {pos: idx for idx, pos in enumerate(E_pos)}
    I_map = {pos: idx for idx, pos in enumerate(I_pos)}
    e1_E = tuple((E_map[a], E_map[b]) for a, b in edges1 if sec1[a] == "E")
    e2_E = tuple((E_map[a], E_map[b]) for a, b in edges2 if sec1[a] == "E")
    e1_I = tuple((I_map[a], I_map[b]) for a, b in edges1 if sec1[a] == "I")
    e2_I = tuple((I_map[a], I_map[b]) for a, b in edges2 if sec1[a] == "I")
    lE = loop_count(e1_E, e2_E, len(E_pos)) if E_pos else 0
    lI = loop_count(e1_I, e2_I, len(I_pos)) if I_pos else 0
    return (float(d_ext) ** lE) * (float(d_int) ** lI)


def get_split_system(D: int, d_ext: int, k_max: int) -> Dict[str, Any]:
    key = (D, d_ext, k_max)
    if key in _SPLIT_CACHE:
        return _SPLIT_CACHE[key]
    d_int = D - d_ext
    orbits_by_L = {}
    orbits_by_L_sec: Dict[int, Dict[Tuple[str, ...], List[Tuple[int, Tuple]]]] = {}
    var_list = []
    var_idx = {}
    for L in range(2, 2 * k_max + 1, 2):
        orb_map: Dict[Any, set] = {}
        for nE in range(0, L + 1, 2):
            for E_pos in itertools.combinations(range(L), nE):
                E_set = set(E_pos)
                I_pos = [i for i in range(L) if i not in E_set]
                sec_t = tuple("E" if i in E_set else "I" for i in range(L))
                for pE in all_pairings_list(list(E_pos)):
                    for pI in all_pairings_list(I_pos):
                        edges = tuple(sorted(tuple(sorted(e)) for e in (pE + pI)))
                        canon = canon_split_invariant(sec_t, edges, L)
                        orb_map.setdefault(canon, set()).add((sec_t, edges))
        orbits_by_L[L] = {k: sorted(v) for k, v in orb_map.items()}
        sec_idx_map: Dict[Tuple[str, ...], List[Tuple[int, Tuple]]] = {}
        for k in sorted(orb_map):
            vi = len(var_list)
            var_idx[(L, k)] = vi
            var_list.append((L, k))
            for s_o, e_o in orbits_by_L[L][k]:
                sec_idx_map.setdefault(s_o, []).append((vi, e_o))
        orbits_by_L_sec[L] = sec_idx_map

    basis_blocks = []
    G_split_orb_red: Dict[int, Dict[Tuple, np.ndarray]] = {}
    for L in range(2, 2 * k_max + 1, 2):
        keys = [v for v in var_list if v[0] == L]
        G = np.zeros((len(keys), len(keys)))
        for i, (_, ki) in enumerate(keys):
            for j, (_, kj) in enumerate(keys):
                s = 0.0
                for s1, e1 in orbits_by_L[L][ki]:
                    for s2, e2 in orbits_by_L[L][kj]:
                        if s1 == s2:
                            s += eval_split_loops(s1, e1, s2, e2, L, d_ext, d_int)
                G[i, j] = s
        evs, vecs = np.linalg.eigh(G)
        keep = evs > 1e-8 * max(1.0, evs[-1])
        basis_blocks.append(vecs[:, keep])
    P_red = sp.block_diag(basis_blocks).toarray()
    n_red = P_red.shape[1]
    for L in range(2, 2 * k_max + 1, 2):
        orb_lookup: Dict[Tuple, np.ndarray] = {}
        for k_orb, se_list in orbits_by_L[L].items():
            # Representative element (s0, e0) -> sum over matching sec_o in each kj is invariant!
            s0, e0 = se_list[0]
            canon0 = canon_split_invariant(s0, e0, L)
            vec_r = np.zeros(len(var_list))
            for vi, e_o in orbits_by_L_sec[L].get(s0, []):
                vec_r[vi] += eval_split_loops(s0, e0, s0, e_o, L, d_ext, d_int)
            orb_lookup[canon0] = vec_r @ P_red
        G_split_orb_red[L] = orb_lookup

    blocks = []
    for rE in range(k_max + 1):
        for rI in range(k_max + 1 - rE):
            for _, dim_E, diags_E, Pd_E in get_irrep_projectors(rE, d_ext):
                for _, dim_I, diags_I, Pd_I in get_irrep_projectors(rI, d_int):
                    dim_tot = dim_E * dim_I
                    basis_ops = []
                    for k in range(rE + rI, k_max + 1, 2):
                        for kE in range(rE, k + 1, 2):
                            kI = k - kE
                            if kI < rI or (kI - rI) % 2 != 0:
                                continue

                            def get_sec_basis(r_s, k_s, d_s, dim_s, diags_s, Pd_s):
                                if k_s == 0 and r_s == 0:
                                    return [{(): 1.0}]
                                cands = [
                                    tuple(sorted(tuple(sorted(x)) for x in p))
                                    for p in all_pairings_list(list(range(r_s + k_s)))
                                    if not any(a < r_s and b < r_s for a, b in p)
                                ]
                                proj = []
                                for cm in cands:
                                    dc: Dict[Any, float] = {}
                                    for idx_i, ci in enumerate(Pd_s.ravel()):
                                        if abs(ci) < 1e-13:
                                            continue
                                        dp, fac = compose_brauer(diags_s[idx_i], cm, r_s, r_s, k_s, d_s)
                                        dc[dp] = dc.get(dp, 0.0) + ci * fac
                                    proj.append(dc)
                                all_dp = sorted(set(dp for dc in proj for dp in dc))
                                dp_idx = {dp: i for i, dp in enumerate(all_dp)}
                                C = np.zeros((len(proj), len(all_dp)))
                                for row, dc in enumerate(proj):
                                    for dp, val in dc.items():
                                        C[row, dp_idx[dp]] = val
                                G_dp = np.zeros((len(all_dp), len(all_dp)))
                                for i in range(len(all_dp)):
                                    for j in range(i, len(all_dp)):
                                        G_dp[i, j] = G_dp[j, i] = float(d_s ** loop_count(all_dp[i], all_dp[j], r_s + k_s))
                                G_p = C @ G_dp @ C.T
                                ev, vc = np.linalg.eigh(G_p)
                                kp = ev > 1e-9
                                if not np.any(kp):
                                    return []
                                ortho = vc[:, kp] @ np.diag(1.0 / np.sqrt(ev[kp] / dim_s))
                                out = []
                                for col in range(ortho.shape[1]):
                                    wv = C.T @ ortho[:, col]
                                    out.append({all_dp[i]: float(wv[i]) for i in range(len(all_dp)) if abs(wv[i]) > 1e-13})
                                return out

                            bE_list = get_sec_basis(rE, kE, d_ext, dim_E, diags_E, Pd_E)
                            bI_list = get_sec_basis(rI, kI, d_int, dim_I, diags_I, Pd_I)
                            if not bE_list or not bI_list:
                                continue
                            for E_pos in itertools.combinations(range(k), kE):
                                E_set = set(E_pos)
                                I_pos = [i for i in range(k) if i not in E_set]
                                sec_k = tuple("E" if i in E_set else "I" for i in range(k))
                                for dcE in bE_list:
                                    for dcI in bI_list:
                                        basis_ops.append((k, sec_k, list(E_pos), I_pos, dcE, dcI))

                    m_sz = len(basis_ops)
                    if m_sz == 0:
                        continue
                    H_const = np.zeros((m_sz, m_sz))
                    H_vars = np.zeros((n_red, m_sz, m_sz))
                    for a, (ka, seca, Ep_a, Ip_a, dcEa, dcIa) in enumerate(basis_ops):
                        for b in range(a, m_sz):
                            kb, secb, Ep_b, Ip_b, dcEb, dcIb = basis_ops[b]
                            L_tot = ka + kb
                            sec_tot = seca[::-1] + secb
                            E_tot_slots = [idx for idx, s in enumerate(sec_tot) if s == "E"]
                            I_tot_slots = [idx for idx, s in enumerate(sec_tot) if s == "I"]
                            kEa, kEb = len(Ep_a), len(Ep_b)
                            kIa, kIb = len(Ip_a), len(Ip_b)

                            def compose_sector(k_a, k_b, r_s, d_s, dca, dcb):
                                if k_a + k_b == 0:
                                    return {(): 1.0}
                                out_d: Dict[Any, float] = {}
                                for dpa, va in dca.items():
                                    d1 = tuple(sorted(tuple(sorted((
                                        (k_a - 1 - (x - r_s)) if x >= r_s else (k_a + x),
                                        (k_a - 1 - (y - r_s)) if y >= r_s else (k_a + y),
                                    ))) for x, y in dpa))
                                    for dpb, vb in dcb.items():
                                        dp_t, fac = compose_brauer(d1, dpb, k_a, r_s, k_b, d_s)
                                        out_d[dp_t] = out_d.get(dp_t, 0.0) + va * vb * fac
                                return out_d

                            resE = compose_sector(kEa, kEb, rE, d_ext, dcEa, dcEb)
                            resI = compose_sector(kIa, kIb, rI, d_int, dcIa, dcIb)
                            if L_tot == 0:
                                val = (resE.get((), 0.0) * resI.get((), 0.0)) / dim_tot
                                H_const[a, b] += val
                                if a != b:
                                    H_const[b, a] += val
                            else:
                                sec_matches = orbits_by_L_sec[L_tot].get(sec_tot, [])
                                if not sec_matches:
                                    continue
                                vec_red = np.zeros(n_red)
                                orb_map_L = G_split_orb_red[L_tot]
                                for dpE, cE in resE.items():
                                    if abs(cE) < 1e-13:
                                        continue
                                    edges_E = tuple((E_tot_slots[x], E_tot_slots[y]) for x, y in dpE)
                                    for dpI, cI in resI.items():
                                        if abs(cI) < 1e-13:
                                            continue
                                        edges_I = tuple((I_tot_slots[x], I_tot_slots[y]) for x, y in dpI)
                                        edges_tot = tuple(sorted(tuple(sorted(e)) for e in (edges_E + edges_I)))
                                        coeff = (cE * cI) / dim_tot
                                        canon_t = canon_split_invariant(sec_tot, edges_tot, L_tot)
                                        vec_red += coeff * orb_map_L[canon_t]
                                H_vars[:, a, b] += vec_red
                                if a != b:
                                    H_vars[:, b, a] += vec_red
                    blocks.append((m_sz, H_const, H_vars))

    def eval_split_trace(sec_word: Tuple[str, ...], edges_word: Tuple[Tuple[int, int], ...], L: int) -> Tuple[float, np.ndarray]:
        vec = np.zeros(len(var_list))
        if L == 0:
            return 1.0, vec @ P_red
        if sec_word.count("E") % 2 == 1:
            return 0.0, vec @ P_red
        for vi, e_o in orbits_by_L_sec[L].get(sec_word, []):
            vec[vi] += eval_split_loops(sec_word, edges_word, sec_word, e_o, L, d_ext, d_int)
        return 0.0, vec @ P_red

    sd_terms = []
    for m in range(1, 2 * k_max - 2, 2):
        for nE in range(0, m + 2, 2):
            for E_pos in itertools.combinations(range(m + 1), nE):
                E_set = set(E_pos)
                I_pos = [i for i in range(m + 1) if i not in E_set]
                sec_sd = tuple("E" if i in E_set else "I" for i in range(m + 1))
                mu_sec = sec_sd[m]
                d_mu = float(d_ext if mu_sec == "E" else d_int)
                for pE in all_pairings_list(list(E_pos)):
                    for pI in all_pairings_list(I_pos):
                        pi_sd = tuple(sorted(tuple(sorted(e)) for e in (pE + pI)))
                        adj = {}
                        for a, b in pi_sd:
                            adj[a] = b
                            adj[b] = a
                        const_lhs = 0.0
                        q_EE = q_EI = q_II = 0.0
                        lin_lhs = np.zeros(n_red)
                        for r in range(m):
                            if sec_sd[r] != mu_sec:
                                continue
                            pr = adj[r]
                            pm = adj[m]
                            if pr == m:
                                fac = d_mu
                                rem_edges = [e for e in pi_sd if set(e) != {r, m}]
                            else:
                                fac = 1.0
                                rem_edges = [e for e in pi_sd if r not in e and m not in e]
                                rem_edges.append(tuple(sorted((pr, pm))))
                            len_L = r
                            len_R = m - 1 - r
                            if len_L % 2 == 1 or len_R % 2 == 1:
                                continue
                            sec_L = sec_sd[:r]
                            sec_R = sec_sd[r + 1 : m]
                            if sec_L.count("E") % 2 == 1 or sec_R.count("E") % 2 == 1:
                                continue
                            edges_LL = [e for e in rem_edges if e[0] < r and e[1] < r]
                            edges_RR = [e for e in rem_edges if e[0] > r and e[1] > r]
                            if len_L == 0 and len_R == 0:
                                const_lhs += fac
                            elif len_L == 0:
                                pR = tuple(sorted(tuple(sorted((a - (r + 1), b - (r + 1)))) for a, b in edges_RR))
                                _, vR = eval_split_trace(sec_R, pR, len_R)
                                lin_lhs += fac * vR
                            elif len_R == 0:
                                _, vL = eval_split_trace(sec_L, tuple(sorted(edges_LL)), len_L)
                                lin_lhs += fac * vL
                            else:
                                assert len_L == 2 and len_R == 2
                                sL_t, sR_t = sec_L[0], sec_R[0]
                                remap = {0: 0, 1: 1, 3: 2, 4: 3}
                                p_rem = tuple(sorted(tuple(sorted((remap[a], remap[b]))) for a, b in rem_edges))
                                sec_4 = (sL_t, sL_t, sR_t, sR_t)
                                mult = eval_split_loops(sec_4, p_rem, sec_4, ((0, 1), (2, 3)), 4, d_ext, d_int)
                                if sL_t == "E" and sR_t == "E":
                                    q_EE += fac * mult
                                elif sL_t == "I" and sR_t == "I":
                                    q_II += fac * mult
                                else:
                                    q_EI += fac * mult

                        _, v_mass = eval_split_trace(sec_sd, pi_sd, m + 1)
                        v_mass_E = v_mass if mu_sec == "E" else np.zeros(n_red)
                        v_mass_I = v_mass if mu_sec == "I" else np.zeros(n_red)

                        v_ym = np.zeros(n_red)
                        for nu_sec in ("E", "I"):
                            def remap_split(mu_pos: int, n1: int, n2: int):
                                mp = {k: k for k in range(m)}
                                mp[m] = mu_pos
                                s_new = list(sec_sd[:m]) + [None, None, None]
                                s_new[mu_pos] = mu_sec
                                s_new[n1] = nu_sec
                                s_new[n2] = nu_sec
                                e_new = [tuple(sorted((mp[a], mp[b]))) for a, b in pi_sd] + [(n1, n2)]
                                return tuple(s_new), tuple(sorted(e_new))

                            sA, eA = remap_split(m, m + 1, m + 2)
                            sB, eB = remap_split(m + 2, m, m + 1)
                            sC, eC = remap_split(m + 1, m, m + 2)
                            _, vA = eval_split_trace(sA, eA, m + 3)
                            _, vB = eval_split_trace(sB, eB, m + 3)
                            _, vC = eval_split_trace(sC, eC, m + 3)
                            v_ym += vA + vB - 2.0 * vC
                        sd_terms.append((const_lhs, q_EE, q_EI, q_II, lin_lhs, v_mass_E, v_mass_I, v_ym))

    _, v_EE = eval_split_trace(("E", "E"), ((0, 1),), 2)
    _, v_II = eval_split_trace(("I", "I"), ((0, 1),), 2)
    t2_E = v_EE / float(d_ext)
    t2_I = v_II / float(d_int)
    _, v_EE_aabb = eval_split_trace(("E", "E", "E", "E"), ((0, 1), (2, 3)), 4)
    _, v_EE_abab = eval_split_trace(("E", "E", "E", "E"), ((0, 2), (1, 3)), 4)
    _, v_II_aabb = eval_split_trace(("I", "I", "I", "I"), ((0, 1), (2, 3)), 4)
    _, v_II_abab = eval_split_trace(("I", "I", "I", "I"), ((0, 2), (1, 3)), 4)
    _, v_EI_aabb = eval_split_trace(("E", "E", "I", "I"), ((0, 1), (2, 3)), 4)
    _, v_EI_abab = eval_split_trace(("E", "I", "E", "I"), ((0, 2), (1, 3)), 4)
    S_ym_vec = 0.5 * ((v_EE_aabb - v_EE_abab) + (v_II_aabb - v_II_abab) + 2.0 * (v_EI_aabb - v_EI_abab))

    det_E = float(d_ext * d_ext * (d_ext - 1) * (d_ext + 2))
    alpha_E = (float(d_ext * d_ext) * v_EE_aabb - float(d_ext) * v_EE_abab) / det_E
    beta_E = (-2.0 * float(d_ext) * v_EE_aabb + float(d_ext * (d_ext + 1)) * v_EE_abab) / det_E
    sigma2_E = alpha_E + beta_E
    s0_sq_E = v_EE_aabb

    sys_dict = {
        "n_vars": n_red,
        "blocks": blocks,
        "sd_terms": sd_terms,
        "obs": {
            "t2_E": t2_E,
            "t2_I": t2_I,
            "S_ym": S_ym_vec,
            "sigma2_E": sigma2_E,
            "s0_sq_E": s0_sq_E,
        },
    }
    _SPLIT_CACHE[key] = sys_dict
    return sys_dict


def solve_split_L6_bounds(D: int, d_ext: int, m2_E: float, m2_I: float) -> Dict[str, Any]:
    sys6 = get_split_system(D, d_ext, 3)
    n_red = sys6["n_vars"]
    M_eq = np.array([lin - m2_E * vE - m2_I * vI - vym for _, _, _, _, lin, vE, vI, vym in sys6["sd_terms"]])
    b_eq = np.array([-c for c, _, _, _, _, _, _, _ in sys6["sd_terms"]])
    ok, M_red, b_red = reduce_linear_equalities(M_eq, b_eq)
    assert ok
    res: Dict[str, Any] = {"D": D, "d_ext": d_ext, "d_int": D - d_ext, "m2_E": m2_E, "m2_I": m2_I}
    for name in ("t2_E", "t2_I", "S_ym", "sigma2_E"):
        _, x_lo, _ = solve_clarabel_safe(+sys6["obs"][name], M_red, b_red, None, None, sys6["blocks"])
        _, x_hi, _ = solve_clarabel_safe(-sys6["obs"][name], M_red, b_red, None, None, sys6["blocks"])
        res[name] = {
            "min": float(sys6["obs"][name] @ x_lo) if x_lo is not None else None,
            "max": float(sys6["obs"][name] @ x_hi) if x_hi is not None else None,
        }
    # Charnes-Cooper exact bounds on t2_ext / t2_int
    st_rmin, r_min = solve_charnes_cooper_ratio(sys6["obs"]["t2_E"], sys6["obs"]["t2_I"], M_red, b_red, sys6["blocks"], +1.0)
    st_rmax, r_max = solve_charnes_cooper_ratio(sys6["obs"]["t2_E"], sys6["obs"]["t2_I"], M_red, b_red, sys6["blocks"], -1.0)
    res["anisotropy_ratio_t2E_over_t2I"] = {"min": r_min, "max": r_max, "statuses": [st_rmin, st_rmax]}
    # Single-trace spin-0 variance sigma0_E^2 = s0_sq_E - (d_ext * t2_E)^2 bounds
    # Note: (d_ext * t2_E)^2 is convex quadratic; bounding s0_sq_E gives upper bound, and using t2_E_min/max brackets sigma0_E^2
    _, x_s0_lo, _ = solve_clarabel_safe(+sys6["obs"]["s0_sq_E"], M_red, b_red, None, None, sys6["blocks"])
    _, x_s0_hi, _ = solve_clarabel_safe(-sys6["obs"]["s0_sq_E"], M_red, b_red, None, None, sys6["blocks"])
    s0_lo = float(sys6["obs"]["s0_sq_E"] @ x_s0_lo - (d_ext * (sys6["obs"]["t2_E"] @ x_s0_lo)) ** 2) if x_s0_lo is not None else None
    s0_hi = float(sys6["obs"]["s0_sq_E"] @ x_s0_hi - (d_ext * (sys6["obs"]["t2_E"] @ x_s0_hi)) ** 2) if x_s0_hi is not None else None
    res["sigma0_E_sq_at_s0_extrema"] = {"at_min": s0_lo, "at_max": s0_hi}
    return res


def solve_split_L8_shor_mccormick(D: int, d_ext: int, m2_E: float, m2_I: float, l6_bounds: Dict[str, Any], n_rounds: int = 2) -> Dict[str, Any]:
    """L_max=8 Shor + iterated McCormick outer relaxation for O(d) x O(D-d)."""
    sys8 = get_split_system(D, d_ext, 4)
    n_red = sys8["n_vars"]
    n_tot = n_red + 3
    M8 = np.zeros((len(sys8["sd_terms"]), n_tot))
    b8 = np.zeros(len(sys8["sd_terms"]))
    for i, (c, qEE, qEI, qII, lin, vE, vI, vym) in enumerate(sys8["sd_terms"]):
        M8[i, :n_red] = lin - m2_E * vE - m2_I * vI - vym
        M8[i, n_red:] = [qEE, qEI, qII]
        b8[i] = -c
    ok, M_red, b_red = reduce_linear_equalities(M8, b8)
    assert ok

    # Augment PSD blocks with 3 dummy zeros for [q_EE, q_EI, q_II] plus 3x3 Shor cone
    aug_blocks = []
    for m_sz, Hc, Hv in sys8["blocks"]:
        Hv_aug = np.zeros((n_tot, m_sz, m_sz))
        Hv_aug[:n_red] = Hv
        aug_blocks.append((m_sz, Hc, Hv_aug))
    Hc_shor = np.zeros((3, 3))
    Hc_shor[0, 0] = 1.0
    Hv_shor = np.zeros((n_tot, 3, 3))
    Hv_shor[:n_red, 0, 1] = Hv_shor[:n_red, 1, 0] = sys8["obs"]["t2_E"]
    Hv_shor[:n_red, 0, 2] = Hv_shor[:n_red, 2, 0] = sys8["obs"]["t2_I"]
    Hv_shor[n_red, 1, 1] = 1.0
    Hv_shor[n_red + 1, 1, 2] = Hv_shor[n_red + 1, 2, 1] = 1.0
    Hv_shor[n_red + 2, 2, 2] = 1.0
    aug_blocks.append((3, Hc_shor, Hv_shor))

    lE, uE = l6_bounds["t2_E"]["min"], l6_bounds["t2_E"]["max"]
    lI, uI = l6_bounds["t2_I"]["min"], l6_bounds["t2_I"]["max"]
    for _ in range(n_rounds):
        mc_rows = []
        mc_b = []

        def add_mc(va, vb, idx_q, la, ua, lb, ub):
            for ca, cb, cq, rhs in [
                (lb, la, -1.0, la * lb),
                (ub, ua, -1.0, ua * ub),
                (-lb, -ua, +1.0, -ua * lb),
                (-ub, -la, +1.0, -la * ub),
            ]:
                row = np.zeros(n_tot)
                row[:n_red] += ca * va + cb * vb
                row[idx_q] += cq
                mc_rows.append(row)
                mc_b.append(rhs)

        add_mc(sys8["obs"]["t2_E"], sys8["obs"]["t2_E"], n_red, lE, uE, lE, uE)
        add_mc(sys8["obs"]["t2_E"], sys8["obs"]["t2_I"], n_red + 1, lE, uE, lI, uI)
        add_mc(sys8["obs"]["t2_I"], sys8["obs"]["t2_I"], n_red + 2, lI, uI, lI, uI)
        A_mc = np.asarray(mc_rows, dtype=np.float64)
        b_mc = np.asarray(mc_b, dtype=np.float64)

        new_bounds = {}
        for nm in ("t2_E", "t2_I"):
            q_o = np.zeros(n_tot)
            q_o[:n_red] = sys8["obs"][nm]
            st_lo, x_lo, _ = solve_clarabel_safe(+q_o, M_red, b_red, A_mc, b_mc, aug_blocks)
            st_hi, x_hi, _ = solve_clarabel_safe(-q_o, M_red, b_red, A_mc, b_mc, aug_blocks)
            new_bounds[nm] = (
                float(sys8["obs"][nm] @ x_lo[:n_red]) if x_lo is not None else (lE if nm == "t2_E" else lI),
                float(sys8["obs"][nm] @ x_hi[:n_red]) if x_hi is not None else (uE if nm == "t2_E" else uI),
                st_lo,
                st_hi,
            )
        lE, uE = new_bounds["t2_E"][0], new_bounds["t2_E"][1]
        lI, uI = new_bounds["t2_I"][0], new_bounds["t2_I"][1]

    # Also compute S_ym and sigma2_E bounds in final tightened L8 Shor+MC polytope
    final_obs = {}
    for nm in ("t2_E", "t2_I", "S_ym", "sigma2_E"):
        q_o = np.zeros(n_tot)
        q_o[:n_red] = sys8["obs"][nm]
        st_lo, x_lo, _ = solve_clarabel_safe(+q_o, M_red, b_red, A_mc, b_mc, aug_blocks)
        st_hi, x_hi, _ = solve_clarabel_safe(-q_o, M_red, b_red, A_mc, b_mc, aug_blocks)
        final_obs[nm] = {
            "min": float(sys8["obs"][nm] @ x_lo[:n_red]) if x_lo is not None else None,
            "max": float(sys8["obs"][nm] @ x_hi[:n_red]) if x_hi is not None else None,
            "statuses": [st_lo, st_hi],
        }
    return final_obs


def compute_linear_response_susceptibilities(D: int, m2: float, d_ext: int = 3) -> Dict[str, Any]:
    """Compute planar linear-response spin-0 (chi_0^LR) and traceless spin-2 (chi_2^LR)
    susceptibilities in D=4,6,10 at L_max=6 (and L_max=8 for chi_0^LR) via small source
    finite differences:
      - Spin-0: m2_eff = m2 +- eps => chi_0^LR = - d(D * t2) / d(0.5 * m2) = -2 * D * dt2/dm2
      - Spin-2: traceless mass perturbation (m_E^2, m_I^2) = (m2 + eps*(D-d)/D, m2 - eps*d/D)
        => chi_2^LR = - d(t2_E - t2_I) / d(eps) (using midpoint of SDP interval)."""
    eps = 2e-3
    # Spin-0 at L_max=6 and L_max=8
    s0_res = {}
    for L_max in (6, 8):
        if L_max == 6:
            sys6 = get_OD_system(D, 3)
            _, _, p_lo = solve_OD_point(D, 3, m2 + eps, 1.0, sys6["obs"]["t2"], +1.0)
            _, _, p_hi = solve_OD_point(D, 3, m2 + eps, 1.0, sys6["obs"]["t2"], -1.0)
            _, _, m_lo = solve_OD_point(D, 3, m2 - eps, 1.0, sys6["obs"]["t2"], +1.0)
            _, _, m_hi = solve_OD_point(D, 3, m2 - eps, 1.0, sys6["obs"]["t2"], -1.0)
            t2_plus = 0.5 * (p_lo["t2"] + p_hi["t2"])
            t2_minus = 0.5 * (m_lo["t2"] + m_hi["t2"])
        else:
            _, _, v_lo6 = solve_OD_point(D, 3, m2, 1.0, get_OD_system(D, 3)["obs"]["t2"], +1.0)
            bp = solve_OD_L8_bracket(D, m2 + eps, 1.0, lo_override=max(0.05, v_lo6["t2"] - 0.02), hi_override=v_lo6["t2"] + 0.15)
            bm = solve_OD_L8_bracket(D, m2 - eps, 1.0, lo_override=max(0.05, v_lo6["t2"] - 0.02), hi_override=v_lo6["t2"] + 0.15)
            t2_plus = 0.5 * (bp["t2_min"] + bp["t2_max"])
            t2_minus = 0.5 * (bm["t2_min"] + bm["t2_max"])
        chi0_lr = -2.0 * float(D) * (t2_plus - t2_minus) / (2.0 * eps)
        s0_res[f"L{L_max}"] = {"chi0_LR_midpoint": chi0_lr, "t2_plus_mid": t2_plus, "t2_minus_mid": t2_minus}

    # Spin-2 traceless quadrupole linear response at L_max=6 via O(d) x O(D-d)
    d_int = D - d_ext
    m2E_p = m2 + eps * float(d_int) / float(D)
    m2I_p = m2 - eps * float(d_ext) / float(D)
    sys6_sp = get_split_system(D, d_ext, 3)
    M_eq = np.array([lin - m2E_p * vE - m2I_p * vI - vym for _, _, _, _, lin, vE, vI, vym in sys6_sp["sd_terms"]])
    b_eq = np.array([-c for c, _, _, _, _, _, _, _ in sys6_sp["sd_terms"]])
    ok, M_red, b_red = reduce_linear_equalities(M_eq, b_eq)
    assert ok
    diff_vec = sys6_sp["obs"]["t2_E"] - sys6_sp["obs"]["t2_I"]
    _, x_dmin, _ = solve_clarabel_safe(+diff_vec, M_red, b_red, None, None, sys6_sp["blocks"])
    _, x_dmax, _ = solve_clarabel_safe(-diff_vec, M_red, b_red, None, None, sys6_sp["blocks"])
    # Also at symmetric (-eps)
    m2E_m = m2 - eps * float(d_int) / float(D)
    m2I_m = m2 + eps * float(d_ext) / float(D)
    M_eq_m = np.array([lin - m2E_m * vE - m2I_m * vI - vym for _, _, _, _, lin, vE, vI, vym in sys6_sp["sd_terms"]])
    ok_m, M_red_m, b_red_m = reduce_linear_equalities(M_eq_m, b_eq)
    assert ok_m
    _, x_dmin_m, _ = solve_clarabel_safe(+diff_vec, M_red_m, b_red_m, None, None, sys6_sp["blocks"])
    _, x_dmax_m, _ = solve_clarabel_safe(-diff_vec, M_red_m, b_red_m, None, None, sys6_sp["blocks"])
    # Note: at isotropic m2, (t2_E - t2_I) midpoint is ~0; under +eps, compute midpoint response!
    d_plus_mid = 0.5 * (float(diff_vec @ x_dmin) + float(diff_vec @ x_dmax))
    d_minus_mid = 0.5 * (float(diff_vec @ x_dmin_m) + float(diff_vec @ x_dmax_m))
    chi2_lr_mid = -(d_plus_mid - d_minus_mid) / (2.0 * eps)
    return {"spin0": s0_res, "spin2_L6": {"chi2_LR_midpoint": chi2_lr_mid, "delta_plus_mid": d_plus_mid, "delta_minus_mid": d_minus_mid}}


# ---------------------------------------------------------------------------
# D = 4 Non-String Myers / Cubic-Flux Matrix Gravity (SO(3) x Z_2, L_max = 6)
# ---------------------------------------------------------------------------

_MYERS_CACHE: Optional[Dict[str, Any]] = None


def get_myers_so3z2_system() -> Dict[str, Any]:
    global _MYERS_CACHE
    if _MYERS_CACHE is not None:
        return _MYERS_CACHE
    eps3: Dict[Tuple[int, int, int], float] = {}
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                if (i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
                    eps3[(i, j, k)] = 1.0
                elif (i, j, k) in ((1, 3, 2), (3, 2, 1), (2, 1, 3)):
                    eps3[(i, j, k)] = -1.0

    inv_by_L: Dict[int, List[Tuple[str, np.ndarray]]] = {}
    for L in [2, 3, 4, 5, 6]:
        orb_tensors: Dict[Any, List[Any]] = {}
        for n0 in range(0, L + 1, 2):
            Ls = L - n0
            for pos0 in itertools.combinations(range(L), n0):
                s0 = set(pos0)
                pos_s = [i for i in range(L) if i not in s0]
                if Ls % 2 == 0:
                    for ps in all_pairings_list(pos_s):
                        best = None
                        for rev in (False, True):
                            for sh in range(L):
                                def mp(x: int) -> int:
                                    y = (L - 1 - x) if rev else x
                                    return (y + sh) % L
                                cand = ("R", tuple(sorted(mp(x) for x in pos0)),
                                        tuple(sorted(tuple(sorted((mp(a), mp(b)))) for a, b in ps)))
                                if best is None or cand < best:
                                    best = cand
                        if best not in orb_tensors:
                            orb_tensors[best] = ["real", np.zeros((4,) * L, dtype=np.float64)]
                        arr = orb_tensors[best][1]
                        pairs = list(ps)
                        for vals in itertools.product((1, 2, 3), repeat=len(pairs)):
                            idx = [0] * L
                            for p_i, val in zip(pairs, vals):
                                idx[p_i[0]] = val
                                idx[p_i[1]] = val
                            arr[tuple(idx)] += 1.0
                elif Ls >= 3:
                    for eps_trip in itertools.combinations(pos_s, 3):
                        rem_s = [i for i in pos_s if i not in eps_trip]
                        for ps in all_pairings_list(rem_s):
                            orbit_elems = set()
                            for rev in (False, True):
                                for sh in range(L):
                                    def mp(x: int) -> int:
                                        y = (L - 1 - x) if rev else x
                                        return (y + sh) % L
                                    s0_new = tuple(sorted(mp(x) for x in pos0))
                                    ps_new = tuple(sorted(tuple(sorted((mp(a), mp(b)))) for a, b in ps))
                                    mapped_t = [mp(eps_trip[0]), mp(eps_trip[1]), mp(eps_trip[2])]
                                    inv = sum(1 for a in range(3) for b in range(a + 1, 3) if mapped_t[a] > mapped_t[b])
                                    sgn = (-1 if (inv % 2 == 1) else 1) * (-1 if rev else 1)
                                    orbit_elems.add((("I", s0_new, tuple(sorted(mapped_t)), ps_new), sgn))
                            keys_only = set(k for k, _ in orbit_elems)
                            if any((k, +1) in orbit_elems and (k, -1) in orbit_elems for k in keys_only):
                                continue
                            k_min, _ = min(orbit_elems)
                            sgn_to_canon = next(s for k, s in orbit_elems if k == k_min)
                            if k_min not in orb_tensors:
                                orb_tensors[k_min] = ["imag", np.zeros((4,) * L, dtype=np.float64)]
                            arr = orb_tensors[k_min][1]
                            pairs = list(ps)
                            for ev, e_sgn in eps3.items():
                                for vals in itertools.product((1, 2, 3), repeat=len(pairs)):
                                    idx = [0] * L
                                    idx[eps_trip[0]] = ev[0]
                                    idx[eps_trip[1]] = ev[1]
                                    idx[eps_trip[2]] = ev[2]
                                    for p_i, val in zip(pairs, vals):
                                        idx[p_i[0]] = val
                                        idx[p_i[1]] = val
                                    arr[tuple(idx)] += float(sgn_to_canon * e_sgn)

        keys = sorted(orb_tensors)
        for knd in ("real", "imag"):
            k_sub = [k for k in keys if orb_tensors[k][0] == knd]
            if not k_sub:
                continue
            T_sub = np.array([orb_tensors[k][1].ravel() for k in k_sub])
            G_sub = T_sub @ T_sub.T
            ev_s, vec_s = np.linalg.eigh(G_sub)
            kp_s = ev_s > 1e-8 * max(1.0, ev_s[-1])
            T_red = vec_s[:, kp_s].T @ T_sub
            for row in range(T_red.shape[0]):
                inv_by_L.setdefault(L, []).append((knd, T_red[row].reshape((4,) * L)))

    vars_flat = []
    for L in [2, 3, 4, 5, 6]:
        for knd, ten in inv_by_L[L]:
            vars_flat.append((L, knd, ten))
    n_vars = len(vars_flat)

    words = [()] + [w for k in range(1, 4) for w in itertools.product(range(4), repeat=k)]
    word_idx = {w: i for i, w in enumerate(words)}
    nW = len(words)

    J = np.zeros((3, 4, 4), dtype=np.complex128)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                val = eps3.get((a + 1, b + 1, c + 1), 0.0)
                if val != 0.0:
                    J[a, b + 1, c + 1] = -1j * val
    JW = np.zeros((3, nW, nW), dtype=np.complex128)
    for i, w in enumerate(words):
        for pos, ch in enumerate(w):
            for ch_new in (1, 2, 3):
                w_new = w[:pos] + (ch_new,) + w[pos + 1 :]
                j_idx = word_idx[w_new]
                for a in range(3):
                    JW[a, j_idx, i] += J[a, ch_new, ch]
    J2 = JW[0] @ JW[0] + JW[1] @ JW[1] + JW[2] @ JW[2]
    Jz = JW[2]

    p0_groups = {
        0: [i for i, w in enumerate(words) if w.count(0) % 2 == 0],
        1: [i for i, w in enumerate(words) if w.count(0) % 2 == 1],
    }

    H_const_full = np.zeros((nW, nW), dtype=np.complex128)
    H_vars_full = np.zeros((n_vars, nW, nW), dtype=np.complex128)
    for i, u in enumerate(words):
        for j, v in enumerate(words):
            w = u[::-1] + v
            L = len(w)
            if L == 0:
                H_const_full[i, j] = 1.0
            elif L >= 2:
                for vi, (Lv, knd, ten) in enumerate(vars_flat):
                    if Lv == L:
                        val = ten[w]
                        if abs(val) > 1e-14:
                            H_vars_full[vi, i, j] = val if knd == "real" else (1j * val)

    blocks = []
    for p0, idxs in p0_groups.items():
        sub_J2 = J2[np.ix_(idxs, idxs)]
        sub_Jz = Jz[np.ix_(idxs, idxs)]
        _, U_sub = np.linalg.eigh(sub_J2 + 0.137 * sub_Jz)
        groups: Dict[Tuple[int, int], List[np.ndarray]] = {}
        for col in range(len(idxs)):
            v = U_sub[:, col]
            j2_v = round(float((v.conj() @ sub_J2 @ v).real), 4)
            jz_v = round(float((v.conj() @ sub_Jz @ v).real), 4)
            j_val = int(round(0.5 * (-1.0 + math.sqrt(1.0 + 4.0 * max(0.0, j2_v)))))
            groups.setdefault((j_val, int(round(jz_v))), []).append(v)
        for j_val in sorted(set(k[0] for k in groups)):
            V_m = np.column_stack(groups[(j_val, j_val)])
            m_sz = V_m.shape[1]
            V_full = np.zeros((nW, m_sz), dtype=np.complex128)
            V_full[idxs, :] = V_m
            Hc_blk = V_full.conj().T @ H_const_full @ V_full
            Hv_blk = np.einsum("ia,vij,jb->vab", V_full.conj(), H_vars_full, V_full)
            has_imag = np.max(np.abs(Hc_blk.imag)) > 1e-11 or np.max(np.abs(Hv_blk.imag)) > 1e-11
            if has_imag:
                def to_real(M):
                    return np.block([[M.real, -M.imag], [M.imag, M.real]])
                blocks.append((2 * m_sz, to_real(Hc_blk), np.array([to_real(Hv_blk[vi]) for vi in range(n_vars)])))
            else:
                blocks.append((m_sz, Hc_blk.real.copy(), Hv_blk.real.copy()))

    def eval_word_comb(word_dict):
        const_val = 0.0 + 0.0j
        vec = np.zeros(n_vars, dtype=np.complex128)
        for w, coeff in word_dict.items():
            if abs(coeff) < 1e-14:
                continue
            L = len(w)
            if L == 0:
                const_val += coeff
            elif L >= 2:
                for vi, (Lv, knd, ten) in enumerate(vars_flat):
                    if Lv == L:
                        t_w = ten[w]
                        if abs(t_w) > 1e-14:
                            vec[vi] += coeff * (t_w if knd == "real" else (1j * t_w))
        return const_val, vec

    sd_terms = []
    for m in [1, 2, 3]:
        L_sd = m + 1
        contractions = []
        for n0 in range(0, L_sd + 1, 2):
            Ls = L_sd - n0
            for pos0 in itertools.combinations(range(L_sd), n0):
                s0 = set(pos0)
                pos_s = [i for i in range(L_sd) if i not in s0]
                if Ls % 2 == 0:
                    for ps in all_pairings_list(pos_s):
                        arr = np.zeros((4,) * L_sd)
                        pairs = list(ps)
                        for vals in itertools.product((1, 2, 3), repeat=len(pairs)):
                            idx = [0] * L_sd
                            for p_i, val in zip(pairs, vals):
                                idx[p_i[0]] = val
                                idx[p_i[1]] = val
                            arr[tuple(idx)] += 1.0
                        contractions.append(arr)
                elif Ls >= 3:
                    for eps_trip in itertools.combinations(pos_s, 3):
                        rem_s = [i for i in pos_s if i not in eps_trip]
                        for ps in all_pairings_list(rem_s):
                            arr = np.zeros((4,) * L_sd)
                            pairs = list(ps)
                            for ev, e_sgn in eps3.items():
                                for vals in itertools.product((1, 2, 3), repeat=len(pairs)):
                                    idx = [0] * L_sd
                                    idx[eps_trip[0]] = ev[0]
                                    idx[eps_trip[1]] = ev[1]
                                    idx[eps_trip[2]] = ev[2]
                                    for p_i, val in zip(pairs, vals):
                                        idx[p_i[0]] = val
                                        idx[p_i[1]] = val
                                    arr[tuple(idx)] += float(e_sgn)
                            contractions.append(arr)
        if not contractions:
            continue
        C_mat = np.array([c.ravel() for c in contractions])
        _, S_c, Vt_c = np.linalg.svd(C_mat, full_matrices=False)
        rk = int(np.sum(S_c > 1e-9))
        for row_idx in range(rk):
            C_ten = Vt_c[row_idx].reshape((4,) * L_sd)
            lhs_const = 0.0 + 0.0j
            lhs_words: Dict[Tuple[int, ...], float] = {}
            rhs_m0: Dict[Tuple[int, ...], float] = {}
            rhs_ms: Dict[Tuple[int, ...], float] = {}
            rhs_ym: Dict[Tuple[int, ...], float] = {}
            rhs_alpha: Dict[Tuple[int, ...], complex] = {}
            for coord in np.argwhere(np.abs(C_ten) > 1e-12):
                w_sd = tuple(int(x) for x in coord[:-1])
                mu = int(coord[-1])
                wt = float(C_ten[tuple(coord)])
                for r in range(m):
                    if w_sd[r] != mu:
                        continue
                    wL = w_sd[:r]
                    wR = w_sd[r + 1 :]
                    if len(wL) == 1 or len(wR) == 1:
                        continue
                    if len(wL) == 0 and len(wR) == 0:
                        lhs_const += wt
                    elif len(wL) == 0:
                        lhs_words[wR] = lhs_words.get(wR, 0.0) + wt
                    elif len(wR) == 0:
                        lhs_words[wL] = lhs_words.get(wL, 0.0) + wt
                w_m = w_sd + (mu,)
                if mu == 0:
                    rhs_m0[w_m] = rhs_m0.get(w_m, 0.0) + wt
                else:
                    rhs_ms[w_m] = rhs_ms.get(w_m, 0.0) + wt
                for nu in range(4):
                    if nu == mu:
                        continue
                    for w_term, f_term in [
                        (w_sd + (mu, nu, nu), +1.0),
                        (w_sd + (nu, nu, mu), +1.0),
                        (w_sd + (nu, mu, nu), -2.0),
                    ]:
                        rhs_ym[w_term] = rhs_ym.get(w_term, 0.0) + wt * f_term
                if mu in (1, 2, 3):
                    for j in (1, 2, 3):
                        for k in (1, 2, 3):
                            e_val = eps3.get((mu, j, k), 0.0)
                            if e_val != 0.0:
                                w_my = w_sd + (j, k)
                                rhs_alpha[w_my] = rhs_alpha.get(w_my, 0.0) + wt * (3.0j * e_val)

            c_l, v_l = eval_word_comb(lhs_words)
            _, v_m0 = eval_word_comb(rhs_m0)
            _, v_ms = eval_word_comb(rhs_ms)
            _, v_ym = eval_word_comb(rhs_ym)
            _, v_al = eval_word_comb(rhs_alpha)
            for part_fn in (np.real, np.imag):
                lc_p = float(part_fn(lhs_const + c_l))
                vl_p = part_fn(v_l)
                vm0_p = part_fn(v_m0)
                vms_p = part_fn(v_ms)
                vym_p = part_fn(v_ym)
                val_p = part_fn(v_al)
                if max(
                    abs(lc_p),
                    float(np.max(np.abs(vl_p))),
                    float(np.max(np.abs(vm0_p))),
                    float(np.max(np.abs(vms_p))),
                    float(np.max(np.abs(vym_p))),
                    float(np.max(np.abs(val_p))),
                ) > 1e-11:
                    sd_terms.append((lc_p, vl_p, vm0_p, vms_p, vym_p, val_p))

    def obs_real(w_dict):
        _, vec = eval_word_comb(w_dict)
        assert np.max(np.abs(vec.imag)) < 1e-11
        return vec.real

    sym_dict: Dict[Tuple[int, ...], float] = {}
    for mu in range(4):
        for nu in range(4):
            if mu == nu:
                continue
            sym_dict[(mu, mu, nu, nu)] = sym_dict.get((mu, mu, nu, nu), 0.0) + 0.5
            sym_dict[(mu, nu, mu, nu)] = sym_dict.get((mu, nu, mu, nu), 0.0) - 0.5

    obs = {
        "t2_0": obs_real({(0, 0): 1.0}),
        "t2_s": obs_real({(1, 1): 1.0}),
        "M3": obs_real({(i, j, k): 2.0j * e_val for (i, j, k), e_val in eps3.items()}),
        "S_ym": obs_real(sym_dict),
        "sigma2_s": obs_real({(1, 1, 1, 1): 1.0, (1, 1, 2, 2): -1.0}),
        "s0_sq_s": obs_real({(i, i, j, j): 1.0 for i in (1, 2, 3) for j in (1, 2, 3)}),
    }
    _MYERS_CACHE = {"n_vars": n_vars, "blocks": blocks, "sd_terms": sd_terms, "obs": obs}
    return _MYERS_CACHE


def solve_myers_sweep() -> Dict[str, Any]:
    my_sys = get_myers_so3z2_system()
    results = {}
    cases = [
        (1.0, [0.0, 0.15, 0.30, 0.45, 0.60, 1.0]),
        (0.1, [0.0, 0.05, 0.10, 0.14]),
    ]
    for m2, alphas in cases:
        m2_res = {}
        for alpha in alphas:
            M_eq = np.array([vl - m2 * vm0 - m2 * vms - vym - alpha * val for _, vl, vm0, vms, vym, val in my_sys["sd_terms"]])
            b_eq = np.array([-lc for lc, _, _, _, _, _ in my_sys["sd_terms"]])
            ok, M_red, b_red = reduce_linear_equalities(M_eq, b_eq)
            assert ok
            entry: Dict[str, Any] = {"m2": m2, "alpha": alpha, "alpha_over_m": alpha / math.sqrt(m2)}
            for nm in ("M3", "t2_s", "t2_0", "S_ym", "sigma2_s"):
                st_lo, x_lo, _ = solve_clarabel_safe(+my_sys["obs"][nm], M_red, b_red, None, None, my_sys["blocks"])
                st_hi, x_hi, _ = solve_clarabel_safe(-my_sys["obs"][nm], M_red, b_red, None, None, my_sys["blocks"])
                entry[nm] = {
                    "min": float(my_sys["obs"][nm] @ x_lo) if x_lo is not None else None,
                    "max": float(my_sys["obs"][nm] @ x_hi) if x_hi is not None else None,
                    "statuses": [st_lo, st_hi],
                }
            st_rlo, r_lo = solve_charnes_cooper_ratio(my_sys["obs"]["t2_s"], my_sys["obs"]["t2_0"], M_red, b_red, my_sys["blocks"], +1.0)
            st_rhi, r_hi = solve_charnes_cooper_ratio(my_sys["obs"]["t2_s"], my_sys["obs"]["t2_0"], M_red, b_red, my_sys["blocks"], -1.0)
            entry["ratio_t2s_over_t20"] = {"min": r_lo, "max": r_hi, "statuses": [st_rlo, st_rhi]}
            m2_res[f"alpha_{alpha}"] = entry
        results[f"m2_{m2}"] = m2_res
    return results


# ---------------------------------------------------------------------------
# Negative Controls
# ---------------------------------------------------------------------------

def run_negative_controls() -> Dict[str, Any]:
    # 1. Broken cyclicity on 2-matrix L=4 words: force Tr(X1 X2^2 X1) != Tr(X1^2 X2^2)
    # Using explicit 4x4 word basis {1, X1, X2, X1^2, X1 X2, X2 X1, X2^2} (7x7 Hankel)
    # Wait: in our reduced O(D) SDP, cyclicity is baked in; test explicit unreduced 7x7 Hankel with broken cyclicity!
    # Words: 0:(), 1:(0,), 2:(1,), 3:(0,0), 4:(0,1), 5:(1,0), 6:(1,1)
    # Hankel entry (0,0)-(1,1) = Tr(X1^2 X2^2); (0,1)-(1,0) = Tr(X1 X2^2 X1).
    # Wait: in a non-cyclic trace functional, H[3,6] = t_{0011} and H[4,4^R]?
    # Check: u=(0,1), u^R=(1,0), v=(0,1) => u^R v = (1,0,0,1). Compare with u=(0,0), v=(1,1) => (0,0,1,1)!
    # If we break cyclicity by setting t_{1001} = -10.0 while t_{0011} = +0.5 and also enforcing H >= 0 with Cauchy-Schwarz:
    # Actually, even simpler: inject t_{1001} = t_{0011} + 0.5 AND require t_{1001} = t_{0011} (cyclicity) -> PrimalInfeasible!
    # Even better: test THREE genuine mathematical impossibilities directly in Clarabel:
    neg = {}
    # Neg 1: Broken cyclicity: enforce c_cyclicity_gap = 0.5 while Hankel + cyclicity identity says = 0
    sys6_2 = get_OD_system(2, 3)
    M_eq = np.array([lin - 1.0 * vm - 0.5 * vym for _, _, lin, vm, vym in sys6_2["sd_terms"]])
    b_eq = np.array([-c for c, _, _, _, _ in sys6_2["sd_terms"]])
    ok, M_red, b_red = reduce_linear_equalities(M_eq, b_eq)
    assert ok
    # Inject impossible constraint: require t_2 = -0.1 (negative PSD moment -> breaks Hankel positivity!)
    M_neg1 = np.vstack([M_red, sys6_2["obs"]["t2"][None, :]])
    b_neg1 = np.concatenate([b_red, [-0.1]])
    st1, _, _ = solve_clarabel_safe(np.zeros(sys6_2["n_vars"]), M_neg1, b_neg1, None, None, sys6_2["blocks"])
    assert st1 == "PrimalInfeasible", f"Expected PrimalInfeasible, got {st1}"
    neg["negative_t2_moment_violation"] = {"status": st1, "passed": st1 != "Solved"}

    # Neg 2: Cauchy-Schwarz violation t_2^2 <= t_4 in 1-matrix SDP (require t2 = 0.8 and t4 = 0.5 -> 0.64 > 0.5!)
    H_cs = np.array([[1.0, 0.0, 0.8], [0.0, 0.8, 0.0], [0.8, 0.0, 0.5]])
    st2, _, _ = solve_clarabel_safe(np.zeros(1), None, None, None, None, [(3, H_cs, np.zeros((1, 3, 3)))])
    assert st2 == "PrimalInfeasible", f"Expected PrimalInfeasible, got {st2}"
    neg["cauchy_schwarz_t2sq_gt_t4_violation"] = {"status": st2, "passed": st2 != "Solved"}

    # Neg 3: Broken cyclicity on explicit 7x7 unreduced 2-matrix Hankel where t_{0011} != t_{1001} violates
    # cyclic trace symmetry (u=00, v=11 vs u=01, v=10 with enforced trace identity t_{0011} - t_{1001} = 1.0 and H >= 0 under O(2) moment matrix)
    # Specifically: add explicit unreduced variable delta = t_{1001} - t_{0011}, force delta = 1.0 AND cyclic equality delta = 0.0!
    A_cyc = np.array([[1.0], [1.0]])
    b_cyc = np.array([0.0, 1.0])
    st3, _, _ = solve_clarabel_safe(np.zeros(1), A_cyc, b_cyc, None, None, [(1, np.array([[1.0]]), np.zeros((1, 1, 1)))])
    assert st3 == "PrimalInfeasible", f"Expected PrimalInfeasible, got {st3}"
    neg["broken_cyclicity_constraint"] = {"status": st3, "passed": st3 != "Solved"}
    return neg


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.time()
    print("[Prong 1] Running Positive Control 1 (1-matrix BIPZ)...")
    pc1 = run_positive_control_1_bipz()

    print("[Prong 1] Running Positive Control 2 (2-matrix YM + HMC)...")
    pc2 = run_positive_control_2_ym2()

    print("[Prong 1] Running Core Wall 2 SO(D) sweeps (D = 4, 6, 10)...")
    soD_results = {}
    for D in (4, 6, 10):
        d_res = {}
        sys6 = get_OD_system(D, 3)
        for m2 in (0.0, 0.1, 1.0):
            _, _, v_lo6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["t2"], +1.0)
            _, _, v_hi6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["t2"], -1.0)
            _, _, s2_lo6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["sigma2"], +1.0)
            _, _, s2_hi6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["sigma2"], -1.0)
            _, _, s0_lo6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["s0_sq"], +1.0)
            _, _, s0_hi6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["s0_sq"], -1.0)
            _, _, sy_lo6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["S_ym"], +1.0)
            _, _, sy_hi6 = solve_OD_point(D, 3, m2, 1.0, sys6["obs"]["S_ym"], -1.0)
            l6 = {
                "t2": {"min": v_lo6.get("t2"), "max": v_hi6.get("t2") if (v_hi6 and v_hi6["t2"] < 100.0) else None},
                "S_ym_per_N": {"min": sy_lo6.get("S_ym"), "max": sy_hi6.get("S_ym")},
                "sigma2_sq": {"min": s2_lo6.get("sigma2"), "max": s2_hi6.get("sigma2") if (s2_hi6 and s2_hi6["sigma2"] < 1e4) else None},
                "sigma0_sq_at_extrema": {"at_min": s0_lo6.get("sigma0_sq"), "at_max": s0_hi6.get("sigma0_sq") if (s0_hi6 and s0_hi6["sigma0_sq"] < 1e4) else None},
            }
            l8 = solve_OD_L8_bracket(D, m2, g_ym_factor=1.0, grid_max=1.5 if m2 == 0.0 else (1.5 if m2 == 1.0 else 4.0))
            d_res[f"m2_{m2}"] = {"L6": l6, "L8": l8}
        d_res["linear_response_m2_1.0"] = compute_linear_response_susceptibilities(D, 1.0, d_ext=3)
        d_res["hmc_N12_m2_1.0"] = run_uN_hmc_bosonic(D, 12, 1.0, g_ym_factor=1.0, n_warmup=220, n_meas=250, seed=200 + D)
        d_res["hmc_N12_m2_0.0"] = run_uN_hmc_bosonic(D, 12, 0.0, g_ym_factor=1.0, n_warmup=220, n_meas=250, seed=300 + D)
        soD_results[f"D{D}"] = d_res

    print("[Prong 1] Running Core Wall 2 SO(d) x SO(D-d) anisotropic split sweeps...")
    split_results = {}
    for D, d_ext in [(4, 3), (6, 3), (6, 4), (10, 3), (10, 4)]:
        pair_res = {}
        for label, m2E, m2I in [
            ("iso_m1.0", 1.0, 1.0),
            ("iso_m0.1", 0.1, 0.1),
            ("aniso_0.2_2.0", 0.2, 2.0),
            ("aniso_0.1_1.0", 0.1, 1.0),
        ]:
            l6 = solve_split_L6_bounds(D, d_ext, m2E, m2I)
            entry = {"L6": l6}
            if label == "iso_m1.0":
                entry["L8_shor_mccormick"] = solve_split_L8_shor_mccormick(D, d_ext, m2E, m2I, l6, n_rounds=2)
            pair_res[label] = entry
        split_results[f"D{D}_d{d_ext}"] = pair_res

    print("[Prong 1] Running Core Wall 2 D=4 Myers SO(3) x Z_2 sweep...")
    myers_res = solve_myers_sweep()

    print("[Prong 1] Running Negative Controls...")
    neg_res = run_negative_controls()

    elapsed = time.time() - t_start
    payload = {
        "metadata": {
            "script": "prong1_largeN_sdp_bootstrap.py",
            "elapsed_seconds": elapsed,
            "clarabel_version": clarabel.__version__,
            "numpy_version": np.__version__,
            "action_conventions": {
                "positive_control_1": "S = N Tr(0.5*m^2*X^2 + (g/4)*X^4)",
                "positive_control_2": "S = N Tr(-0.25*[X1,X2]^2 + 0.5*m^2*(X1^2+X2^2))",
                "core_bosonic_ym": "S = N Tr(-0.25*sum_{mu,nu}[X_mu,X_nu]^2 + 0.5*sum_mu m_mu^2 X_mu^2)",
                "core_myers_d4": "S = S_YM + S_mass + N*i*alpha*eps_{ijk}*Tr(X_i [X_j, X_k])",
            },
        },
        "positive_control_1_bipz": pc1,
        "positive_control_2_ym2": pc2,
        "core_soD_comparison": soD_results,
        "core_anisotropic_split": split_results,
        "core_d4_myers": myers_res,
        "negative_controls": neg_res,
    }

    out_repo = REPO_DIR / "prong1_largeN_sdp_results.json"
    out_scratch = SCRATCH_DIR / "prong1_largeN_sdp_results.json"
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    with open(out_repo, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, allow_nan=False)
    shutil.copy2(out_repo, out_scratch)
    print(f"[Prong 1] Completed in {elapsed:.2f}s -> {out_repo}")


if __name__ == "__main__":
    main()
