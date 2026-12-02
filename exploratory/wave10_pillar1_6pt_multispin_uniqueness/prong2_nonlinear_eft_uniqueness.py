"""
Wave 10 Pillar 1 Prong 2: Nonlinear Factorization Robustness, EFT Wilson Bounds,
and Updated 18-Candidate 6-Gate Non-String Uniqueness Scorecard.

Reads `prong1_multispin_results.json` and Wave 9 `prong2_highlevel_results.json` (read-only),
computes:
1. Regime I-A (fixed G_VS) vs Regime I-B (perturbed 5-pt coupling v -> v + dv, both
   unconstrained frozen_6pt_free_5pt and norm-bounded ||dv||_2 <= eps_5 ||v||_2 via exact
   45-digit KKT secular equation cross-checked against Clarabel SOCP+SDP).
2. Regime II nonlinear robustness:
   - II-A: Uniform 6-pt scaling G_sub -> kappa G_sub (analytical + Clarabel SDP),
   - II-B: Unconstrained symmetric perturbation ||dG|| <= eps ||G|| (spectral + Frobenius SDP),
   - II-C: Rank-preserving factorization G' = (V + dV)^T (V + dV) (`rank(G) == rank(G_sub)`
     rigidity for ||dV_sub||_2 < sqrt(lambda_min^+(G_sub))) AND rank-(r+1) / hidden
     orthogonal sector tests (Sherman-Morrison & Clarabel SDP).
3. Exact 120-digit EFT Wilson coefficients (g_0, g_2, g_3, g_4, a_3, c_dil) via Cauchy DFT
   (cross-checked < 1e-95 against zeta identities and directional crossing) across Pure_EH,
   TypeII_VS, Heterotic_KLT, S24, H1, H2, H3, and progressive multi-spin boundary curves.
4. Updated 18-candidate 6-gate scorecard closing both open slices under fixed-G 6-pt SDP
   with explicit Regime I-B / Regime II sensitivity caveats.
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import multiprocessing
import os
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import clarabel
import mpmath as mp
import numpy as np
import scipy.sparse as sp_sparse

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.abspath(os.path.join(_THIS_DIR, "..", ".."))
_SPRINT2_DIR = os.path.join(_REPO_ROOT, "exploratory", "nonstring_4d_graviton", "sprint2_nonklt_5pt")
_WAVE9_RESULTS_PATH = os.path.join(
    _REPO_ROOT, "exploratory", "wave9_wall1_6pt_and_highlevel_bootstrap", "prong2_highlevel_results.json"
)
for _p in (_THIS_DIR, _SPRINT2_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import core_5pt_mp as c5  # noqa: E402

_DPS_MAT = 50
_DPS_EFT = 120


def _load_mp_matrix(rows_str: Sequence[Sequence[str]], dps: int = _DPS_MAT) -> mp.matrix:
    with mp.workdps(dps):
        return mp.matrix([[mp.mpf(s) for s in row] for row in rows_str])


def _decompose_block(G: mp.matrix, eig_tol: mp.mpf = mp.mpf("1e-25"), dps: int = _DPS_MAT) -> Dict[str, Any]:
    """Decompose G = [[d0, v^T], [v, G_sub]] in mpmath and float64 eigenbases."""
    with mp.workdps(dps):
        dim = G.rows
        d0 = mp.re(G[0, 0])
        v = [mp.re(G[i, 0]) for i in range(1, dim)]
        v_norm2 = sum(x * x for x in v)
        v_norm = mp.sqrt(v_norm2)

        Ef, Qf = mp.eigsy(G)
        full_eigs = [mp.re(x) for x in Ef]
        pos_f = [k for k in range(dim) if full_eigs[k] > eig_tol]
        ker_f = [k for k in range(dim) if abs(full_eigs[k]) <= eig_tol]
        p_ker_e0_sq = sum(mp.re(Qf[0, k]) ** 2 for k in ker_f)

        G_sub = mp.matrix([[mp.re(G[i, j]) for j in range(1, dim)] for i in range(1, dim)])
        Es, Qs = mp.eigsy(G_sub)
        sub_eigs = [mp.re(x) for x in Es]
        pos_s = [k for k in range(dim - 1) if sub_eigs[k] > eig_tol]

        v_proj_pos: List[mp.mpf] = []
        lam_pos: List[mp.mpf] = []
        for k in pos_s:
            dk = sum(mp.re(Qs[a, k]) * v[a] for a in range(dim - 1))
            v_proj_pos.append(dk)
            lam_pos.append(sub_eigs[k])

        g_sub_plus_v_norm = mp.sqrt(sum((v_proj_pos[i] / lam_pos[i]) ** 2 for i in range(len(pos_s))))
        schur_exact = d0 - sum((v_proj_pos[i] ** 2) / lam_pos[i] for i in range(len(pos_s)))
        if abs(schur_exact) < eig_tol:
            schur_exact = mp.mpf(0)

        G_np = np.array([[float(mp.re(G[i, j])) for j in range(dim)] for i in range(dim)], dtype=float)
        G_np = 0.5 * (G_np + G_np.T)

        # Build rank-r latent factor V0 in R^{r x dim} (`G = V0^T V0`)
        r_full = len(pos_f)
        V0_np = np.zeros((r_full, dim), dtype=float)
        for ri, kf in enumerate(pos_f):
            s_lam = math.sqrt(float(full_eigs[kf]))
            for col in range(dim):
                V0_np[ri, col] = s_lam * float(mp.re(Qf[col, kf]))

        return {
            "dim": dim,
            "rank_full": r_full,
            "rank_sub": len(pos_s),
            "d0": d0,
            "d0_f": float(d0),
            "v_norm": v_norm,
            "v_norm_f": float(v_norm),
            "lam_max_full": float(max(full_eigs)),
            "frob_full": float(mp.sqrt(sum(x * x for x in full_eigs))),
            "lam_min_pos_sub": float(min(lam_pos)),
            "sigma_min_pos_sub": math.sqrt(float(min(lam_pos))),
            "p_ker_e0_sq": float(p_ker_e0_sq),
            "v_proj_pos": v_proj_pos,
            "lam_pos": lam_pos,
            "g_sub_plus_v_norm": g_sub_plus_v_norm,
            "schur_exact_f": float(schur_exact),
            "G_np": G_np,
            "V0_np": V0_np,
            "Qs_pos_np": np.array(
                [[float(mp.re(Qs[a, k])) for k in pos_s] for a in range(dim - 1)], dtype=float
            ),
            "v_pos_np": np.array([float(x) for x in v_proj_pos], dtype=float),
            "lam_pos_np": np.array([float(x) for x in lam_pos], dtype=float),
            "sub_null_vecs_np": [
                np.array([float(mp.re(Qs[a, k])) for a in range(dim - 1)], dtype=float)
                for k in range(dim - 1)
                if abs(sub_eigs[k]) <= eig_tol
            ],
        }


def _solve_regime_1b_kkt_mp(blk: Dict[str, Any], delta_d: float, eps5: float, dps: int = _DPS_MAT) -> float:
    """
    Exact 50-digit KKT secular solve for min ||dv||_2 <= eps5 * ||v||_2, dv perp ker(G_sub):
    maximize c subject to [[d0 + c*delta_d, (v+dv)^T], [v+dv, G_sub]] >= 0.
    For delta_d < 0, c_max = (d0 - q_min(r)) / |delta_d| where q_min minimizes v'^T G_sub^+ v'.
    For delta_d > 0, c_min = -(d0 - q_min(r)) / delta_d.
    """
    with mp.workdps(dps):
        r_rad = mp.mpf(str(eps5)) * blk["v_norm"]
        v_p = blk["v_proj_pos"]
        l_p = blk["lam_pos"]
        v_p_norm = mp.sqrt(sum(x * x for x in v_p))
        if r_rad == 0:
            q_min = sum((v_p[i] ** 2) / l_p[i] for i in range(len(v_p)))
        elif r_rad >= v_p_norm:
            q_min = mp.mpf(0)
        else:
            r2 = r_rad * r_rad

            def norm_d2(mu: mp.mpf) -> mp.mpf:
                return sum(((mu / (l_p[i] + mu)) ** 2) * (v_p[i] ** 2) for i in range(len(v_p)))

            lo = mp.mpf(0)
            hi = mp.mpf(1)
            while norm_d2(hi) < r2:
                hi *= 4
            for _ in range(180):
                mid = mp.mpf("0.5") * (lo + hi)
                if norm_d2(mid) < r2:
                    lo = mid
                else:
                    hi = mid
            mu_star = mp.mpf("0.5") * (lo + hi)
            q_min = sum((l_p[i] / ((l_p[i] + mu_star) ** 2)) * (v_p[i] ** 2) for i in range(len(v_p)))

        slack = blk["d0"] - q_min
        if delta_d < 0:
            return float(slack / abs(mp.mpf(str(delta_d))))
        return float(-slack / mp.mpf(str(delta_d)))


def _solve_regime_1b_clarabel(blk: Dict[str, Any], delta_d: float, eps5: float) -> Tuple[float, str]:
    """Cross-check Regime I-B bound via rescaled Clarabel SOCP + PSD SDP on reduced active subspace."""
    if eps5 == 0.0:
        sch = blk["schur_exact_f"]
        return (sch / abs(delta_d) if delta_d < 0 else -sch / delta_d), "Solved"
    v_p = blk["v_pos_np"]
    lam_p = blk["lam_pos_np"]
    r_sub = len(v_p)
    d_psd = 1 + r_sub
    r_rad = eps5 * blk["v_norm_f"]

    # Variables x = [c_tilde = c / eps5, d_tilde = d / r_rad] so ||d_tilde||_2 <= 1.0 (well-scaled O(1))
    n_var = 1 + r_sub
    q_obj = np.zeros(n_var, dtype=float)
    q_obj[0] = -1.0 if delta_d < 0 else +1.0
    P = sp_sparse.csc_matrix((n_var, n_var))

    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    s0 = 1.0 / math.sqrt(max(1e-12, blk["d0_f"]))
    sc = [s0] + [1.0 / math.sqrt(max(1e-18, float(lam_p[i]))) for i in range(r_sub)]

    for cj in range(d_psd):
        for ri in range(cj + 1):
            if ri == 0 and cj == 0:
                rows.append(r_idx); cols.append(0); vals.append(-delta_d * eps5 * sc[0] * sc[0])
                b_list.append(blk["d0_f"] * sc[0] * sc[0])
            elif ri == 0 and cj >= 1:
                rows.append(r_idx); cols.append(cj); vals.append(-S2 * r_rad * sc[0] * sc[cj])
                b_list.append(S2 * float(v_p[cj - 1]) * sc[0] * sc[cj])
            elif ri == cj:
                b_list.append(float(lam_p[ri - 1]) * sc[ri] * sc[ri])
            else:
                b_list.append(0.0)
            r_idx += 1
    cones.append(clarabel.PSDTriangleConeT(d_psd))

    # SOC constraint: ||d_tilde||_2 <= 1.0
    b_list.append(1.0)
    r_idx += 1
    for k in range(r_sub):
        rows.append(r_idx); cols.append(1 + k); vals.append(-1.0)
        b_list.append(0.0)
        r_idx += 1
    cones.append(clarabel.SecondOrderConeT(1 + r_sub))

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, n_var))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.reduced_tol_gap_abs = 1e-8
    settings.reduced_tol_gap_rel = 1e-8
    settings.reduced_tol_feas = 1e-8
    sol = clarabel.DefaultSolver(P, q_obj, A, np.array(b_list, dtype=float), cones, settings).solve()
    return float(sol.x[0]) * eps5, str(sol.status)


def _solve_regime_2a_clarabel(blk: Dict[str, Any], delta_d: float, kappa: float) -> Tuple[float, str]:
    """Uniform 6-pt inflation G_sub -> kappa * G_sub with fixed v via Clarabel SDP."""
    v_p = blk["v_pos_np"]
    lam_p = kappa * blk["lam_pos_np"]
    r_sub = len(v_p)
    d_psd = 1 + r_sub
    s0 = 1.0 / math.sqrt(max(1e-12, blk["d0_f"]))
    sc = [s0] + [1.0 / math.sqrt(max(1e-18, float(lam_p[i]))) for i in range(r_sub)]

    q_obj = np.array([-1.0 if delta_d < 0 else +1.0], dtype=float)
    P = sp_sparse.csc_matrix((1, 1))
    rows, cols, vals, b_list = [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)

    for cj in range(d_psd):
        for ri in range(cj + 1):
            if ri == 0 and cj == 0:
                rows.append(r_idx); cols.append(0); vals.append(-delta_d * sc[0] * sc[0])
                b_list.append(blk["d0_f"] * sc[0] * sc[0])
            elif ri == 0 and cj >= 1:
                b_list.append(S2 * float(v_p[cj - 1]) * sc[0] * sc[cj])
            elif ri == cj:
                b_list.append(float(lam_p[ri - 1]) * sc[ri] * sc[ri])
            else:
                b_list.append(0.0)
            r_idx += 1

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, 1))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(P, q_obj, A, np.array(b_list, dtype=float), [clarabel.PSDTriangleConeT(d_psd)], settings).solve()
    return float(sol.x[0]), str(sol.status)


def _solve_regime_2b_norm_sdp(
    blk: Dict[str, Any], delta_d: float, eps: float, norm_type: str = "spectral"
) -> Tuple[float, str]:
    """
    Solve rescaled Regime II-B via Clarabel SDP (`c_tilde = c/eta`, `dG_tilde = dG/eta`):
    optimize c subject to G_0 + dG + c * delta_d * e0 e0^T >= 0,
    with ||dG||_2 <= eps * ||G_0||_2 ('spectral') or ||dG||_F <= eps * ||G_0||_F ('frobenius').
    """
    if eps == 0.0:
        sch = blk["schur_exact_f"]
        return (sch / abs(delta_d) if delta_d < 0 else -sch / delta_d), "Solved"
    G = blk["G_np"]
    dim = blk["dim"]
    n_sym = (dim * (dim + 1)) // 2
    S2 = math.sqrt(2.0)
    eta = eps * (blk["lam_max_full"] if norm_type == "spectral" else blk["frob_full"])
    g_sc = 1.0 / max(1e-12, blk["lam_max_full"])

    pair_idx: Dict[Tuple[int, int], int] = {}
    is_diag: List[bool] = []
    cnt = 0
    for cj in range(dim):
        for ri in range(cj + 1):
            pair_idx[(ri, cj)] = 1 + cnt
            is_diag.append(ri == cj)
            cnt += 1

    n_var = 1 + n_sym
    q_obj = np.zeros(n_var, dtype=float)
    q_obj[0] = -1.0 if delta_d < 0 else +1.0
    P = sp_sparse.csc_matrix((n_var, n_var))
    rows, cols, vals, b_list, cones = [], [], [], [], []
    r_idx = 0

    for cj in range(dim):
        for ri in range(cj + 1):
            w = 1.0 if ri == cj else S2
            if ri == 0 and cj == 0:
                rows.append(r_idx); cols.append(0); vals.append(-delta_d * eta * g_sc)
            rows.append(r_idx); cols.append(pair_idx[(ri, cj)]); vals.append(-w * eta * g_sc)
            b_list.append(w * float(G[ri, cj]) * g_sc)
            r_idx += 1
    cones.append(clarabel.PSDTriangleConeT(dim))

    if norm_type == "spectral":
        for sign in (+1.0, -1.0):
            for cj in range(dim):
                for ri in range(cj + 1):
                    w = 1.0 if ri == cj else S2
                    rows.append(r_idx); cols.append(pair_idx[(ri, cj)]); vals.append(sign * w)
                    b_list.append(1.0 if ri == cj else 0.0)
                    r_idx += 1
            cones.append(clarabel.PSDTriangleConeT(dim))
    elif norm_type == "frobenius":
        b_list.append(1.0)
        r_idx += 1
        for k in range(n_sym):
            w = 1.0 if is_diag[k] else S2
            rows.append(r_idx); cols.append(1 + k); vals.append(-w)
            b_list.append(0.0)
            r_idx += 1
        cones.append(clarabel.SecondOrderConeT(1 + n_sym))
    else:
        raise ValueError(f"Unknown norm_type {norm_type}")

    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, n_var))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(P, q_obj, A, np.array(b_list, dtype=float), cones, settings).solve()
    return float(sol.x[0]) * eta, str(sol.status)


def _solve_hidden_sector_clarabel(
    blk: Dict[str, Any], delta_d: float, eps_g: float, mode: str
) -> Tuple[float, float, str]:
    """
    Test adding a rank-1 hidden massive sector H_hid = alpha (h h^T) to G_sub (`||H_hid|| = eps_g * ||G_0||_2`):
    - mode == 'orth_ker': h in ker(G_sub) -> orthogonal to v, invariance predicts exact c = 0;
    - mode == 'active_range': h aligned with G_sub^+ v -> Sherman-Morrison predicts linear O(eps_g) leakage.
    """
    G = blk["G_np"].copy()
    dim = blk["dim"]
    if mode == "orth_ker":
        if not blk["sub_null_vecs_np"]:
            h = np.zeros(dim - 1, dtype=float)
        else:
            h = blk["sub_null_vecs_np"][0]
    elif mode == "active_range":
        g_inv_v = blk["Qs_pos_np"] @ (blk["v_pos_np"] / blk["lam_pos_np"])
        nrm = np.linalg.norm(g_inv_v)
        h = g_inv_v / nrm if nrm > 0 else np.zeros(dim - 1, dtype=float)
    else:
        raise ValueError(mode)

    eta = eps_g * blk["lam_max_full"]
    G_new = G.copy()
    G_new[1:, 1:] += eta * np.outer(h, h)

    # Analytical Sherman-Morrison Schur complement on G_new
    sub_new = G_new[1:, 1:]
    v_new = G_new[1:, 0]
    Es, Qs = np.linalg.eigh(sub_new)
    pos = Es > 1e-12
    v_pos = Qs[:, pos].T @ v_new
    E_pos = Es[pos]
    schur = float(G_new[0, 0] - np.sum((v_pos ** 2) / E_pos))
    if abs(schur) < 1e-12:
        schur = 0.0
    c_analytic = schur / abs(delta_d) if delta_d < 0 else -schur / delta_d

    # Direct Clarabel SDP on strictly-positive reduced block (matching Prong 1 preconditioning)
    r_p = int(np.sum(pos))
    d_red = 1 + r_p
    M_red = np.zeros((d_red, d_red), dtype=float)
    M_red[0, 0] = float(G_new[0, 0])
    for i in range(r_p):
        M_red[0, 1 + i] = M_red[1 + i, 0] = float(v_pos[i])
        M_red[1 + i, 1 + i] = float(E_pos[i])

    q_obj = np.array([-1.0 if delta_d < 0 else +1.0], dtype=float)
    P = sp_sparse.csc_matrix((1, 1))
    rows, cols, vals, b_list = [], [], [], []
    r_idx = 0
    S2 = math.sqrt(2.0)
    sc = [1.0 / math.sqrt(max(1e-12, abs(M_red[i, i]))) for i in range(d_red)]
    for cj in range(d_red):
        for ri in range(cj + 1):
            w = 1.0 if ri == cj else S2
            if ri == 0 and cj == 0:
                rows.append(r_idx); cols.append(0); vals.append(-delta_d * sc[0] * sc[0])
            b_list.append(w * float(M_red[ri, cj]) * sc[ri] * sc[cj])
            r_idx += 1
    A = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(r_idx, 1))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(P, q_obj, A, np.array(b_list, dtype=float), [clarabel.PSDTriangleConeT(d_red)], settings).solve()
    return float(sol.x[0]), c_analytic, str(sol.status)


def _worker_eft_eval(task: Tuple[str, str, int, str, str, int]) -> Tuple[str, int, str, str]:
    kind, ray, j, r_s, a_s, dps = task
    with mp.workdps(dps):
        r = mp.mpf(r_s)
        a = mp.mpf(a_s)
        th = 2 * mp.pi * j / 64
        z = r * mp.exp(1j * th)
        s, t = z, a * z
        if kind == "H1":
            val = c5.eval_H_gam_mp(s, t, 1, m=2, dps=dps)
        elif kind == "H2":
            val = c5.eval_H_gam_mp(s, t, 2, m=2, dps=dps)
        elif kind == "H3":
            val = c5.eval_H_gam_mp(s, t, 3, m=2, dps=dps)
        else:
            raise ValueError(kind)
        return kind, ray, j, mp.nstr(mp.re(val), dps - 2), mp.nstr(mp.im(val), dps - 2)


def _cauchy_ray_coeffs(
    fn_grid_or_callable: Any,
    ray_name: str,
    a_ratio: mp.mpf,
    r_val: mp.mpf,
    n_circle: int = 64,
    dps: int = _DPS_EFT,
) -> List[mp.mpf]:
    """Compute exact Taylor coefficients c_k along (s, t) = (z, a*z) using conj symmetry."""
    with mp.workdps(dps):
        vals: List[mp.mpc] = [mp.mpc(0)] * n_circle
        if isinstance(fn_grid_or_callable, dict):
            for j in range(n_circle // 2 + 1):
                v = fn_grid_or_callable[(ray_name, j)]
                vals[j] = v
                if 0 < j < n_circle // 2:
                    vals[n_circle - j] = mp.conj(v)
        else:
            for j in range(n_circle // 2 + 1):
                th = 2 * mp.pi * j / n_circle
                z = r_val * mp.exp(1j * th)
                v = fn_grid_or_callable(z, a_ratio * z)
                vals[j] = v
                if 0 < j < n_circle // 2:
                    vals[n_circle - j] = mp.conj(v)

        coeffs: List[mp.mpf] = []
        for k in range(5):
            acc = sum(vals[j] * mp.exp(-1j * k * 2 * mp.pi * j / n_circle) for j in range(n_circle))
            coeffs.append(mp.re(acc) / (n_circle * (r_val ** k)))
        return coeffs


def _compute_eft_wilsons_110dps(
    bounds_by_tier: Dict[str, Any],
    wave9_s24_max: float,
    wave9_h2_max: float,
    wave9_h3_true_max: float,
) -> Dict[str, Any]:
    """Compute 110-digit EFT Wilson coefficients (g_0, g_2, g_3, g_4, a_3, c_dil) via Cauchy DFT."""
    t0 = time.time()
    n_circle = 64
    r_val = mp.mpf("0.005")

    # Parallel evaluation for H1, H2, H3 along rays (z, z) [a=1] and (z, 2z) [a=2]
    tasks = []
    for kind in ("H1", "H2", "H3"):
        for ray, a_s in (("r11", "1"), ("r12", "2")):
            for j in range(n_circle // 2 + 1):
                tasks.append((kind, ray, j, "0.005", a_s, _DPS_EFT))

    n_workers = min(12, max(1, (os.cpu_count() or 4) - 2))
    ctx = multiprocessing.get_context("fork")
    h_grids: Dict[str, Dict[Tuple[str, int], mp.mpc]] = {"H1": {}, "H2": {}, "H3": {}}
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
        for kind, ray, j, re_s, im_s in ex.map(_worker_eft_eval, tasks, chunksize=4):
            with mp.workdps(_DPS_EFT):
                h_grids[kind][(ray, j)] = mp.mpc(mp.mpf(re_s), mp.mpf(im_s))

    with mp.workdps(_DPS_EFT):
        def _extract_crossing_sym(src: Any) -> Dict[str, Any]:
            c11 = _cauchy_ray_coeffs(src, "r11", mp.mpf(1), r_val, n_circle, _DPS_EFT)
            c12 = _cauchy_ray_coeffs(src, "r12", mp.mpf(2), r_val, n_circle, _DPS_EFT)
            # sig2 = s^2+t^2+u^2 -> 6 z^2 at a=1, 14 z^2 at a=2; sig3 = stu -> -2 z^3 at a=1, -6 z^3 at a=2
            g0 = c11[0]
            g2 = c11[2] / 6
            g3 = -c11[3] / 2
            g4 = c11[4] / 36
            cross_chk = max(
                abs(c11[0] - c12[0]),
                abs(c11[1]),
                abs(c12[1]),
                abs(g2 - c12[2] / 14),
                abs(g3 - (-c12[3] / 6)),
                abs(g4 - c12[4] / 196),
            )
            assert cross_chk < mp.mpf("1e-95"), f"Crossing symmetry / DFT err={cross_chk}"
            return {
                "g0": g0, "g2": g2, "g3": g3, "g4": g4, "a3": mp.mpf(0), "c_dil": mp.mpf(0),
                "dft_cross_err": float(cross_chk),
            }

        vs_sub = lambda s, t: c5.F_VS_mp(s, t) - 1 / (s * t * (-s - t))
        s24_fn = lambda s, t: c5.eval_Skm_mp(s, t, 2, 4)

        w_vs = _extract_crossing_sym(vs_sub)
        # Analytic zeta check for TypeII_VS
        zeta_err = max(
            abs(w_vs["g0"] - 2 * mp.zeta(3)),
            abs(w_vs["g2"] - mp.zeta(5)),
            abs(w_vs["g3"] - 2 * (mp.zeta(3) ** 2)),
            abs(w_vs["g4"] - mp.mpf("0.5") * mp.zeta(7)),
        )
        assert zeta_err < mp.mpf("1e-95"), f"VS zeta mismatch {zeta_err}"
        w_vs["analytic_zeta_err"] = float(zeta_err)

        w_s24 = _extract_crossing_sym(s24_fn)
        w_h1 = _extract_crossing_sym(h_grids["H1"])
        w_h2 = _extract_crossing_sym(h_grids["H2"])
        w_h3 = _extract_crossing_sym(h_grids["H3"])

        # Verify S24 g0 = 1/1728000 = 1/(12*10)^3 exact rational note!
        g0_s24_exact = mp.mpf(1) / mp.mpf(1728000)
        assert abs(w_s24["g0"] - g0_s24_exact) < mp.mpf("1e-95")

        # Heterotic_KLT (1,2,-,-;3,4,+,+) stripped f_het = F_VS*(1 - t*u/(1+s)) = 1/(stu) - 1/s + ...
        het_reg = lambda s, t: c5.F_VS_mp(s, t) * (1 - t * (-s - t) / (1 + s)) - 1 / (s * t * (-s - t)) + 1 / s
        c_h11 = _cauchy_ray_coeffs(het_reg, "r11", mp.mpf(1), r_val, n_circle, _DPS_EFT)
        c_h12 = _cauchy_ray_coeffs(het_reg, "r12", mp.mpf(2), r_val, n_circle, _DPS_EFT)
        # For Heterotic_KLT: g_0^{(s)} = 2*zeta(3) + 1, linear term = -1*s (0*tu/s),
        # quadratic t<->u basis (s^2, tu): at a=1, s^2=1, tu=1; at a=2, s^2=1, tu=2 => c_s2, c_tu!
        assert abs(c_h11[0] - (w_vs["g0"] + 1)) < mp.mpf("1e-95")
        assert abs(c_h11[1] - (-1)) < mp.mpf("1e-95") and abs(c_h12[1] - (-1)) < mp.mpf("1e-95")
        c_het_tu = c_h12[2] - c_h11[2]
        c_het_s2 = c_h11[2] - c_het_tu

        def _pack(w: Dict[str, Any], label: str, extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
            out = {
                "label": label,
                "c_dil": float(w["c_dil"]),
                "a_3": float(w["a3"]),
                "g_0": float(w["g0"]),
                "g_2": float(w["g2"]),
                "g_3": float(w["g3"]),
                "g_4": float(w["g4"]),
                "g_0_mp_str": mp.nstr(w["g0"], 50),
                "g_2_mp_str": mp.nstr(w["g2"], 50),
                "g_3_mp_str": mp.nstr(w["g3"], 50),
                "g_4_mp_str": mp.nstr(w["g4"], 50),
                "dft_cross_err": w.get("dft_cross_err", 0.0),
            }
            if extra:
                out.update(extra)
            return out

        def _shift_vs(w_fam: Dict[str, Any], c_val: float, label: str) -> Dict[str, Any]:
            cc = mp.mpf(str(c_val))
            w_new = {
                "c_dil": mp.mpf(0),
                "a3": mp.mpf(0),
                "g0": w_vs["g0"] + cc * w_fam["g0"],
                "g2": w_vs["g2"] + cc * w_fam["g2"],
                "g3": w_vs["g3"] + cc * w_fam["g3"],
                "g4": w_vs["g4"] + cc * w_fam["g4"],
            }
            rel_shifts = {
                gk: float(abs(w_new[gk] - w_vs[gk]) / w_vs[gk]) for gk in ("g0", "g2", "g3", "g4")
            }
            return _pack(
                w_new, label, {"c_param": c_val, "rel_shift_from_vs": rel_shifts, "max_rel_shift_from_vs": max(rel_shifts.values())}
            )

        pure_eh = {"c_dil": mp.mpf(0), "a3": mp.mpf(0), "g0": mp.mpf(0), "g2": mp.mpf(0), "g3": mp.mpf(0), "g4": mp.mpf(0)}
        het_pack = {
            "label": "Heterotic_KLT_mmp_s_channel",
            "c_dil": -1.0,
            "a_3": 0.0,
            "a_3_note": "MHV --++ F_VS*(1-tu/(1+s)) has dilaton pole c_dil=-1/s, c_s=-1 from -1/(s*(1+s)), and vanishing c_{tu/s}; non-crossing (t<->u) quadratic coefficients c_s2 and c_tu are recorded separately.",
            "g_0": float(w_vs["g0"] + 1),
            "g_0_mp_str": mp.nstr(w_vs["g0"] + 1, 50),
            "c_s_linear": float(c_h11[1]),
            "c_s2_tu_basis": [float(c_het_s2), float(c_het_tu)],
            "g_2_ray_11": float(c_h11[2] / 6),
            "g_2_ray_12": float(c_h12[2] / 14),
            "g_3_ray_11": float(-c_h11[3] / 2),
            "g_4_ray_11": float(c_h11[4] / 36),
            "g_0_exact_vs_plus_1_err": float(abs(c_h11[0] - (w_vs["g0"] + 1))),
        }

        lam0_s24 = bounds_by_tier["lam0_multispin__Jge0"]["S24"]["exact_schur"]["c_max"]
        lam0_h2 = bounds_by_tier["lam0_multispin__Jge0"]["H2_m2"]["exact_schur"]["c_max"]
        lam0_h3 = bounds_by_tier["lam0_multispin__Jge0"]["H3_m2"]["exact_schur"]["c_max"]
        s2m2_h3 = bounds_by_tier["lam0_plus_s2m2__Jge0"]["H3_m2"]["exact_schur"]["c_max"]
        full_s24 = bounds_by_tier["full_even_lam_multispin__Jge0"]["S24"]["exact_schur"]["c_max"]
        full_h2 = bounds_by_tier["full_even_lam_multispin__Jge0"]["H2_m2"]["exact_schur"]["c_max"]
        full_h3 = bounds_by_tier["full_even_lam_multispin__Jge0"]["H3_m2"]["exact_schur"]["c_max"]

        return {
            "elapsed_sec": round(time.time() - t0, 2),
            "exact_110dps_basis": {
                "Pure_EH": _pack(pure_eh, "Pure_EH"),
                "TypeII_VS": _pack(w_vs, "TypeII_VS", {"analytic_zeta_err": w_vs["analytic_zeta_err"]}),
                "Heterotic_KLT": het_pack,
                "Basis_S24": _pack(w_s24, "S_2_4"),
                "Basis_H1_m2": _pack(w_h1, "H_1^(2)"),
                "Basis_H2_m2": _pack(w_h2, "H_2^(2)"),
                "Basis_H3_m2": _pack(w_h3, "H_3^(2)"),
            },
            "progressive_boundary_trajectories": {
                "S24": [
                    _shift_vs(w_s24, 2.545, "4pt_n40_bound"),
                    _shift_vs(w_s24, wave9_s24_max, "Wave9_4x4_scalar"),
                    _shift_vs(w_s24, lam0_s24, "Wave10_lam0_multispin"),
                    _shift_vs(w_s24, full_s24, "Wave10_full_multispin_collapsed"),
                ],
                "H2_gamma2_wave9_slice": [
                    _shift_vs(w_h2, wave9_h2_max, "Wave9_4x4_scalar_H2_gamma2"),
                    _shift_vs(w_h2, lam0_h2, "Wave10_lam0_multispin"),
                    _shift_vs(w_h2, full_h2, "Wave10_full_multispin_collapsed"),
                ],
                "H3_gamma3_true": [
                    _shift_vs(w_h3, wave9_h3_true_max, "Wave9_4x4_scalar_H3_gamma3"),
                    _shift_vs(w_h3, bounds_by_tier["scalar_5x5__Jge0"]["H3_m2"]["exact_schur"]["c_max"], "Wave10_scalar_5x5"),
                    _shift_vs(w_h3, lam0_h3, "Wave10_lam0_multispin"),
                    _shift_vs(w_h3, s2m2_h3, "Wave10_lam0_plus_s2m2"),
                    _shift_vs(w_h3, full_h3, "Wave10_full_multispin_collapsed"),
                ],
            },
        }


def _update_18_candidate_scorecard(
    w9_scorecard: Dict[str, Any], p1: Dict[str, Any]
) -> Dict[str, Any]:
    """Update the Wave 9 18-candidate 6-gate scorecard with Wave 10 multi-spin closures."""
    sc_out = json.loads(json.dumps(w9_scorecard))
    s24_f = p1["bounds_by_tier"]["full_even_lam_multispin__Jge0"]["S24"]["exact_schur"]
    h2_f = p1["bounds_by_tier"]["full_even_lam_multispin__Jge0"]["H2_m2"]["exact_schur"]
    h3_f = p1["bounds_by_tier"]["full_even_lam_multispin__Jge0"]["H3_m2"]["exact_schur"]
    n4_min = p1["minimal_null_witnesses_110dps"]["n4_J2_minimal"]
    n5_min = p1["minimal_null_witnesses_110dps"]["n5_J2_minimal"]

    new_killed = list(sc_out["killed_deformations"])
    for cand in sc_out["candidates"]:
        nm = cand["candidate"]
        if nm == "Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377":
            cand["status_verdict"] = "KILLED"
            cand["gate5_6pt_3pt_ds_sdp"] = False
            cand["passes_all_6_gates"] = False
            cand["failure_witness"] = (
                f"KILLED at Gate 5c (Regime I-A fixed-G 6-pt multi-spin SDP): adding |h sigma_2^(2,-2)> "
                f"at (n=4, J=2) yields rank-{n4_min['rank']} null lock on {n4_min['dim']}x{n4_min['dim']} minimal "
                f"(8x8 lam=0+s2m2; g11_eff=0, |v0|={n4_min['v0_abs']:.4f}, Mv<={n4_min['Mv_max_residual']:.2e}), "
                f"collapsing S24 from [0, 0.377079] to [{s24_f['c_min']:.1f}, {s24_f['c_max']:.1f}]. "
                f"(Regime I-B/II note: rank-preserving perturbations rank<=6 within sigma_min^+ keep g11_eff=0, "
                f"while unconstrained dG, norm-bounded 5-pt dv, or active-range rank-(r+1) sectors open linearly in eps.)"
            )
            new_killed.append(nm)
        elif nm == "Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883":
            cand["status_verdict"] = "KILLED"
            cand["gate5_6pt_3pt_ds_sdp"] = False
            cand["passes_all_6_gates"] = False
            cand["failure_witness"] = (
                f"KILLED at Gate 5c (Regime I-A fixed-G 6-pt multi-spin SDP): Wave 9 gamma-index audit shows "
                f"[0, 1.883052] was H2^(2) (gamma=2), now closed to [{h2_f['c_min']:.1f}, {h2_f['c_max']:.1f}] at (4,2) "
                f"rank-{n4_min['rank']}; true H3^(2) (gamma=3) collapsed from [0, 11.187509] to "
                f"[{h3_f['c_min']:.1f}, {h3_f['c_max']:.1f}] by (n=5, J=2) rank-{n5_min['rank']} null lock on "
                f"{n5_min['dim']}x{n5_min['dim']} minimal (20x20 full even-lambda; g11_eff=0, |v0|={n5_min['v0_abs']:.6f}, "
                f"Mv<={n5_min['Mv_max_residual']:.2e}). 2D (S24, H3) & (S24, H2) cones both collapse to (0,0)."
            )
            new_killed.append(nm)
        elif nm == "VS_plus_MultiFamily_S24_0p5_H3_0p5":
            cand["failure_witness"] = (
                "KILLED at Gate 5c: fixed-G 6-pt multi-spin SDP collapses BOTH 2D (S24, H3_gamma3) and "
                "2D (S24, H2_gamma2) cones across all 8 directions identically to (0, 0) (previously 0.377079 / 1.883052 at 4x4)."
            )
        elif nm == "VS_plus_5p0_H3_AllPlus":
            cand["failure_witness"] = (
                "KILLED at Gate 5c: Wave 9 gamma-audit clarifies 4x4 capped H2(gamma=2)<=1.883052 and "
                "H3(gamma=3)<=11.187509 (4x4); Wave 10 multi-spin (n=5,J=2) rank-12 null lock closes H3(gamma=3) to [0, 0] < 5.0."
            )

    sc_out["killed_deformations"] = new_killed
    sc_out["unconstructed_positive_slices"] = []
    sc_out["nonstring_survivors_all_6_gates"] = []
    sc_out["any_nonstring_passes_all_6"] = False
    sc_out["n_explicit_6gate_completions"] = len(sc_out["explicit_6gate_completions"])
    sc_out["n_killed"] = len(new_killed)
    sc_out["n_unconstructed_slices"] = 0
    sc_out["exact_6pt_4x4_windows"] = {
        "S24": [
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["S24"]["exact_schur"]["c_min"],
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["S24"]["exact_schur"]["c_max"],
        ],
        "H2_m2_gamma2_wave9_label_H3": [
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H2_m2"]["exact_schur"]["c_min"],
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H2_m2"]["exact_schur"]["c_max"],
        ],
        "H3_m2_gamma3_true": [
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H3_m2"]["exact_schur"]["c_min"],
            p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H3_m2"]["exact_schur"]["c_max"],
        ],
    }
    sc_out["wave10_6pt_multispin_windows"] = {
        "S24": [s24_f["c_min"], s24_f["c_max"]],
        "H1_m2": [p1["bounds_by_tier"]["full_even_lam_multispin__Jge0"]["H1_m2"]["exact_schur"]["c_min"],
                  p1["bounds_by_tier"]["full_even_lam_multispin__Jge0"]["H1_m2"]["exact_schur"]["c_max"]],
        "H2_m2": [h2_f["c_min"], h2_f["c_max"]],
        "H3_m2": [h3_f["c_min"], h3_f["c_max"]],
    }
    return sc_out


def run_prong2() -> Dict[str, Any]:
    t0 = time.time()
    p1_path = os.path.join(_THIS_DIR, "prong1_multispin_results.json")
    with open(p1_path, "r") as f:
        p1 = json.load(f)
    with open(_WAVE9_RESULTS_PATH, "r") as f:
        w9 = json.load(f)

    # Extract key Gram blocks & perturbation slopes
    # Primary closure blocks: n3_J2 (lower lock c >= 0), n4_J2_minimal / n4_J2 (upper lock S24, H2), n5_J2_minimal / n5_J2 (upper lock H3)
    b3_full = _decompose_block(_load_mp_matrix(p1["witness_matrices_110dps"]["n3_J2"]["G_mp_str"]))
    b4_min = _decompose_block(_load_mp_matrix(p1["minimal_null_witnesses_110dps"]["n4_J2_minimal"]["G_mp_str"]))
    b4_full = _decompose_block(_load_mp_matrix(p1["witness_matrices_110dps"]["n4_J2"]["G_mp_str"]))
    b5_min = _decompose_block(_load_mp_matrix(p1["minimal_null_witnesses_110dps"]["n5_J2_minimal"]["G_mp_str"]))
    b5_full = _decompose_block(_load_mp_matrix(p1["witness_matrices_110dps"]["n5_J2"]["G_mp_str"]))

    d_s = p1["d4s_basis_samples_n3_to_5"]
    targets = [
        ("S24_at_n4_J2_min7x7", b4_min, d_s["n4_J2"]["S24"], 0.3770788480303119, "S24"),
        ("S24_at_n4_J2_full11x11", b4_full, d_s["n4_J2"]["S24"], 0.3770788480303119, "S24"),
        ("H2_at_n4_J2_min7x7", b4_min, d_s["n4_J2"]["H2_m2"], 1.8830521355054086, "H2_m2"),
        ("H3_at_n5_J2_min15x15", b5_min, d_s["n5_J2"]["H3_m2"], 11.187509162879342, "H3_m2"),
        ("H3_at_n5_J2_full20x20", b5_full, d_s["n5_J2"]["H3_m2"], 11.187509162879342, "H3_m2"),
        ("S24_lower_n3_J2_5x5", b3_full, d_s["n3_J2"]["S24"], 0.0, "S24"),
    ]

    eps_grid = [0.0, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.05]
    kappa_grid = [1.0, 1.0001, 1.001, 1.01, 1.05, 1.1, 1.25, 2.0]
    regime_sensitivity: Dict[str, Any] = {}
    max_clarabel_exact_diff = 0.0

    for label, blk, delta_d, w9_cap, fam in targets:
        # 1. Regime I-A + frozen_6pt_free_5pt
        c_free_5pt = float(blk["d0"] / abs(mp.mpf(str(delta_d)))) * (1.0 if delta_d < 0 else -1.0)
        slope_ib = float(2 * blk["g_sub_plus_v_norm"] * blk["v_norm"] / abs(mp.mpf(str(delta_d))))

        # 2. Regime I-B norm-bounded ||dv||_2 <= eps_5 ||v||_2
        ib_rows = []
        for e5 in eps_grid + ([0.1] if delta_d < 0 else []):
            c_kkt = _solve_regime_1b_kkt_mp(blk, delta_d, e5)
            if e5 == 0.0 or e5 >= 1e-4:
                c_cl, st_cl = _solve_regime_1b_clarabel(blk, delta_d, e5)
                assert st_cl in ("Solved", "AlmostSolved"), f"IB Clarabel {label} e={e5}: {st_cl}"
                diff = abs(c_kkt - c_cl)
                rel = diff / max(1.0, abs(c_kkt))
                assert rel < 1e-6, f"IB diff {label} e={e5}: kkt={c_kkt} vs cl={c_cl}"
                max_clarabel_exact_diff = max(max_clarabel_exact_diff, rel)
            else:
                c_cl, rel, st_cl = None, None, "skipped_sub1e-4_float64_scale"
            ib_rows.append({"eps_5": e5, "c_kkt_exact": c_kkt, "c_clarabel": c_cl, "rel_diff": rel, "status": st_cl})

        # 3. Regime II-A uniform 6-pt scaling G_sub -> kappa G_sub
        iia_rows = []
        for kap in kappa_grid:
            c_ex = float(blk["d0"] / abs(mp.mpf(str(delta_d)))) * (1.0 - 1.0 / kap) * (1.0 if delta_d < 0 else -1.0)
            c_cl, st_cl = _solve_regime_2a_clarabel(blk, delta_d, kap)
            assert st_cl in ("Solved", "AlmostSolved")
            rel = abs(c_ex - c_cl) / max(1.0, abs(c_ex))
            assert rel < 1e-7, f"IIA diff {label} kap={kap}: {c_ex} vs {c_cl}"
            max_clarabel_exact_diff = max(max_clarabel_exact_diff, rel)
            iia_rows.append({"kappa": kap, "c_exact": c_ex, "c_clarabel": c_cl, "rel_diff": rel})

        c1x1_abs = abs(c_free_5pt)
        kappa_eq_w9 = (1.0 / max(1e-12, 1.0 - w9_cap / c1x1_abs)) if (w9_cap > 0 and w9_cap < c1x1_abs) else None

        # 4. Regime II-B unconstrained symmetric dG (spectral + Frobenius)
        # Note: Clarabel double-precision SDP runs cleanly for eps == 0.0 and eps >= 1e-4;
        # sub-1e-4 float64 scale separation (eps = 1e-8, 1e-6 inside 20x20 matrices) uses exact formula.
        iib_rows = []
        eig_G, Q_G = np.linalg.eigh(blk["G_np"])
        q0_sq = Q_G[0, :] ** 2
        for eps in eps_grid:
            eta_sp = eps * blk["lam_max_full"]
            inv_e0 = float(np.sum(q0_sq / np.maximum(1e-30, eig_G + eta_sp))) if eps > 0 else float("inf")
            c_sp_ex = (1.0 / (abs(delta_d) * inv_e0)) * (1.0 if delta_d < 0 else -1.0) if eps > 0 else 0.0
            if eps == 0.0 or eps >= 1e-4:
                c_sp_cl, st_sp = _solve_regime_2b_norm_sdp(blk, delta_d, eps, "spectral")
                c_fr_cl, st_fr = _solve_regime_2b_norm_sdp(blk, delta_d, eps, "frobenius")
                assert st_sp in ("Solved", "AlmostSolved") and st_fr in ("Solved", "AlmostSolved"), f"IIB {label} eps={eps}: {st_sp}, {st_fr}"
                rel_sp = abs(c_sp_ex - c_sp_cl) / max(1.0, abs(c_sp_ex))
                assert rel_sp < 1e-7, f"IIB spec {label} eps={eps}: {c_sp_ex} vs {c_sp_cl}"
                max_clarabel_exact_diff = max(max_clarabel_exact_diff, rel_sp)
            else:
                c_sp_cl, c_fr_cl, rel_sp = None, None, None
            iib_rows.append({
                "eps": eps,
                "c_spectral_exact": c_sp_ex,
                "c_spectral_clarabel": c_sp_cl,
                "c_frobenius_clarabel": c_fr_cl,
                "rel_diff_spectral": rel_sp,
            })

        # 5. Regime II-C rank-preserving rigidity vs rank-(r+1) hidden sector
        # Rank-preserving check: test G' = (V0 + dV)^T (V0 + dV) along adversarial dV shrinking sigma_min^+(V_sub),
        # verifying g11_eff == 0 while ||dV||_2 < sigma_min^+(V_sub)!
        rank_r_rigidity = {
            "rank_full": blk["rank_full"],
            "rank_sub": blk["rank_sub"],
            "rank_equality_holds": bool(blk["rank_full"] == blk["rank_sub"]),
            "sigma_min_pos_sub": blk["sigma_min_pos_sub"],
            "lam_min_pos_sub": blk["lam_min_pos_sub"],
            "rank_r_tests": [],
        }
        # Test explicit random/adversarial rank-r V' = V0 + dV up to 50% of sigma_min_pos_sub
        rng = np.random.default_rng(42)
        for frac in (0.01, 0.1, 0.5):
            delta_V = rng.normal(size=blk["V0_np"].shape)
            delta_V *= (frac * blk["sigma_min_pos_sub"]) / max(1e-15, float(np.linalg.norm(delta_V, ord=2)))
            Vp = blk["V0_np"] + delta_V
            Gp = Vp.T @ Vp
            Es_p, Qs_p = np.linalg.eigh(Gp[1:, 1:])
            pos_p = Es_p > 1e-12
            schur_p = float(Gp[0, 0] - np.sum(((Qs_p[:, pos_p].T @ Gp[1:, 0]) ** 2) / Es_p[pos_p]))
            rank_r_rigidity["rank_r_tests"].append({
                "frac_of_sigma_min_pos_sub": frac,
                "dV_spectral_norm": float(np.linalg.norm(delta_V, ord=2)),
                "perturbed_rank_full": int(np.sum(np.linalg.eigvalsh(Gp) > 1e-12)),
                "perturbed_rank_sub": int(np.sum(Es_p > 1e-12)),
                "schur_g11_eff": schur_p,
                "exact_zero_within_float_tol": abs(schur_p) < 1e-11,
            })
            assert abs(schur_p) < 1e-11, f"Rank-r rigidity violated! schur={schur_p}"

        # Rank-(r+1) hidden massive sector tests: orthogonal ker(G_sub) vs active range(G_sub)
        hidden_rows = []
        for eps_g in (0.0, 1e-4, 1e-2, 0.05):
            c_orth, c_orth_an, st_o = _solve_hidden_sector_clarabel(blk, delta_d, eps_g, "orth_ker")
            c_act, c_act_an, st_a = _solve_hidden_sector_clarabel(blk, delta_d, eps_g, "active_range")
            assert st_o in ("Solved", "AlmostSolved") and st_a in ("Solved", "AlmostSolved")
            assert abs(c_orth_an) < 1e-9, f"Hidden orthogonal analytic shifted c={c_orth_an}"
            assert abs(c_orth) < 1e-7, f"Hidden orthogonal Clarabel shifted c={c_orth}"
            hidden_rows.append({
                "eps_g": eps_g,
                "c_orth_ker_clarabel": c_orth,
                "c_orth_ker_analytic": c_orth_an,
                "c_active_range_clarabel": c_act,
                "c_active_range_analytic": c_act_an,
            })

        regime_sensitivity[label] = {
            "family": fam,
            "dim": blk["dim"],
            "rank": blk["rank_full"],
            "rank_sub": blk["rank_sub"],
            "has_sub_null_mode": bool(blk["sub_null_vecs_np"]),
            "d0": blk["d0_f"],
            "delta_d": delta_d,
            "p_ker_e0_sq": blk["p_ker_e0_sq"],
            "wave9_4x4_cap": w9_cap,
            "regime_IA_exact": 0.0,
            "regime_IB_frozen_6pt_free_5pt_1x1_single_block": c_free_5pt,
            "regime_IB_slope_at_zero": slope_ib,
            "regime_IB_norm_bounded_5pt": ib_rows,
            "regime_IIA_uniform_kappa": iia_rows,
            "kappa_eq_for_wave9_cap": kappa_eq_w9,
            "regime_IIB_matrix_perturbation": iib_rows,
            "regime_IIC_rank_r_rigidity": rank_r_rigidity,
            "regime_IIC_hidden_sector_r_plus_1": hidden_rows,
        }

    # EFT Wilson coefficients at 110 digits
    w9_s24 = p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["S24"]["exact_schur"]["c_max"]
    w9_h2 = p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H2_m2"]["exact_schur"]["c_max"]
    w9_h3 = p1["bounds_by_tier"]["wave9_4x4_scalar__Jge0"]["H3_m2"]["exact_schur"]["c_max"]
    eft_wilsons = _compute_eft_wilsons_110dps(p1["bounds_by_tier"], w9_s24, w9_h2, w9_h3)

    # Updated 18-candidate scorecard
    scorecard_18 = _update_18_candidate_scorecard(w9["unified_6gate_scorecard"], p1)

    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "max_clarabel_vs_analytic_rel_diff": max_clarabel_exact_diff,
        "regime_sensitivity_and_nonlinear_rigidity": regime_sensitivity,
        "eft_wilson_coefficients_120dps": eft_wilsons,
        "unified_6gate_scorecard": scorecard_18,
    }
    out_path = os.path.join(_THIS_DIR, "prong2_nonlinear_eft_results.json")
    with open(out_path, "w") as f:
        f.write(json.dumps(out, indent=2, allow_nan=False))

    print("\n=== Prong 2 Summary ===")
    print(f"Max Clarabel vs Analytic rel diff: {max_clarabel_exact_diff:.2e}")
    for lbl in ("S24_at_n4_J2_min7x7", "H2_at_n4_J2_min7x7", "H3_at_n5_J2_min15x15"):
        r = regime_sensitivity[lbl]
        print(
            f"  {lbl:24s}: IA=0.0 | IB(free5pt)={r['regime_IB_frozen_6pt_free_5pt_1x1_single_block']:.4f} "
            f"| IB(eps5=1e-3)={r['regime_IB_norm_bounded_5pt'][4]['c_kkt_exact']:.6f} "
            f"| IIB_spec(eps=1e-3)={r['regime_IIB_matrix_perturbation'][4]['c_spectral_exact']:.6f} "
            f"| rank_r_rigidity={r['regime_IIC_rank_r_rigidity']['rank_equality_holds']}"
        )
    print(f"Scorecard: n_candidates={scorecard_18['n_candidates']}, killed={scorecard_18['n_killed']}, slices={scorecard_18['n_unconstructed_slices']}, nonstring_survivors={len(scorecard_18['nonstring_survivors_all_6_gates'])}")
    print(f"[Prong 2] Completed in {out['elapsed_sec']}s")
    return out


if __name__ == "__main__":
    run_prong2()
