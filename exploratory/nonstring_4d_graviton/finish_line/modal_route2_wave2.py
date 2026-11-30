"""Route 2 (Wave 2): Fixed-Scaling N_max<=24 B200 Bootstrap, Complete Islands & Complex UHP S0/S2 Resonances.

Fixes & Upgrades over Wave 1:
  - Objective unit normalization (scale_o = onorm), 3-tier Clarabel equilibration fallback, and
    10-round J_dense=96 cutting planes with best-iterate preservation (eliminating Wave 1 upper-half
    angle dropouts at k2 >= 1.0 and edge Nones in Exp 2W).
  - Pushes conformal basis to N_max = 24 alongside N_max = 16, 20 at J_dense = 96.
  - Adds damped secant/Newton refinement in complex s-plane (UHP zeros of both S_0(s) and S_2(s))
    to locate true spin-0 / spin-2 Regge/resonance poles s_R = M_R^2 - i M_R Gamma_R.

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route2_wave2.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import modal

THIS_DIR = Path(__file__).resolve().parent
for _p in (str(THIS_DIR), "/root"):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from sdpb_utils import ART_DIR, gpu_image, vol  # noqa: E402

app = modal.App("nonstring-4d-graviton-route2-wave2")


# ---------------------------------------------------------------------------
# 1. Exact Partial-Wave, Conformal Basis, Wilson Jet & Dual Helpers
# ---------------------------------------------------------------------------


def legendre_Q_array(x0: float, j_max: int) -> Any:
    import mpmath as mp
    import numpy as np

    a = x0 - 1.0
    if a <= 0.0:
        raise ValueError(f"x0 must exceed 1, got {x0}")
    q0_exact = 0.5 * math.log1p(2.0 / a)
    r = x0 + math.sqrt(a * (x0 + 1.0))
    log_r = math.log(r)
    if (2 * j_max) * log_r < 40.0:
        mp.mp.dps = 50
        xm = mp.mpf(x0)
        q0m = mp.mpf("0.5") * mp.log1p(2 / (xm - 1))
        out = np.zeros(j_max + 1, dtype=np.float64)
        out[0] = float(q0m)
        if j_max == 0:
            return out
        q1m = xm * q0m - 1
        out[1] = float(q1m)
        qp, qc = q0m, q1m
        for j in range(1, j_max):
            qn = ((2 * j + 1) * xm * qc - j * qp) / (j + 1)
            out[j + 1] = float(qn)
            qp, qc = qc, qn
        return out

    extra = max(25, int(math.ceil(42.0 / (2.0 * log_r))) + 5)
    m_start = j_max + extra
    q1, q0 = 0.0, 1e-200
    buf = np.zeros(j_max + 1, dtype=np.float64)
    for k in range(m_start, 0, -1):
        qdn = ((2 * k + 1) * x0 * q0 - (k + 1) * q1) / float(k)
        if k - 1 <= j_max:
            buf[k - 1] = qdn
        q1, q0 = q0, qdn
        if abs(q0) > 1e150:
            q1 *= 1e-150
            q0 *= 1e-150
            buf *= 1e-150
    buf *= q0_exact / buf[0]
    return buf


def eval_legendre_P_table(j_max: int, z: Any) -> Any:
    import numpy as np
    out = np.zeros((j_max + 1, z.shape[0]), dtype=np.float64)
    out[0, :] = 1.0
    if j_max >= 1:
        out[1, :] = z
    for j in range(1, j_max):
        out[j + 1, :] = ((2 * j + 1) * z * out[j, :] - j * out[j - 1, :]) / float(j + 1)
    return out


def eval_wigner_d44_table(j_max: int, z: Any) -> Any:
    import numpy as np
    out = np.zeros((j_max + 1, z.shape[0]), dtype=np.float64)
    if j_max < 4:
        return out
    a, b = 0.0, 8.0
    n_max = j_max - 4
    jac = np.zeros((n_max + 1, z.shape[0]), dtype=np.float64)
    jac[0, :] = 1.0
    if n_max >= 1:
        jac[1, :] = 0.5 * (a - b + (a + b + 2.0) * z)
    for n in range(1, n_max):
        c1 = 2.0 * (n + 1.0) * (n + a + b + 1.0) * (2.0 * n + a + b)
        c2 = (2.0 * n + a + b + 1.0) * ((2.0 * n + a + b + 2.0) * (2.0 * n + a + b) * z + a * a - b * b)
        c3 = 2.0 * (n + a) * (n + b) * (2.0 * n + a + b + 2.0)
        jac[n + 1, :] = (c2 * jac[n, :] - c3 * jac[n - 1, :]) / c1
    out[4:, :] = jac * (((1.0 + z) * 0.5) ** 4)[None, :]
    return out


_GL_CACHE: Dict[int, Tuple[Any, Any]] = {}


def z_log_stretched_quad(a: float, n_gl: int = 12) -> Tuple[Any, Any]:
    import numpy as np
    from scipy.special import roots_legendre
    if n_gl not in _GL_CACHE:
        x, w = roots_legendre(n_gl)
        _GL_CACHE[n_gl] = (np.asarray(x, dtype=np.float64), np.asarray(w, dtype=np.float64))
    x0, w0 = _GL_CACHE[n_gl]
    if a < 0.2:
        u_min = max(1e-7, min(0.05 * a, 1e-2))
        u_edges = np.concatenate(([0.0], np.geomspace(u_min, 0.4, 9), [1.0]))
    else:
        u_edges = np.array([0.0, 0.1, 0.4, 1.0], dtype=np.float64)
    z_pos = 1.0 - u_edges[::-1]
    edges = np.concatenate((-z_pos[::-1][:-1], z_pos))
    mids = 0.5 * (edges[:-1] + edges[1:])
    halfs = 0.5 * (edges[1:] - edges[:-1])
    return (mids[:, None] + halfs[:, None] * x0[None, :]).ravel(), (halfs[:, None] * w0[None, :]).ravel()


def conformal_w_real_upper(z: Any, s0: float) -> Any:
    import numpy as np
    A = math.sqrt(1.0 - s0)
    z_arr = np.asarray(z, dtype=np.float64)
    sq = np.empty(z_arr.shape, dtype=np.complex128)
    mask = z_arr > s0
    sq[~mask] = np.sqrt(np.maximum(0.0, s0 - z_arr[~mask]))
    sq[mask] = -1j * np.sqrt(np.maximum(0.0, z_arr[mask] - s0))
    return (2.0 * A) / (A + sq)


def conformal_w_uhp(z: Any, s0: float) -> Any:
    import numpy as np
    A = math.sqrt(1.0 - s0)
    return (2.0 * A) / (A + np.sqrt(s0 - np.asarray(z, dtype=np.complex128)))


def build_unique_triples(n_max: int) -> List[Tuple[int, int, int]]:
    return [
        (a, b, c)
        for a in range(0, n_max + 1)
        for b in range(a, n_max + 1 - a)
        if a + b >= 4
        for c in range(b, n_max + 1 - a - b)
    ]


def eval_sym_basis_triples_torch(ws: Any, wt: Any, wu: Any, triples: Sequence[Tuple[int, int, int]], device: Any) -> Any:
    import torch
    max_p = max(c for _, _, c in triples)
    ws_t = torch.as_tensor(ws, dtype=torch.complex128, device=device)
    wt_t = torch.as_tensor(wt, dtype=torch.complex128, device=device)
    wu_t = torch.as_tensor(wu, dtype=torch.complex128, device=device)
    pws = [torch.ones_like(ws_t)]
    pwt = [torch.ones_like(wt_t)]
    pwu = [torch.ones_like(wu_t)]
    for _ in range(1, max_p + 1):
        pws.append(pws[-1] * ws_t)
        pwt.append(pwt[-1] * wt_t)
        pwu.append(pwu[-1] * wu_t)
    Pws = torch.stack(pws, dim=0)
    Pwt = torch.stack(pwt, dim=0)
    Pwu = torch.stack(pwu, dim=0)

    ia = torch.tensor([t[0] for t in triples], dtype=torch.long, device=device)
    ib = torch.tensor([t[1] for t in triples], dtype=torch.long, device=device)
    ic = torch.tensor([t[2] for t in triples], dtype=torch.long, device=device)
    perms = ((ia, ib, ic), (ia, ic, ib), (ib, ia, ic), (ib, ic, ia), (ic, ia, ib), (ic, ib, ia))
    acc = None
    for x, y, z in perms:
        term = Pws[x] * Pwt[y] * Pwu[z]
        acc = term if acc is None else (acc + term)
    return (acc / 6.0).T


def compute_wilson_vectors_exact(mu2: float, triples: Sequence[Tuple[int, int, int]]) -> Tuple[Any, Any]:
    import numpy as np
    s0 = 4.0 * mu2
    sc = s0 / 3.0
    A = math.sqrt(1.0 - s0)
    r0 = math.sqrt(s0 - sc)
    D0 = A + r0
    w0 = 2.0 * A / D0
    d1 = (-0.5 / r0) / D0
    d2 = (-0.125 / (r0 ** 3)) / D0
    w1 = w0 * (-d1)
    w2 = w0 * (d1 * d1 - d2)

    max_p = max(c for _, _, c in triples)
    jets_plus: List[Tuple[float, float, float]] = [(1.0, 0.0, 0.0)]
    for _ in range(1, max_p + 1):
        a0, a1, a2 = jets_plus[-1]
        jets_plus.append((a0 * w0, a0 * w1 + a1 * w0, a0 * w2 + a1 * w1 + a2 * w0))
    jets_minus = [(a0, -a1, a2) for (a0, a1, a2) in jets_plus]
    vals_zero = [w0 ** p for p in range(max_p + 1)]

    def mul2(p1, p2):
        return (p1[0] * p2[0], p1[0] * p2[1] + p1[1] * p2[0], p1[0] * p2[2] + p1[1] * p2[1] + p1[2] * p2[0])

    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    v_g00 = np.zeros(len(triples), dtype=np.float64)
    v_g10 = np.zeros(len(triples), dtype=np.float64)
    for idx, abc in enumerate(triples):
        c0_s, c2_s = 0.0, 0.0
        for p0, p1, p2 in perms:
            j0, _, j2 = mul2(jets_plus[abc[p0]], jets_minus[abc[p1]])
            vpc = vals_zero[abc[p2]]
            c0_s += j0 * vpc
            c2_s += j2 * vpc
        v_g00[idx] = c0_s / 6.0
        v_g10[idx] = c2_s / 6.0
    return v_g00, v_g10


def tree_pw_s_exact_kappa1(s: float, mu2: float, s_spins: Sequence[int]) -> Any:
    import numpy as np
    s0 = 4.0 * mu2
    x0 = 1.0 + 2.0 * mu2 / (s - s0)
    Q = legendre_Q_array(x0, max(s_spins))
    pref = 8.0 * (s ** 4) / ((s - mu2) * ((s - s0) ** 2) * x0)
    return np.array([pref * Q[J] if (J % 2 == 0) else 0.0 for J in s_spins], dtype=np.float64)


def tree_pw_t_quad_kappa1(t: float, mu2: float, t_spins: Sequence[int], n_gl: int = 12, damp_fn=None) -> Any:
    import numpy as np
    s0 = 4.0 * mu2
    a = 2.0 * mu2 / (t - s0)
    xt = 1.0 + a
    zs, ws = z_log_stretched_quad(a, n_gl=n_gl)
    d44 = eval_wigner_d44_table(max(t_spins), zs)
    pref = 4.0 * ((t - s0) ** 2) / (t - mu2)
    integrand = pref * (((1.0 + zs) * 0.5) ** 4) / (xt * xt - zs * zs)
    if damp_fn is not None:
        integrand = integrand * damp_fn(zs)
    weighted = integrand * ws
    return np.array([float(np.dot(d44[J], weighted)) for J in t_spins], dtype=np.float64)


def tree_pw_s_quad_dressed(s: float, mu2: float, s_spins: Sequence[int], n_gl: int, damp_fn) -> Any:
    import numpy as np
    s0 = 4.0 * mu2
    a = 2.0 * mu2 / (s - s0)
    zs, ws = z_log_stretched_quad(a, n_gl=n_gl)
    half = 0.5 * (s - s0)
    t_v = -half * (1.0 - zs)
    u_v = -half * (1.0 + zs)
    M = ((s ** 4) / ((s - mu2) * (t_v - mu2) * (u_v - mu2))) * damp_fn(zs)
    P_tab = eval_legendre_P_table(max(s_spins), zs)
    weighted = M * ws
    return np.array([float(np.dot(P_tab[J], weighted)) for J in s_spins], dtype=np.float64)


def make_energy_grid(mu2: float, s_max: float, n_energies: int) -> Any:
    import numpy as np
    s0 = 4.0 * mu2
    return s0 * (1.0 + np.geomspace(1e-3, (s_max - s0) / s0, n_energies))


def evaluate_pw_rows_gpu(
    energies: Any,
    mu2: float,
    triples: Sequence[Tuple[int, int, int]],
    s_spins: Sequence[int],
    t_spins: Sequence[int],
    n_gl: int = 12,
    ir_dress_k2: float | None = None,
) -> Dict[str, Any]:
    import numpy as np
    import torch

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    s0 = 4.0 * mu2
    j_s_max = max(s_spins)
    j_t_max = max(t_spins)
    s_idx = torch.tensor(list(s_spins), dtype=torch.long, device=device)
    t_idx = torch.tensor(list(t_spins), dtype=torch.long, device=device)

    tree_terms: List[float] = []
    re_chunks: List[Any] = []
    im_chunks: List[Any] = []
    meta: List[Tuple[str, float, int]] = []

    for E in energies:
        Ef = float(E)
        beta = math.sqrt(1.0 - s0 / Ef)
        a = 2.0 * mu2 / (Ef - s0)
        zs, ws_q = z_log_stretched_quad(a, n_gl=n_gl)
        half = 0.5 * (Ef - s0)
        x_minus = -half * (1.0 - zs)
        x_plus = -half * (1.0 + zs)

        w_E = conformal_w_real_upper(np.array([Ef]), s0)[0]
        w_E_grid = np.full(zs.shape, w_E, dtype=np.complex128)
        w_m = conformal_w_real_upper(x_minus, s0).astype(np.complex128)
        w_p = conformal_w_real_upper(x_plus, s0).astype(np.complex128)
        f_basis = eval_sym_basis_triples_torch(w_E_grid, w_m, w_p, triples, device)

        ws_t = torch.as_tensor(ws_q, dtype=torch.float64, device=device)
        xp_t = torch.as_tensor(x_plus, dtype=torch.float64, device=device)

        alpha_s = beta / (32.0 * math.pi)
        P_tab = torch.as_tensor(eval_legendre_P_table(j_s_max, zs), dtype=torch.float64, device=device)[s_idx]
        W_s = (alpha_s * (Ef ** 4)) * (P_tab * ws_t[None, :])
        Ms_real = W_s @ f_basis.real
        Ms_imag = W_s @ f_basis.imag

        alpha_t = beta / (16.0 * math.pi)
        d44_tab = torch.as_tensor(eval_wigner_d44_table(j_t_max, zs), dtype=torch.float64, device=device)[t_idx]
        W_t = alpha_t * (d44_tab * (ws_t * (xp_t ** 4))[None, :])
        Mt_real = W_t @ f_basis.real
        Mt_imag = W_t @ f_basis.imag

        re_chunks.extend([Ms_real, Mt_real])
        im_chunks.extend([Ms_imag, Mt_imag])

        damp_fn = None
        if ir_dress_k2 is not None and ir_dress_k2 > 0.0:
            expo = (ir_dress_k2 * Ef / (16.0 * math.pi * math.pi)) * math.log1p(Ef / mu2)
            damp_fn = lambda z_v, ex=expo: np.exp(-ex * 0.25 * (1.0 - z_v * z_v))

        tree_s = tree_pw_s_quad_dressed(Ef, mu2, s_spins, n_gl, damp_fn) if damp_fn else tree_pw_s_exact_kappa1(Ef, mu2, s_spins)
        tree_t = tree_pw_t_quad_kappa1(Ef, mu2, t_spins, n_gl=n_gl, damp_fn=damp_fn)
        for ij, J in enumerate(s_spins):
            tree_terms.append(float(alpha_s * tree_s[ij]))
            meta.append(("s", Ef, int(J)))
        for ij, J in enumerate(t_spins):
            tree_terms.append(float(alpha_t * tree_t[ij]))
            meta.append(("t", Ef, int(J)))

    Re_B = torch.cat(re_chunks, dim=0).detach().cpu().numpy()
    Im_B = torch.cat(im_chunks, dim=0).detach().cpu().numpy()
    return {"Re_B": Re_B, "Im_B": Im_B, "tree_1": np.asarray(tree_terms, dtype=np.float64), "meta": meta}


_DENSE_GRID_CACHE: Dict[Tuple, Dict[str, Any]] = {}


def get_dense_eval_grid(
    mu2: float, s_max: float, triples: Sequence[Tuple[int, int, int]],
    j_dense: int = 96, n_e_dense: int = 160, ir_dress_k2: float | None = None,
) -> Dict[str, Any]:
    key = (mu2, s_max, len(triples), j_dense, n_e_dense, ir_dress_k2)
    if key not in _DENSE_GRID_CACHE:
        energies = make_energy_grid(mu2, s_max, n_energies=n_e_dense)
        s_spins = list(range(0, j_dense + 1, 2))
        t_spins = list(range(4, j_dense + 1, 1))
        raw = evaluate_pw_rows_gpu(energies, mu2, triples, s_spins, t_spins, n_gl=12, ir_dress_k2=ir_dress_k2)
        _DENSE_GRID_CACHE[key] = {"energies": energies, "s_spins": s_spins, "t_spins": t_spins, **raw}
    return _DENSE_GRID_CACHE[key]


def precompute_system(
    mu2: float,
    s_max: float,
    n_max: int,
    n_energies: int = 88,
    j_socp: int = 32,
    j_dense: int = 96,
    n_e_dense: int = 160,
    ir_dress_k2: float | None = None,
) -> Dict[str, Any]:
    import cvxpy as cp
    import numpy as np
    import torch

    t0 = time.time()
    svd_rcond = 1e-13 if n_max >= 22 else 1e-11
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    triples = build_unique_triples(n_max)
    s_spins = list(range(0, j_socp + 1, 2))
    t_spins = list(range(4, j_socp + 1, 1))
    energies = make_energy_grid(mu2, s_max, n_energies)

    raw = evaluate_pw_rows_gpu(energies, mu2, triples, s_spins, t_spins, n_gl=12, ir_dress_k2=ir_dress_k2)
    Re_B, Im_B = raw["Re_B"], raw["Im_B"]
    A_t = torch.vstack([torch.as_tensor(Im_B, dtype=torch.float64, device=device), torch.as_tensor(Re_B, dtype=torch.float64, device=device)])
    _, svals_t, Vt_t = torch.linalg.svd(A_t, full_matrices=False)
    svals = svals_t.detach().cpu().numpy()
    Vt = Vt_t.detach().cpu().numpy()

    rk = int(np.sum(svals > svd_rcond * svals[0]))
    M_prec = Vt[:rk, :].T / svals[:rk][None, :]
    Re_P = Re_B @ M_prec
    Im_P = Im_B @ M_prec

    v_g00, v_g10 = compute_wilson_vectors_exact(mu2, triples)
    V_k = Vt[:rk, :]
    leak_g00 = float(np.linalg.norm(v_g00 - V_k.T @ (V_k @ v_g00)) / max(np.linalg.norm(v_g00), 1e-30))
    leak_g10 = float(np.linalg.norm(v_g10 - V_k.T @ (V_k @ v_g10)) / max(np.linalg.norm(v_g10), 1e-30))
    if n_max <= 20 and ir_dress_k2 is None:
        assert leak_g00 < 1e-6 and leak_g10 < 1e-6, f"SVD leak at N_max={n_max}: {leak_g00}, {leak_g10}"

    n_con = Re_P.shape[0]
    c_tilde = cp.Variable(rk)
    p_kappa2 = cp.Parameter(nonneg=True)
    p_obj = cp.Parameter(rk)
    X = 1.0 - Im_P @ c_tilde
    Y = p_kappa2 * raw["tree_1"] + Re_P @ c_tilde
    stack_XY = cp.hstack([cp.reshape(X, (n_con, 1), order="C"), cp.reshape(Y, (n_con, 1), order="C")])
    prob_dir = cp.Problem(cp.Maximize(p_obj @ c_tilde), [cp.SOC(np.ones(n_con), stack_XY, axis=1)])
    tau = cp.Variable(nonneg=True)
    prob_slater = cp.Problem(cp.Minimize(tau), [cp.SOC(tau * np.ones(n_con), stack_XY, axis=1)])

    return {
        "mu2": mu2, "s0": 4.0 * mu2, "s_max": s_max, "n_max": n_max,
        "n_energies": n_energies, "j_socp": j_socp, "j_dense": j_dense, "n_e_dense": n_e_dense,
        "ir_dress_k2": ir_dress_k2,
        "triples": triples, "n_basis": len(triples), "rk": rk, "svd_rcond": svd_rcond, "svals": svals,
        "M_prec": M_prec, "Re_P": Re_P, "Im_P": Im_P, "Re_B": Re_B, "Im_B": Im_B,
        "tree_1": raw["tree_1"], "meta": raw["meta"],
        "v_g00": v_g00, "v_g10": v_g10,
        "v_g00_P": M_prec.T @ v_g00, "v_g10_P": M_prec.T @ v_g10,
        "leak_g00": leak_g00, "leak_g10": leak_g10,
        "c_tilde": c_tilde, "tau": tau, "p_kappa2": p_kappa2, "p_obj": p_obj,
        "prob_dir": prob_dir, "prob_slater": prob_slater,
        "build_sec": round(time.time() - t0, 2),
        "device": str(device),
    }


def _solve_clarabel(prob: Any, is_slater: bool = False, is_dual: bool = False, high_n: bool = False) -> Tuple[str, Any]:
    """3-tier Clarabel attempt sequence returning (status, prob.value)."""
    import cvxpy as cp

    if is_slater:
        attempts = [
            {"equilibrate_enable": False, "tol_gap_abs": 1e-8, "tol_gap_rel": 1e-8, "tol_feas": 1e-8, "max_iter": 4000},
            {"equilibrate_enable": True, "tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 6000},
        ]
    else:
        tol0 = 1e-7 if high_n else 1e-9
        attempts = [
            {"equilibrate_enable": False, "tol_gap_abs": tol0, "tol_gap_rel": tol0, "tol_feas": tol0, "max_iter": 4000},
            {"equilibrate_enable": True, "tol_gap_abs": 1e-7, "tol_gap_rel": 1e-7, "tol_feas": 1e-7, "max_iter": 6000},
            {"equilibrate_enable": True, "tol_gap_abs": 1e-6, "tol_gap_rel": 1e-6, "tol_feas": 1e-6, "max_iter": 8000},
        ]

    last_st = "unsolved"
    for opts in attempts:
        try:
            prob.solve(solver=cp.CLARABEL, **opts)
            last_st = str(prob.status)
            if last_st in ("optimal", "optimal_inaccurate") and prob.value is not None:
                return last_st, prob.value
        except Exception as exc:
            last_st = f"solver_error:{exc}"
    return last_st, None


def _extract_kkt_dual(
    prob: Any, Re_P: Any, Im_P: Any, tree_1: Any, kappa2: float, obj_vec: Any, onorm: float, scale_o: float
) -> Dict[str, Any]:
    import numpy as np

    dv = prob.constraints[0].dual_value
    if dv is None:
        return {"dual_bound": None, "stationarity_res": float("inf"), "max_cone_excess": float("inf")}
    if isinstance(dv, (list, tuple)) and len(dv) == 2:
        tau_raw = np.asarray(dv[0], dtype=np.float64).ravel() * scale_o
        xy_raw = np.asarray(dv[1], dtype=np.float64) * scale_o
        if xy_raw.shape[0] == 2 and xy_raw.shape[1] == Re_P.shape[0] and Re_P.shape[0] != 2:
            xy_raw = xy_raw.T
    else:
        arr = np.asarray(dv, dtype=np.float64) * scale_o
        tau_raw = arr[:, 0]
        xy_raw = arr[:, 1:3]

    best_res = float("inf")
    best_u, best_y = None, None
    for sgn in (1.0, -1.0):
        u_c = sgn * xy_raw[:, 0]
        y_c = sgn * xy_raw[:, 1]
        r_vec = -Im_P.T @ u_c + Re_P.T @ y_c - obj_vec
        rel_r = float(np.linalg.norm(r_vec) / max(1.0, onorm))
        if rel_r < best_res:
            best_res = rel_r
            best_u, best_y = u_c, y_c

    tau_exact = np.hypot(best_u, best_y)
    d_cert = float(np.sum(tau_exact - best_u) - float(kappa2) * float(np.dot(tree_1, best_y)))
    return {"dual_bound": d_cert, "stationarity_res": best_res, "max_cone_excess": float(np.max(tau_exact - tau_raw))}


def solve_slater(sys_d: Dict[str, Any], kappa2: float) -> Tuple[str, float, Any]:
    import numpy as np
    sys_d["p_kappa2"].value = float(kappa2)
    st, _ = _solve_clarabel(sys_d["prob_slater"], is_slater=True, high_n=bool(sys_d["n_max"] >= 18))
    if sys_d["tau"].value is None:
        return st, float("nan"), None
    return st, float(sys_d["tau"].value), sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)


def dense_verify(sys_d: Dict[str, Any], kappa2: float, c_raw: Any) -> Dict[str, Any]:
    import numpy as np
    grid = get_dense_eval_grid(
        sys_d["mu2"], sys_d["s_max"], sys_d["triples"],
        j_dense=sys_d["j_dense"], n_e_dense=sys_d["n_e_dense"], ir_dress_k2=sys_d["ir_dress_k2"],
    )
    Re_v = kappa2 * grid["tree_1"] + grid["Re_B"] @ c_raw
    Im_v = grid["Im_B"] @ c_raw
    S_real = Re_v
    S_imag_gap = 1.0 - Im_v
    mods = np.hypot(S_real, S_imag_gap)
    order = np.argsort(mods)[::-1]

    meta = grid["meta"]
    is_s0 = np.array([m[0] == "s" and m[2] == 0 for m in meta])
    eta_by_J: Dict[str, Dict[str, float]] = {}
    for ch, J_pick in (("s", 0), ("s", 2), ("s", 4), ("s", 8), ("s", 16), ("s", 32), ("s", 64)):
        mask = np.array([m[0] == ch and m[2] == J_pick for m in meta])
        if np.any(mask):
            vals = mods[mask]
            eta_by_J[f"{ch}_J{J_pick}"] = {
                "min_eta": float(np.min(vals)),
                "mean_eta": float(np.mean(vals)),
                "uv_eta": float(vals[-1]),
                "frac_sat_99": float(np.mean(vals > 0.99)),
            }

    return {
        "max_S_all": float(np.max(mods)),
        "mean_S0": float(np.mean(mods[is_s0])) if np.any(is_s0) else 0.0,
        "eta_by_J": eta_by_J,
        "worst_indices": [int(i) for i in order[:80]],
    }


def solve_direction(sys_d: Dict[str, Any], kappa2: float, w00: float, w10: float, run_dense: bool = True) -> Dict[str, Any]:
    """Solve directional SOCP with unit objective scaling and up to 10 dense cutting planes."""
    import cvxpy as cp
    import numpy as np

    high_n = bool(sys_d["n_max"] >= 18)
    sys_d["p_kappa2"].value = float(kappa2)
    obj_vec = w00 * sys_d["v_g00_P"] + w10 * sys_d["v_g10_P"]
    onorm = max(float(np.linalg.norm(obj_vec)), 1e-30)
    scale_o = onorm  # Unit-norm objective normalization!
    obj_hat = obj_vec / scale_o
    sys_d["p_obj"].value = obj_hat

    status, pval = _solve_clarabel(sys_d["prob_dir"], is_slater=False, high_n=high_n)
    if pval is None or sys_d["c_tilde"].value is None:
        return {"status": status, "feasible": False, "g00": None, "g10": None}

    kkt_cur = _extract_kkt_dual(sys_d["prob_dir"], sys_d["Re_P"], sys_d["Im_P"], sys_d["tree_1"], kappa2, obj_vec, onorm, scale_o)
    c_raw = sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)
    dense = dense_verify(sys_d, kappa2, c_raw) if run_dense else {"max_S_all": 1.0}

    best_c_raw = c_raw
    best_dense = dense
    best_kkt = kkt_cur
    best_status = status

    Re_cur, Im_cur, tree_cur = sys_d["Re_P"], sys_d["Im_P"], sys_d["tree_1"]
    added = set()
    cp_round = 0
    while run_dense and dense["max_S_all"] > 1.0 + 5e-4 and cp_round < 10:
        grid = get_dense_eval_grid(
            sys_d["mu2"], sys_d["s_max"], sys_d["triples"],
            j_dense=sys_d["j_dense"], n_e_dense=sys_d["n_e_dense"], ir_dress_k2=sys_d["ir_dress_k2"],
        )
        new_idxs = [i for i in dense["worst_indices"] if i not in added][:60]
        if not new_idxs:
            break
        added.update(new_idxs)
        idx_arr = np.array(new_idxs, dtype=np.int64)
        Re_cur = np.vstack([Re_cur, grid["Re_B"][idx_arr] @ sys_d["M_prec"]])
        Im_cur = np.vstack([Im_cur, grid["Im_B"][idx_arr] @ sys_d["M_prec"]])
        tree_cur = np.concatenate([tree_cur, grid["tree_1"][idx_arr]])
        n_all = Re_cur.shape[0]
        c_v = cp.Variable(sys_d["rk"])
        st_v = cp.hstack([cp.reshape(1.0 - Im_cur @ c_v, (n_all, 1), order="C"), cp.reshape(kappa2 * tree_cur + Re_cur @ c_v, (n_all, 1), order="C")])
        prob_cp = cp.Problem(cp.Maximize(obj_hat @ c_v), [cp.SOC(np.ones(n_all), st_v, axis=1)])
        st_cp, pval_cp = _solve_clarabel(prob_cp, is_slater=False, high_n=high_n)
        cp_round += 1
        if pval_cp is None or c_v.value is None:
            best_status = f"{best_status}|cp{cp_round}_fallback"
            break
        c_raw = sys_d["M_prec"] @ np.asarray(c_v.value, dtype=np.float64)
        dense = dense_verify(sys_d, kappa2, c_raw)
        kkt_cp = _extract_kkt_dual(prob_cp, Re_cur, Im_cur, tree_cur, kappa2, obj_vec, onorm, scale_o)
        status = f"{st_cp}+cp{cp_round}"
        if dense["max_S_all"] < best_dense["max_S_all"] or best_dense["max_S_all"] > 1.0 + 5e-4:
            best_c_raw = c_raw
            best_dense = dense
            best_kkt = kkt_cp
            best_status = status

    g00 = float(sys_d["v_g00"] @ best_c_raw)
    g10 = float(sys_d["v_g10"] @ best_c_raw)
    return {
        "status": best_status,
        "feasible": True,
        "g00": g00,
        "g10": g10,
        "w_dot_g": float(w00 * g00 + w10 * g10),
        "grid_dual_bound": best_kkt.get("dual_bound"),
        "grid_stationarity_res": best_kkt.get("stationarity_res"),
        "dense_max_S": best_dense["max_S_all"],
        "dense_pass": bool(best_dense["max_S_all"] <= 1.0 + 5e-4),
        "c_raw": best_c_raw,
        "dense": best_dense,
    }


def find_uhp_resonances(mu2: float, kappa2: float, triples: Sequence[Tuple[int, int, int]], c_raw: Any) -> Dict[str, Any]:
    """Coarse 50x24 UHP scan + damped secant root-finder for both S_0(s) and S_2(s) complex resonance zeros."""
    import numpy as np
    from scipy.special import roots_legendre

    s0 = 4.0 * mu2
    z_q, w_gl = roots_legendre(32)
    z_q = np.asarray(z_q, dtype=np.float64)
    w_gl = np.asarray(w_gl, dtype=np.float64)
    p2_leg = 0.5 * (3.0 * z_q * z_q - 1.0)
    w_p0 = w_gl
    w_p2 = w_gl * p2_leg

    max_p = max(c for _, _, c in triples)
    perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))

    def _eval_triples(ws, wt, wu):
        pws = [np.ones_like(ws, dtype=np.complex128)]
        pwt = [np.ones_like(wt, dtype=np.complex128)]
        pwu = [np.ones_like(wu, dtype=np.complex128)]
        for _ in range(max_p):
            pws.append(pws[-1] * ws)
            pwt.append(pwt[-1] * wt)
            pwu.append(pwu[-1] * wu)
        out = np.empty(ws.shape + (len(triples),), dtype=np.complex128)
        for k, abc in enumerate(triples):
            s_acc = None
            for i0, i1, i2 in perms:
                term = pws[abc[i0]] * pwt[abc[i1]] * pwu[abc[i2]]
                s_acc = term if s_acc is None else (s_acc + term)
            out[..., k] = s_acc / 6.0
        return out

    def eval_SJ_c(J: int, s_val: complex) -> complex:
        beta_c = np.sqrt(1.0 - s0 / s_val)
        x0_c = 1.0 + 2.0 * mu2 / (s_val - s0)
        q0_c = 0.5 * np.log((x0_c + 1.0) / (x0_c - 1.0))
        if J == 0:
            qJ_c = q0_c
            w_kern = w_p0
        elif J == 2:
            qJ_c = (0.5 * (3.0 * x0_c * x0_c - 1.0)) * q0_c - 1.5 * x0_c
            w_kern = w_p2
        else:
            raise ValueError(f"Unsupported J={J}")
        tree_sJ = kappa2 * 8.0 * (s_val ** 4) / ((s_val - mu2) * ((s_val - s0) ** 2) * x0_c) * qJ_c
        half = 0.5 * (s_val - s0)
        w_s = conformal_w_uhp(np.full_like(z_q, s_val, dtype=np.complex128), s0)
        w_t = conformal_w_uhp(-half * (1.0 - z_q), s0)
        w_u = conformal_w_uhp(-half * (1.0 + z_q), s0)
        MJ_reg = (s_val ** 4) * np.dot(w_kern, _eval_triples(w_s, w_t, w_u) @ c_raw)
        return complex(1.0 + 1j * (beta_c / (32.0 * math.pi)) * (tree_sJ + MJ_reg))

    re_grid = np.linspace(0.02, 12.0, 50)
    im_grid = np.geomspace(0.01, 5.0, 24)
    results: Dict[str, Any] = {}

    for J in (0, 2):
        mod_mat = np.zeros((len(re_grid), len(im_grid)), dtype=np.float64)
        for ix, xv in enumerate(re_grid):
            for iy, yv in enumerate(im_grid):
                mod_mat[ix, iy] = abs(eval_SJ_c(J, complex(float(xv), float(yv))))

        # Collect local minima inside UHP grid
        cands: List[Tuple[float, complex]] = []
        for ix in range(1, len(re_grid) - 1):
            for iy in range(1, len(im_grid) - 1):
                mv = mod_mat[ix, iy]
                patch = mod_mat[ix - 1:ix + 2, iy - 1:iy + 2]
                if mv <= np.min(patch) + 1e-12:
                    cands.append((float(mv), complex(float(re_grid[ix]), float(im_grid[iy]))))
        cands.sort(key=lambda x: x[0])
        if not cands:
            ix0, iy0 = np.unravel_index(int(np.argmin(mod_mat)), mod_mat.shape)
            cands = [(float(mod_mat[ix0, iy0]), complex(float(re_grid[ix0]), float(im_grid[iy0])))]

        refined_poles: List[Dict[str, Any]] = []
        for _, z_init in cands[:5]:
            z_cur = z_init
            z_prev = z_cur * (1.0 + 1e-3) + 1e-3j
            f_prev = eval_SJ_c(J, z_prev)
            f_cur = eval_SJ_c(J, z_cur)
            for _ in range(12):
                if abs(f_cur) < 1e-9 or abs(z_cur - z_prev) < 1e-12:
                    break
                denom = f_cur - f_prev
                if abs(denom) < 1e-18:
                    break
                step = f_cur * (z_cur - z_prev) / denom
                if abs(step) > 1.5:
                    step = step * (1.5 / abs(step))
                z_next = z_cur - step
                # Backtrack if modulus didn't shrink or left upper half-plane near physical region
                for _bt in range(4):
                    if z_next.imag > 1e-6 and -5.0 <= z_next.real <= 200.0 and z_next.imag <= 50.0:
                        f_next = eval_SJ_c(J, z_next)
                        if abs(f_next) <= abs(f_cur) or _bt == 3:
                            break
                    step *= 0.5
                    z_next = z_cur - step
                else:
                    f_next = eval_SJ_c(J, z_next)
                z_prev, f_prev = z_cur, f_cur
                z_cur, f_cur = z_next, f_next

            if abs(f_cur) < 1e-6 and z_cur.imag > 0.0:
                # Deduplicate close roots
                if not any(abs(z_cur - complex(p["re_s"], p["im_s"])) < 1e-3 for p in refined_poles):
                    m2_res = float(z_cur.real)
                    gamma_over_m = float(z_cur.imag / max(abs(m2_res), 1e-9))
                    refined_poles.append({
                        "re_s": m2_res,
                        "im_s": float(z_cur.imag),
                        "abs_S": float(abs(f_cur)),
                        "gamma_over_M": gamma_over_m,
                    })

        # Subthreshold real-axis zeros between mu2 and 4*mu2
        sub_pts = np.linspace(mu2 * 1.05, s0 * 0.995, 80)
        sub_vals = [eval_SJ_c(J, complex(float(sp), 1e-11)).real for sp in sub_pts]
        sub_zeros = sum(1 for k in range(len(sub_vals) - 1) if sub_vals[k] * sub_vals[k + 1] <= 0.0)
        results[f"S{J}"] = {
            "subthreshold_real_zeros": int(sub_zeros),
            "grid_min_abs": float(np.min(mod_mat)),
            "n_refined_poles": len(refined_poles),
            "refined_poles": refined_poles,
        }

    return results


# ---------------------------------------------------------------------------
# 2. Modal Parallel GPU Tasks
# ---------------------------------------------------------------------------


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=8, timeout=3600)
def task_clean_island_k2(k2: float) -> Tuple[str, Dict[str, Any]]:
    import numpy as np
    t0 = time.time()
    sd16 = precompute_system(mu2=0.02, s_max=100.0, n_max=16, n_energies=88, j_socp=32, j_dense=96, n_e_dense=160)
    angles = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
    verts = []
    worst_S = 0.0
    for phi in angles:
        sol = solve_direction(sd16, k2, math.cos(float(phi)), math.sin(float(phi)), run_dense=True)
        if sol["feasible"]:
            verts.append({
                "phi_rad": float(phi),
                "g00": sol["g00"],
                "g10": sol["g10"],
                "dense_max_S": sol["dense_max_S"],
                "dense_pass": sol["dense_pass"],
                "status": sol["status"],
            })
            worst_S = max(worst_S, sol["dense_max_S"])
    pts = [(v["g00"], v["g10"]) for v in verts]
    area = 0.0
    if len(pts) >= 3:
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        area = float(0.5 * abs(np.dot(xs, np.roll(ys, -1)) - np.dot(ys, np.roll(xs, -1))))
    print(f"  [CleanIsland k2={k2:.2f}] n_v={len(pts)}/24 area={area:.3e} worst_S={worst_S:.5f} dt={time.time()-t0:.1f}s", flush=True)
    return str(k2), {
        "kappa2": k2,
        "n_vertices": len(pts),
        "area": area,
        "worst_dense_S": worst_S,
        "g00_range": [min(p[0] for p in pts), max(p[0] for p in pts)] if pts else None,
        "g10_range": [min(p[1] for p in pts), max(p[1] for p in pts)] if pts else None,
        "vertices": verts,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=8, timeout=3600)
def task_nmax24_and_clean_conv(n_m: int) -> Dict[str, Any]:
    t0 = time.time()
    sd = precompute_system(mu2=0.02, s_max=100.0, n_max=n_m, n_energies=88, j_socp=32, j_dense=96, n_e_dense=160)
    runs: Dict[str, Any] = {}
    for k2 in (0.05, 0.25, 1.0, 2.0):
        s_max_g = solve_direction(sd, k2, 1.0, 0.0, run_dense=True)
        s_min_g = solve_direction(sd, k2, -1.0, 0.0, run_dense=True)
        d_max = s_max_g.get("grid_dual_bound")
        d_min_raw = s_min_g.get("grid_dual_bound")
        res_max = find_uhp_resonances(0.02, k2, sd["triples"], s_max_g["c_raw"]) if s_max_g["feasible"] else None
        res_min = find_uhp_resonances(0.02, k2, sd["triples"], s_min_g["c_raw"]) if s_min_g["feasible"] else None
        runs[str(k2)] = {
            "primal_g00": [s_min_g.get("g00"), s_max_g.get("g00")],
            "dual_g00": [-d_min_raw if d_min_raw is not None else None, d_max],
            "dense_max_S": [s_min_g.get("dense_max_S"), s_max_g.get("dense_max_S")],
            "status": [s_min_g.get("status"), s_max_g.get("status")],
            "resonances_min_g00": res_min,
            "resonances_max_g00": res_max,
        }
        print(f"  [Nmax={n_m} k2={k2:.2f}] primal={runs[str(k2)]['primal_g00']} dual={runs[str(k2)]['dual_g00']}", flush=True)
    return {
        "n_max": n_m,
        "rk": sd["rk"],
        "n_basis": sd["n_basis"],
        "svd_rcond": sd["svd_rcond"],
        "leak_g00": sd["leak_g00"],
        "leak_g10": sd["leak_g10"],
        "runs": runs,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=8, timeout=3600)
def task_mu2_edge_clean(mu2: float) -> Dict[str, Any]:
    t0 = time.time()
    sd = precompute_system(mu2=mu2, s_max=100.0, n_max=16, n_energies=88, j_socp=32, j_dense=96, n_e_dense=160)
    lo, hi = 0.0, 1.0
    while True:
        _, ms, _ = solve_slater(sd, hi)
        if ms > 1.0 + 1e-5 or hi > 64.0:
            break
        lo = hi
        hi *= 2.0
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        _, ms, _ = solve_slater(sd, mid)
        if ms <= 1.0 + 1e-5:
            lo = mid
        else:
            hi = mid
    k2_max_u = 0.5 * (lo + hi)

    edges_undressed: Dict[str, Any] = {}
    for frac in (0.90, 0.98):
        kf = frac * lo
        mn = solve_direction(sd, kf, -1.0, 0.0, run_dense=True)
        mx = solve_direction(sd, kf, 1.0, 0.0, run_dense=True)
        edges_undressed[str(frac)] = {
            "kappa2": kf,
            "g00": [mn.get("g00"), mx.get("g00")],
            "dense_max_S": [mn.get("dense_max_S"), mx.get("dense_max_S")],
        }

    # IR-dressed Slater bisection + 0.90 / 0.98 edges
    def slater_ir(k2_v: float) -> Tuple[float, Dict[str, Any]]:
        sd_ir = precompute_system(mu2=mu2, s_max=100.0, n_max=16, n_energies=72, j_socp=24, j_dense=64, n_e_dense=120, ir_dress_k2=k2_v)
        _, ms_ir, _ = solve_slater(sd_ir, k2_v)
        return ms_ir, sd_ir

    lo_d, hi_d = 0.0, 2.0
    while True:
        ms_ir, _ = slater_ir(hi_d)
        if ms_ir > 1.0 + 1e-5 or hi_d > 64.0:
            break
        lo_d = hi_d
        hi_d *= 2.0
    for _ in range(12):
        mid_d = 0.5 * (lo_d + hi_d)
        ms_ir, _ = slater_ir(mid_d)
        if ms_ir <= 1.0 + 1e-5:
            lo_d = mid_d
        else:
            hi_d = mid_d
    k2_max_d = 0.5 * (lo_d + hi_d)

    edges_dressed: Dict[str, Any] = {}
    for frac in (0.90, 0.98):
        kf = frac * lo_d
        _, sd_ir = slater_ir(kf)
        mn = solve_direction(sd_ir, kf, -1.0, 0.0, run_dense=True)
        mx = solve_direction(sd_ir, kf, 1.0, 0.0, run_dense=True)
        edges_dressed[str(frac)] = {
            "kappa2": kf,
            "g00": [mn.get("g00"), mx.get("g00")],
            "dense_max_S": [mn.get("dense_max_S"), mx.get("dense_max_S")],
        }

    print(f"  [mu2={mu2:.3f}] k2_u={k2_max_u:.3f} (0.98 edge={edges_undressed['0.98']['g00']}) | k2_d={k2_max_d:.3f}", flush=True)
    return {
        "mu2": mu2,
        "kappa2_max_undressed": k2_max_u,
        "kappa2_max_times_mu2": k2_max_u * mu2,
        "edges_undressed": edges_undressed,
        "kappa2_max_ir_dressed": k2_max_d,
        "edges_ir_dressed": edges_dressed,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route2_w2_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route2_wave2_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


@app.local_entrypoint()
def main():
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    print("Dispatching Route 2 Wave 2 (13 NVIDIA B200/H100 GPU + Fixed Clarabel tasks concurrently)...", flush=True)

    h_isl = [task_clean_island_k2.spawn(k2) for k2 in (0.0, 0.05, 0.25, 1.0, 2.0, 5.0)]
    h_nm = [task_nmax24_and_clean_conv.spawn(n_m) for n_m in (16, 20, 24)]
    h_mu = [task_mu2_edge_clean.spawn(m) for m in (0.05, 0.02, 0.01, 0.005)]

    res_isl = dict(h.get() for h in h_isl)
    res_nm = [h.get() for h in h_nm]
    res_mu = [h.get() for h in h_mu]

    out = {
        "clean_islands_24dir_n16_jdense96": res_isl,
        "nmax_convergence_16_20_24_jdense96": res_nm,
        "mu2_and_weinberg_edges_clean": res_mu,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route2_w2_volume.remote(out)
    out_path = ART_DIR / "route2_wave2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route2 wave2 JSON!"

    print(f"\n=== Route 2 Wave 2 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===", flush=True)
    for k2s, idat in res_isl.items():
        print(f"  [CleanIsland k2={k2s}] n_v={idat['n_vertices']}/24 area={idat['area']:.3e} worst_S={idat['worst_dense_S']:.5f}")
    for mr in res_mu:
        print(f"  [mu2={mr['mu2']:.3f}] edge0.98_u={mr['edges_undressed']['0.98']['g00']} edge0.98_d={mr['edges_ir_dressed']['0.98']['g00']}")
