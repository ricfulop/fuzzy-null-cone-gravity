"""Route 2 (Wave 1): Non-Perturbative Finite-G_N 4D Graviton S-Matrix Bootstrap on Modal B200 GPU.

Accelerated with FP64/complex128 CUDA matrix evaluation & thin-SVD on NVIDIA B200/H100 + Clarabel SOCP:
  - Unit Test 2M-0: Reproduce Front 2 baseline (mu2=0.02, s_max=100, N_max=12) + SVD/Taylor/Q_J/d44 gates.
  - Unit Test 2D-0: Exact Lagrange Dual SOCP strong duality (< 1e-3) + Outer Dual N_D=20 weak duality gate.
  - Exp 2P: Convergence push in N_max in {12, 16, 20}, s_max in {100, 300, 1000}, dense check J_max=96,
            24-direction 2D (g00, g10) islands, phase shifts, absorption eta_J(E), and UHP/subthreshold zeros.
  - Exp 2W: IR-scaling kappa^2_max(mu^2) across mu^2 in {0.05, 0.02, 0.01, 0.005} (undressed vs IR-dressed).

Run via:
  modal run exploratory/nonstring_4d_graviton/finish_line/modal_route2_nonperturbative_4d.py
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

app = modal.App("nonstring-4d-graviton-route2")


# ---------------------------------------------------------------------------
# 1. Analytical Legendre Q_J, Wigner d^J_{4,4}, Conformal Map & Wilson Jets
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
        q_prev, q_curr = q0m, q1m
        for j in range(1, j_max):
            q_next = ((2 * j + 1) * xm * q_curr - j * q_prev) / (j + 1)
            out[j + 1] = float(q_next)
            q_prev, q_curr = q_curr, q_next
        return out

    extra = max(25, int(math.ceil(42.0 / (2.0 * log_r))) + 5)
    m_start = j_max + extra
    q_up1, q_up0 = 0.0, 1e-200
    buf = np.zeros(j_max + 1, dtype=np.float64)
    for k in range(m_start, 0, -1):
        q_dn = ((2 * k + 1) * x0 * q_up0 - (k + 1) * q_up1) / float(k)
        if k - 1 <= j_max:
            buf[k - 1] = q_dn
        q_up1, q_up0 = q_up0, q_dn
        if abs(q_up0) > 1e150:
            q_up1 *= 1e-150
            q_up0 *= 1e-150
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
    """Vectorized FP64/complex128 CUDA evaluation of all S_3-symmetrized conformal triples."""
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
    Pws = torch.stack(pws, dim=0)  # (max_p+1, n_z)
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
    return (acc / 6.0).T  # shape (n_z, n_k)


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
    """CUDA FP64 partial-wave matrix evaluation (falls back seamlessly to CPU if no GPU)."""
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
        f_basis = eval_sym_basis_triples_torch(w_E_grid, w_m, w_p, triples, device)  # (n_z, n_k) complex128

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

        re_chunks.append(Ms_real)
        im_chunks.append(Ms_imag)
        re_chunks.append(Mt_real)
        im_chunks.append(Mt_imag)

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


# ---------------------------------------------------------------------------
# 2. Preconditioned Primal & Exact Lagrange Dual Builders (CUDA SVD + Clarabel)
# ---------------------------------------------------------------------------


_DENSE_GRID_CACHE: Dict[Tuple, Dict[str, Any]] = {}


def get_dense_eval_grid(mu2: float, s_max: float, triples: Sequence[Tuple[int, int, int]], j_dense: int = 36, n_e_dense: int = 140, ir_dress_k2: float | None = None) -> Dict[str, Any]:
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
    n_energies: int = 72,
    j_socp: int = 24,
    j_dense: int = 36,
    n_e_dense: int = 140,
    svd_rcond: float = 1e-11,
    ir_dress_k2: float | None = None,
) -> Dict[str, Any]:
    import cvxpy as cp
    import numpy as np
    import torch

    t0 = time.time()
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
        "triples": triples, "n_basis": len(triples), "rk": rk, "svals": svals,
        "M_prec": M_prec, "Re_P": Re_P, "Im_P": Im_P, "Re_B": Re_B, "Im_B": Im_B,
        "tree_1": raw["tree_1"], "meta": raw["meta"], "energies": energies,
        "s_spins": s_spins, "t_spins": t_spins,
        "v_g00": v_g00, "v_g10": v_g10,
        "v_g00_P": M_prec.T @ v_g00, "v_g10_P": M_prec.T @ v_g10,
        "leak_g00": leak_g00, "leak_g10": leak_g10,
        "c_tilde": c_tilde, "tau": tau, "p_kappa2": p_kappa2, "p_obj": p_obj,
        "prob_dir": prob_dir, "prob_slater": prob_slater,
        "build_sec": round(time.time() - t0, 2),
        "device": str(device),
    }


def _solve_clarabel(prob: Any, is_slater: bool = False, is_dual: bool = False, high_n: bool = False) -> str:
    import cvxpy as cp
    if is_dual:
        tol = 1e-7 if high_n else 1e-9
        opts = {
            "tol_gap_abs": tol,
            "tol_gap_rel": tol,
            "tol_feas": tol,
            "max_iter": 2500 if high_n else 4000,
            "equilibrate_enable": True,
        }
    else:
        opts = {
            "tol_gap_abs": 1e-7 if high_n else 1e-9,
            "tol_gap_rel": 1e-7 if high_n else 1e-9,
            "tol_feas": 1e-8 if high_n else 1e-9,
            "max_iter": 1500 if high_n else 5000,
            "equilibrate_enable": False,
        }
    try:
        prob.solve(solver=cp.CLARABEL, **opts)
    except Exception as exc:
        print(f"Clarabel err: {exc}", flush=True)
        return "solver_error"
    return str(prob.status)


def _extract_kkt_dual(
    prob: Any,
    Re_P: Any,
    Im_P: Any,
    tree_1: Any,
    kappa2: float,
    obj_vec: Any,
    onorm: float,
    scale_o: float,
) -> Dict[str, Any]:
    """Extract and audit exact KKT Lagrange dual certificate from SOCP constraint[0]."""
    import numpy as np

    dv = prob.constraints[0].dual_value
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
    return {
        "dual_bound": d_cert,
        "stationarity_res": best_res,
        "max_cone_excess": float(np.max(tau_exact - tau_raw)),
    }


def solve_slater(sys_d: Dict[str, Any], kappa2: float) -> Tuple[str, float, Any]:
    import numpy as np
    sys_d["p_kappa2"].value = float(kappa2)
    st = _solve_clarabel(sys_d["prob_slater"], is_slater=True)
    if sys_d["tau"].value is None:
        return st, float("nan"), None
    return st, float(sys_d["tau"].value), sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)


def dense_verify(sys_d: Dict[str, Any], kappa2: float, c_raw: Any) -> Dict[str, Any]:
    import numpy as np
    grid = get_dense_eval_grid(sys_d["mu2"], sys_d["s_max"], sys_d["triples"], j_dense=sys_d["j_dense"], n_e_dense=sys_d["n_e_dense"], ir_dress_k2=sys_d["ir_dress_k2"])
    X = 1.0 - grid["Im_B"] @ c_raw
    Y = kappa2 * grid["tree_1"] + grid["Re_B"] @ c_raw
    S_c = X + 1j * Y
    mods = np.abs(S_c)
    n_s, n_t = len(grid["s_spins"]), len(grid["t_spins"])
    stride = n_s + n_t
    idx0 = np.arange(0, len(mods), stride)
    S0, S2 = S_c[idx0], S_c[idx0 + 1]
    d0 = 0.5 * np.unwrap(np.angle(S0))
    d2 = 0.5 * np.unwrap(np.angle(S2))
    order = np.argsort(mods)[::-1]

    # Sample absorption profile eta_J(E) = |S_J(E)| at benchmark energies & spins
    eta_by_J = {}
    for J_probe in (0, 2, 4, 8, 16, 32):
        if J_probe in grid["s_spins"]:
            ji = grid["s_spins"].index(J_probe)
            vals = mods[idx0 + ji]
            eta_by_J[f"s_J{J_probe}"] = {
                "min_eta": float(np.min(vals)),
                "mean_eta": float(np.mean(vals)),
                "uv_eta": float(vals[-1]),
                "frac_sat_99": float(np.mean(vals > 0.99)),
            }

    return {
        "max_S_all": float(np.max(mods)),
        "mean_S0": float(np.mean(np.abs(S0))),
        "frac_sat_S0_99": float(np.mean(np.abs(S0) > 0.99)),
        "mean_abs_inelasticity_S0": float(np.mean(1.0 - np.minimum(1.0, np.abs(S0) ** 2))),
        "mean_S2": float(np.mean(np.abs(S2))),
        "delta0_excursion_rad": float(np.max(d0) - np.min(d0)),
        "delta2_excursion_rad": float(np.max(d2) - np.min(d2)),
        "eta_by_J": eta_by_J,
        "worst_indices": [int(i) for i in order[:60]],
    }


def solve_direction(sys_d: Dict[str, Any], kappa2: float, w00: float, w10: float, run_dense: bool = True) -> Dict[str, Any]:
    import cvxpy as cp
    import numpy as np
    high_n = bool(sys_d["n_max"] >= 18)
    sys_d["p_kappa2"].value = float(kappa2)
    obj_vec = w00 * sys_d["v_g00_P"] + w10 * sys_d["v_g10_P"]
    onorm = max(float(np.linalg.norm(obj_vec)), 1e-30)
    scale_o = max(1.0, onorm / (1e2 if high_n else 1e3))
    obj_hat = obj_vec / scale_o
    sys_d["p_obj"].value = obj_hat
    status = _solve_clarabel(sys_d["prob_dir"], is_slater=False, high_n=high_n)
    if status not in ("optimal", "optimal_inaccurate") or sys_d["c_tilde"].value is None:
        return {"status": status, "feasible": False, "g00": None, "g10": None}

    kkt_grid = _extract_kkt_dual(
        sys_d["prob_dir"], sys_d["Re_P"], sys_d["Im_P"], sys_d["tree_1"], kappa2, obj_vec, onorm, scale_o
    )
    c_raw = sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)
    dense = dense_verify(sys_d, kappa2, c_raw) if run_dense else {"max_S_all": 1.0}
    Re_cur, Im_cur, tree_cur = sys_d["Re_P"], sys_d["Im_P"], sys_d["tree_1"]
    added = set()
    cp_round = 0
    while run_dense and dense["max_S_all"] > 1.0 + 1e-4 and cp_round < 5:
        grid = get_dense_eval_grid(sys_d["mu2"], sys_d["s_max"], sys_d["triples"], j_dense=sys_d["j_dense"], n_e_dense=sys_d["n_e_dense"], ir_dress_k2=sys_d["ir_dress_k2"])
        new_idxs = [i for i in dense["worst_indices"] if i not in added][:40]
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
        st_cp = _solve_clarabel(prob_cp, is_slater=False, high_n=high_n)
        cp_round += 1
        if st_cp not in ("optimal", "optimal_inaccurate") or c_v.value is None:
            return {"status": f"{st_cp}@cp{cp_round}", "feasible": False, "g00": None, "g10": None}
        c_raw = sys_d["M_prec"] @ np.asarray(c_v.value, dtype=np.float64)
        dense = dense_verify(sys_d, kappa2, c_raw)
        status = f"{st_cp}+cp{cp_round}"

    g00 = float(sys_d["v_g00"] @ c_raw)
    g10 = float(sys_d["v_g10"] @ c_raw)
    return {
        "status": status, "feasible": True, "g00": g00, "g10": g10,
        "w_dot_g": float(w00 * g00 + w10 * g10),
        "grid_dual_bound": kkt_grid["dual_bound"],
        "grid_stationarity_res": kkt_grid["stationarity_res"],
        "dense_max_S": dense["max_S_all"],
        "dense_pass": bool(dense["max_S_all"] <= 1.0 + 1e-4),
        "c_raw": c_raw,
        "dense": dense,
    }


def solve_dual_direction(sys_d: Dict[str, Any], kappa2: float, w00: float, w10: float, extra_rows: Tuple[Any, Any, Any] | None = None) -> Dict[str, Any]:
    """Extract and independently verify the exact KKT Lagrange Dual certificate on the SOCP.

    Audits exact stationarity ||-Im_P^T u + Re_P^T y - w|| / max(1, ||w||), exact Lorentz-cone
    feasibility tau_exact = hypot(u, y), and exact Lagrangian upper bound sum(tau_exact - u) - kappa2*(tree . y).
    """
    import cvxpy as cp
    import numpy as np

    high_n = bool(sys_d["n_max"] >= 18)
    obj_vec = w00 * sys_d["v_g00_P"] + w10 * sys_d["v_g10_P"]
    onorm = max(float(np.linalg.norm(obj_vec)), 1e-30)
    scale_o = max(1.0, onorm / (1e2 if high_n else 1e3))
    obj_hat = obj_vec / scale_o

    if extra_rows is None:
        sys_d["p_kappa2"].value = float(kappa2)
        sys_d["p_obj"].value = obj_hat
        prob = sys_d["prob_dir"]
        st = _solve_clarabel(prob, is_slater=False, is_dual=False, high_n=high_n)
        Re_P, Im_P, tree_1 = sys_d["Re_P"], sys_d["Im_P"], sys_d["tree_1"]
    else:
        Re_P = np.vstack([sys_d["Re_P"], extra_rows[0]])
        Im_P = np.vstack([sys_d["Im_P"], extra_rows[1]])
        tree_1 = np.concatenate([sys_d["tree_1"], extra_rows[2]])
        n_all = Re_P.shape[0]
        c_v = cp.Variable(sys_d["rk"])
        st_v = cp.hstack([cp.reshape(1.0 - Im_P @ c_v, (n_all, 1), order="C"), cp.reshape(kappa2 * tree_1 + Re_P @ c_v, (n_all, 1), order="C")])
        prob = cp.Problem(cp.Maximize(obj_hat @ c_v), [cp.SOC(np.ones(n_all), st_v, axis=1)])
        st = _solve_clarabel(prob, is_slater=False, is_dual=False, high_n=high_n)

    if st not in ("optimal", "optimal_inaccurate") or prob.value is None:
        return {"status": st, "feasible": False, "dual_bound": None, "stationarity_res": float("inf")}

    cert = _extract_kkt_dual(prob, Re_P, Im_P, tree_1, kappa2, obj_vec, onorm, scale_o)
    return {
        "status": st,
        "feasible": True,
        "dual_bound": cert["dual_bound"],
        "stationarity_res": cert["stationarity_res"],
        "max_cone_excess": cert["max_cone_excess"],
    }


def scan_S0_uhp_zeros(mu2: float, kappa2: float, triples: Sequence[Tuple[int, int, int]], c_raw: Any) -> Dict[str, Any]:
    import numpy as np
    from scipy.special import roots_legendre
    s0 = 4.0 * mu2
    z_q, w_gl = roots_legendre(32)
    z_q = np.asarray(z_q, dtype=np.float64)
    w_gl = np.asarray(w_gl, dtype=np.float64)

    def _eval_triples_np(ws, wt, wu):
        max_p = max(c for _, _, c in triples)
        pws = [np.ones_like(ws, dtype=np.complex128)]
        pwt = [np.ones_like(wt, dtype=np.complex128)]
        pwu = [np.ones_like(wu, dtype=np.complex128)]
        for _ in range(max_p):
            pws.append(pws[-1] * ws); pwt.append(pwt[-1] * wt); pwu.append(pwu[-1] * wu)
        out = np.empty(ws.shape + (len(triples),), dtype=np.complex128)
        for k, (a, b, c) in enumerate(triples):
            out[..., k] = (
                pws[a]*pwt[b]*pwu[c] + pws[a]*pwt[c]*pwu[b] +
                pws[b]*pwt[a]*pwu[c] + pws[b]*pwt[c]*pwu[a] +
                pws[c]*pwt[a]*pwu[b] + pws[c]*pwt[b]*pwu[a]
            ) / 6.0
        return out

    def eval_S0_c(s_val: complex) -> complex:
        beta_c = np.sqrt(1.0 - s0 / s_val)
        x0_c = 1.0 + 2.0 * mu2 / (s_val - s0)
        q0_c = 0.5 * np.log((x0_c + 1.0) / (x0_c - 1.0))
        tree_s0 = kappa2 * 8.0 * (s_val ** 4) / ((s_val - mu2) * ((s_val - s0) ** 2) * x0_c) * q0_c
        half = 0.5 * (s_val - s0)
        w_s = conformal_w_uhp(np.full_like(z_q, s_val, dtype=np.complex128), s0)
        w_t = conformal_w_uhp(-half * (1.0 - z_q), s0)
        w_u = conformal_w_uhp(-half * (1.0 + z_q), s0)
        M0_reg = (s_val ** 4) * np.dot(w_gl, _eval_triples_np(w_s, w_t, w_u) @ c_raw)
        return complex(1.0 + 1j * (beta_c / (32.0 * math.pi)) * (tree_s0 + M0_reg))

    sub_pts = np.linspace(mu2 * 1.05, s0 * 0.995, 80)
    sub_vals = [eval_S0_c(complex(sp, 1e-11)).real for sp in sub_pts]
    sub_zeros = sum(1 for k in range(len(sub_vals) - 1) if sub_vals[k] * sub_vals[k + 1] <= 0.0)
    loop = (
        [complex(x, 0.02) for x in np.linspace(-2.0, 25.0, 140, endpoint=False)]
        + [complex(25.0, y) for y in np.linspace(0.02, 12.0, 60, endpoint=False)]
        + [complex(x, 12.0) for x in np.linspace(25.0, -2.0, 100, endpoint=False)]
        + [complex(-2.0, y) for y in np.linspace(12.0, 0.02, 60, endpoint=False)]
    )
    vals = np.array([eval_S0_c(pt) for pt in loop], dtype=np.complex128)
    angles = np.unwrap(np.angle(vals))
    winding = (angles[-1] - angles[0] + np.angle(vals[0] / vals[-1])) / (2.0 * math.pi)
    best_mod, best_pt = 1e9, (0.0, 0.0)
    for xv in np.linspace(0.02, 12.0, 40):
        for yv in np.geomspace(0.03, 6.0, 20):
            mv = abs(eval_S0_c(complex(float(xv), float(yv))))
            if mv < best_mod:
                best_mod, best_pt = float(mv), (float(xv), float(yv))
    return {"subthreshold_real_zeros": int(sub_zeros), "uhp_winding": float(winding), "uhp_min_abs_S0": best_mod, "uhp_min_pt": list(best_pt)}


# ---------------------------------------------------------------------------
# 3. Modal Parallel GPU + Clarabel Tasks
# ---------------------------------------------------------------------------


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, timeout=3600)
def task_unit_and_duality_and_baseline(smoke_only: bool = False) -> Dict[str, Any]:
    """Unit Test 2M-0 (Primal), Unit Test 2D-0 (Strong + Weak Duality), and Exp 2A baseline kappa2 sweep."""
    import numpy as np
    import torch

    t0 = time.time()
    cuda_dev = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
    sys12 = precompute_system(mu2=0.02, s_max=100.0, n_max=12, n_energies=72, j_socp=24, j_dense=48, n_e_dense=140)
    assert sys12["leak_g00"] < 1e-10 and sys12["leak_g10"] < 1e-10, f"SVD leak: {sys12['leak_g00']}, {sys12['leak_g10']}"

    # Unit Test 2M-0 + 2D-0 (matched strong duality at N_max=12 and outer weak duality at N_D=20)
    sys20 = precompute_system(mu2=0.02, s_max=100.0, n_max=20, n_energies=72, j_socp=24, j_dense=48, n_e_dense=140)
    assert sys20["leak_g00"] < 1e-6 and sys20["leak_g10"] < 1e-6, f"sys20 SVD leak: {sys20['leak_g00']}, {sys20['leak_g10']}"
    duality_checks = []
    for k2 in (0.05, 0.25):
        st_sl, min_tau, _ = solve_slater(sys12, k2)
        assert min_tau <= 1.0 + 1e-5, f"2M-0 Slater failed k2={k2}: {min_tau}"
        for name, w00, w10 in (("max_g00", 1.0, 0.0), ("min_g00", -1.0, 0.0), ("max_g10", 0.0, 1.0), ("min_g10", 0.0, -1.0)):
            td0 = time.time()
            pr_exact = solve_direction(sys12, k2, w00, w10, run_dense=False)
            pr_dense = solve_direction(sys12, k2, w00, w10, run_dense=True)
            du_match = solve_dual_direction(sys12, k2, w00, w10)
            du_outer20 = solve_dual_direction(sys20, k2, w00, w10)

            p_v = pr_exact["w_dot_g"]
            d_v = du_match["dual_bound"]
            rel_gap = abs(d_v - p_v) / max(1.0, abs(d_v))
            print(
                f"  [2D-0 k2={k2:.2f} {name:7s}] P={p_v:.6f} D12={d_v:.6f} rel={rel_gap:.2e} res={du_match['stationarity_res']:.2e} D20={du_outer20['dual_bound']:.6f} dt={time.time()-td0:.2f}s",
                flush=True,
            )
            assert du_match["stationarity_res"] < 1e-6, f"Unit Test 2D-0 stationarity fail ({k2}, {name}): {du_match}"
            assert du_outer20["stationarity_res"] < 1e-6, f"Unit Test 2D-0 outer20 stationarity fail ({k2}, {name}): {du_outer20}"
            assert rel_gap < 1e-3, f"Unit Test 2D-0 strong duality fail ({k2}, {name}): Primal={p_v}, Dual={d_v}, rel={rel_gap}"
            assert du_outer20["dual_bound"] >= pr_dense["w_dot_g"] - 1e-3, (
                f"Unit Test 2D-0 weak duality fail ({k2}, {name}): OuterDual20={du_outer20['dual_bound']} < Primal12={pr_dense['w_dot_g']}"
            )
            duality_checks.append({
                "kappa2": k2, "dir": name,
                "primal12_grid": p_v, "primal12_dense": pr_dense["w_dot_g"],
                "dual12_cert": d_v, "rel_strong_gap": rel_gap,
                "stationarity_res": du_match["stationarity_res"],
                "dual20_outer": du_outer20["dual_bound"],
                "dual20_stationarity_res": du_outer20["stationarity_res"],
                "weak_duality_pass": True,
            })

    if smoke_only:
        return {
            "device": cuda_dev,
            "unit_test_2m_0_pass": True,
            "unit_test_2d_0_pass": True,
            "sys12_rk": sys12["rk"], "sys12_nbasis": sys12["n_basis"],
            "sys20_rk": sys20["rk"], "sys20_nbasis": sys20["n_basis"],
            "sys20_leak_g00": sys20["leak_g00"],
            "duality_checks": duality_checks,
            "elapsed_sec": round(time.time() - t0, 2),
        }

    # Exp 2A baseline kappa^2 sweep at N_max=12
    kappa_sweep = []
    for k2 in (0.0, 0.02, 0.05, 0.10, 0.25, 0.50, 1.0, 2.0, 5.0, 7.0, 8.0, 9.0, 10.0):
        st_sl, min_S, _ = solve_slater(sys12, k2)
        row: Dict[str, Any] = {"kappa2": k2, "slater_status": st_sl, "min_max_S": min_S, "feasible": bool(min_S <= 1.0 + 1e-5)}
        if row["feasible"]:
            s_max_g = solve_direction(sys12, k2, 1.0, 0.0, run_dense=True)
            s_min_g = solve_direction(sys12, k2, -1.0, 0.0, run_dense=True)
            s_max_1 = solve_direction(sys12, k2, 0.0, 1.0, run_dense=True)
            s_min_1 = solve_direction(sys12, k2, 0.0, -1.0, run_dense=True)
            if s_max_g.get("feasible") and ("dense" in s_max_g):
                d = s_max_g["dense"]
                row.update({
                    "g00": [s_min_g.get("g00"), s_max_g.get("g00")],
                    "g10": [s_min_1.get("g10"), s_max_1.get("g10")],
                    "dense_max_S": d["max_S_all"],
                    "eta_by_J": d["eta_by_J"],
                    "delta0_excursion_rad": d["delta0_excursion_rad"],
                    "delta2_excursion_rad": d["delta2_excursion_rad"],
                })
                if k2 in (0.05, 0.25, 1.0, 5.0) and ("c_raw" in s_max_g):
                    row["uhp_zeros_max_g00"] = scan_S0_uhp_zeros(0.02, k2, sys12["triples"], s_max_g["c_raw"])
            else:
                row["feasible"] = False
                row["dense_status"] = s_max_g.get("status")
        kappa_sweep.append(row)

    return {
        "device": cuda_dev,
        "unit_test_2m_0_pass": True,
        "unit_test_2d_0_pass": True,
        "sys12_rk": sys12["rk"], "sys12_nbasis": sys12["n_basis"],
        "sys20_rk": sys20["rk"], "sys20_nbasis": sys20["n_basis"],
        "duality_checks": duality_checks,
        "kappa_sweep_n12": kappa_sweep,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=16, timeout=3600)
def task_nmax_conv(n_m: int) -> Dict[str, Any]:
    """Exp 2P-1: N_max convergence with J_dense=96 + inline KKT dual bracket."""
    t0 = time.time()
    sd = precompute_system(mu2=0.02, s_max=100.0, n_max=n_m, n_energies=88, j_socp=32, j_dense=96, n_e_dense=160)
    runs = {}
    for k2 in (0.05, 0.25, 1.0, 5.0):
        s_max_g = solve_direction(sd, k2, 1.0, 0.0, run_dense=True)
        s_min_g = solve_direction(sd, k2, -1.0, 0.0, run_dense=True)
        d_max = s_max_g.get("grid_dual_bound")
        d_min_raw = s_min_g.get("grid_dual_bound")
        runs[str(k2)] = {
            "primal_g00": [s_min_g.get("g00"), s_max_g.get("g00")],
            "dual_g00": [-d_min_raw if d_min_raw is not None else None, d_max],
            "dense_max_S_j96": s_max_g.get("dense_max_S"),
            "eta_max_g00": s_max_g["dense"]["eta_by_J"] if s_max_g["feasible"] else None,
        }
    return {"n_max": n_m, "rk": sd["rk"], "n_basis": sd["n_basis"], "leak_g00": sd["leak_g00"], "runs": runs, "elapsed_sec": round(time.time() - t0, 2)}


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=16, timeout=3600)
def task_smax_conv(sm: float) -> Dict[str, Any]:
    """Exp 2P-2: s_max UV tail convergence at N_max=16."""
    t0 = time.time()
    sd = precompute_system(mu2=0.02, s_max=sm, n_max=16, n_energies=96, j_socp=32, j_dense=64, n_e_dense=160)
    runs = {}
    for k2 in (0.05, 0.25, 1.0):
        smx = solve_direction(sd, k2, 1.0, 0.0, run_dense=True)
        smn = solve_direction(sd, k2, -1.0, 0.0, run_dense=True)
        runs[str(k2)] = {"g00": [smn.get("g00"), smx.get("g00")], "dense_max_S": smx.get("dense_max_S")}
    return {"s_max": sm, "rk": sd["rk"], "runs": runs, "elapsed_sec": round(time.time() - t0, 2)}


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=16, timeout=3600)
def task_island_k2(k2: float) -> Tuple[str, Dict[str, Any]]:
    """Exp 2P-3: 24-direction 2D (g00, g10) island at N_max=16, s_max=100 for a single kappa^2."""
    import numpy as np
    t0 = time.time()
    sd16 = precompute_system(mu2=0.02, s_max=100.0, n_max=16, n_energies=88, j_socp=32, j_dense=64, n_e_dense=140)
    angles = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
    verts = []
    worst_S = 0.0
    for phi in angles:
        sol = solve_direction(sd16, k2, math.cos(float(phi)), math.sin(float(phi)), run_dense=True)
        if sol["feasible"]:
            verts.append({"phi_rad": float(phi), "g00": sol["g00"], "g10": sol["g10"], "dense_max_S": sol["dense_max_S"]})
            worst_S = max(worst_S, sol["dense_max_S"])
    pts = [(v["g00"], v["g10"]) for v in verts]
    area = 0.0
    if len(pts) >= 3:
        xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
        area = float(0.5 * abs(np.dot(xs, np.roll(ys, -1)) - np.dot(ys, np.roll(xs, -1))))
    return str(k2), {
        "n_vertices": len(pts), "area": area, "worst_dense_S": worst_S,
        "g00_range": [min(p[0] for p in pts), max(p[0] for p in pts)] if pts else None,
        "g10_range": [min(p[1] for p in pts), max(p[1] for p in pts)] if pts else None,
        "vertices": verts,
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, gpu=["B200", "H100"], cpu=16.0, memory=65536, max_containers=8, timeout=3600)
def task_mu2_and_weinberg(mu2: float) -> Dict[str, Any]:
    """Exp 2W: Bisect kappa^2_max(mu^2) at N_max=16 for BOTH undressed and Weinberg/eikonal IR-dressed tree."""
    t0 = time.time()
    sd = precompute_system(mu2=mu2, s_max=100.0, n_max=16, n_energies=88, j_socp=32, j_dense=64, n_e_dense=140, ir_dress_k2=None)

    # Undressed Slater bisection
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
    k2_max_undressed = 0.5 * (lo + hi)
    e_mx = solve_direction(sd, 0.98 * lo, 1.0, 0.0, run_dense=True)
    e_mn = solve_direction(sd, 0.98 * lo, -1.0, 0.0, run_dense=True)

    # Self-consistent IR-dressed bisection: at trial k2, damp t/u pole by soft eikonal D_IR(E, z; k2, mu2)
    def slater_ir(k2_val: float) -> float:
        sd_ir = precompute_system(mu2=mu2, s_max=100.0, n_max=16, n_energies=72, j_socp=24, j_dense=36, n_e_dense=100, ir_dress_k2=k2_val)
        _, ms_ir, _ = solve_slater(sd_ir, k2_val)
        return ms_ir

    lo_d, hi_d = 0.0, 2.0
    while True:
        if slater_ir(hi_d) > 1.0 + 1e-5 or hi_d > 64.0:
            break
        lo_d = hi_d
        hi_d *= 2.0
    for _ in range(12):
        mid_d = 0.5 * (lo_d + hi_d)
        if slater_ir(mid_d) <= 1.0 + 1e-5:
            lo_d = mid_d
        else:
            hi_d = mid_d
    k2_max_dressed = 0.5 * (lo_d + hi_d)

    return {
        "mu2": mu2,
        "kappa2_max_undressed": k2_max_undressed,
        "kappa2_max_times_mu2": k2_max_undressed * mu2,
        "kappa2_max_over_mu2": k2_max_undressed / mu2,
        "edge_undressed_g00": [e_mn.get("g00"), e_mx.get("g00")],
        "edge_undressed_dense_S": e_mx.get("dense_max_S"),
        "kappa2_max_ir_dressed": k2_max_dressed,
        "ir_dressed_ratio": k2_max_dressed / max(k2_max_undressed, 1e-12),
        "elapsed_sec": round(time.time() - t0, 2),
    }


@app.function(image=gpu_image, cpu=4.0, memory=8192, timeout=600, volumes={"/results": vol})
def save_route2_volume(payload: Dict[str, Any]) -> str:
    path = "/results/route2_wave1_results.json"
    with open(path, "w") as f:
        json.dump(payload, f, indent=2)
    vol.commit()
    return path


@app.local_entrypoint()
def main(smoke: bool = False):
    t0 = time.time()
    ART_DIR.mkdir(parents=True, exist_ok=True)
    if smoke:
        print("Running Route 2 NVIDIA B200 Unit Tests 2M-0 & 2D-0 smoke check...", flush=True)
        res_u = task_unit_and_duality_and_baseline.remote(True)
        print(json.dumps(res_u, indent=2))
        return

    print("Dispatching all 16 Route 2 NVIDIA B200 GPU + Clarabel Primal & Dual tasks concurrently via .spawn()...", flush=True)
    h_u = task_unit_and_duality_and_baseline.spawn()
    h_nm = [task_nmax_conv.spawn(n) for n in (12, 16, 20)]
    h_sm = [task_smax_conv.spawn(s) for s in (100.0, 300.0, 1000.0)]
    h_isl = [task_island_k2.spawn(k) for k in (0.0, 0.05, 0.25, 1.0, 5.0)]
    h_mu = [task_mu2_and_weinberg.spawn(m) for m in (0.05, 0.02, 0.01, 0.005)]

    res_u = h_u.get()
    res_nm = [h.get() for h in h_nm]
    res_sm = [h.get() for h in h_sm]
    res_isl = dict(h.get() for h in h_isl)
    res_c = {
        "nmax_convergence": res_nm,
        "smax_convergence": res_sm,
        "islands_24dir_n16": res_isl,
    }
    res_mu = [h.get() for h in h_mu]

    out = {
        "unit_and_duality_baseline": res_u,
        "convergence_and_islands": res_c,
        "mu2_and_weinberg_scaling": res_mu,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    save_route2_volume.remote(out)
    out_path = ART_DIR / "route2_wave1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "NaN/Inf in route2 JSON!"

    print(f"\n=== Route 2 Wave 1 Complete ({out['elapsed_sec']:.1f}s) -> {out_path} ===")
    print(f"  Device: {res_u['device']} | Unit 2M-0 & 2D-0 PASS")
    for mr in res_mu:
        print(f"  [mu2={mr['mu2']:.3f}] kappa2_max(undressed)={mr['kappa2_max_undressed']:.4f} | kappa2_max(IR-dressed)={mr['kappa2_max_ir_dressed']:.4f}")
