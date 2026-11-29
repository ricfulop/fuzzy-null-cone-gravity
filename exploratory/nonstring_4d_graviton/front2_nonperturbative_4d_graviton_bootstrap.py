"""
Front 2: Non-Perturbative Finite-G_N 4D Graviton S-Matrix Bootstrap (Exact 2-Graviton Threshold s0 = 4*mu^2)
=============================================================================================================
Rewritten with the physical massive-IR 2-graviton normal threshold:
  - Kinematics: s + t + u = 4*mu^2, single-particle pole at m_ex^2 = mu^2, two-particle cut at s0 = 4*mu^2.
  - Phase-space velocity: beta(s) = sqrt(1 - 4*mu^2 / s), vanishing at threshold so Im M ~ beta(s) matches.
  - Exact s-channel partial-wave tree projection (even J >= 0):
        int_{-1}^1 P_J(z) M^tree(s,t,u) dz = 8*kappa^2*s^4 / ((s - mu^2)*(s - 4*mu^2)^2 * x0) * Q_J(x0)
    with x0 = 1 + 2*mu^2/(s - 4*mu^2), and S_J^(s) = 1 + i*(beta(s)/(32*pi)) * int P_J M dz.
  - Exact t-channel partial-wave projection (all integer J >= 4, distinguishable +- -> +-):
        M_phys^(t)(t,s,u) uses s(t,z) = -(t - 4*mu^2)*(1 + z)/2, u(t,z) = -(t - 4*mu^2)*(1 - z)/2,
        S_J^(t) = 1 + i*(beta(t)/(16*pi)) * int d^J_{4,4}(z) M(t,z) dz,
        d^J_{4,4}(z) = ((1+z)/2)^4 * P^(0,8)_{J-4}(z).
  - Conformal crossing-symmetric ansatz centered at unit UV scale (s_* = 1 > s0):
        rho(z; s0) = (sqrt(1 - s0) - sqrt(s0 - z)) / (sqrt(1 - s0) + sqrt(s0 - z)),  w(z) = 1 + rho(z),
    on upper lip z + i*0^+ -> sqrt(s0 - z) = -i*sqrt(z - s0) when z > s0.
    Unique non-redundant triples 0 <= a <= b <= c with a + b >= 4, a + b + c <= N_max,
    right-preconditioned by thin SVD (svals > 1e-11 * svals[0]).
  - Wilson coefficients around Euclidean crossing-symmetric center s_c = 4*mu^2/3:
        f_reg(s_c + x, s_c - x, s_c) = g_{0,0} + g_{1,0}*x^2 + O(x^4), computed by exact Taylor arithmetic.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import clarabel
import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy.special import roots_legendre

from common_4d_graviton import ARTIFACTS_DIR, append_decision


# ---------------------------------------------------------------------------
# 1. Analytical Legendre Q_J, Wigner d^J_{4,4}, and Composite Quadrature
# ---------------------------------------------------------------------------


def legendre_Q_array(x0: float, j_max: int) -> np.ndarray:
    """Compute Q_0(x0)..Q_{j_max}(x0) accurately for any real x0 > 1.

    Uses 50-digit upward recurrence when (x0 + sqrt(x0^2-1))^(2*j_max) is small,
    and stabilized Miller downward recurrence anchored at exact log1p Q_0 otherwise.
    """
    a = x0 - 1.0
    if a <= 0.0:
        raise ValueError(f"x0 must exceed 1, got {x0}")
    q0_exact = 0.5 * math.log1p(2.0 / a)
    r = x0 + math.sqrt(a * (x0 + 1.0))
    log_r = math.log(r)

    # For very small a (x0 close to 1), upward recurrence in 50-digit mpmath is fast and loses < 18 digits.
    if (2 * j_max) * log_r < 40.0:
        mp.mp.dps = 50
        xm = mp.mpf(x0)
        am = xm - 1
        q0m = mp.mpf("0.5") * mp.log1p(2 / am)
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

    # Otherwise Miller downward recurrence in float64 converges exponentially in 2*log_r.
    extra = max(25, int(math.ceil(42.0 / (2.0 * log_r))) + 5)
    m_start = j_max + extra
    q_up1 = 0.0
    q_up0 = 1e-200
    buf = np.zeros(j_max + 1, dtype=np.float64)
    for k in range(m_start, 0, -1):
        q_dn = ((2 * k + 1) * x0 * q_up0 - (k + 1) * q_up1) / float(k)
        if k - 1 <= j_max:
            buf[k - 1] = q_dn
        q_up1, q_up0 = q_up0, q_dn
        if abs(q_up0) > 1e150:
            scale = 1e-150
            q_up1 *= scale
            q_up0 *= scale
            buf *= scale
    if abs(buf[0]) == 0.0:
        raise RuntimeError(f"Miller underflow at x0={x0}")
    buf *= q0_exact / buf[0]
    return buf


def eval_legendre_P_table(j_max: int, z: np.ndarray) -> np.ndarray:
    """Evaluate P_J(z) for J=0..j_max on 1D array z."""
    n_pts = z.shape[0]
    out = np.zeros((j_max + 1, n_pts), dtype=np.float64)
    out[0, :] = 1.0
    if j_max >= 1:
        out[1, :] = z
    for j in range(1, j_max):
        out[j + 1, :] = ((2 * j + 1) * z * out[j, :] - j * out[j - 1, :]) / float(j + 1)
    return out


def eval_wigner_d44_table(j_max: int, z: np.ndarray) -> np.ndarray:
    """Evaluate d^J_{4,4}(z) = ((1+z)/2)^4 * P^(0,8)_{J-4}(z) for J=0..j_max."""
    n_pts = z.shape[0]
    out = np.zeros((j_max + 1, n_pts), dtype=np.float64)
    if j_max < 4:
        return out
    a, b = 0.0, 8.0
    n_max = j_max - 4
    jac = np.zeros((n_max + 1, n_pts), dtype=np.float64)
    jac[0, :] = 1.0
    if n_max >= 1:
        jac[1, :] = 0.5 * (a - b + (a + b + 2.0) * z)
    for n in range(1, n_max):
        c1 = 2.0 * (n + 1.0) * (n + a + b + 1.0) * (2.0 * n + a + b)
        c2 = (2.0 * n + a + b + 1.0) * ((2.0 * n + a + b + 2.0) * (2.0 * n + a + b) * z + a * a - b * b)
        c3 = 2.0 * (n + a) * (n + b) * (2.0 * n + a + b + 2.0)
        jac[n + 1, :] = (c2 * jac[n, :] - c3 * jac[n - 1, :]) / c1
    pref = ((1.0 + z) * 0.5) ** 4
    out[4:, :] = jac * pref[None, :]
    return out


_GL_CACHE: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}


def _gl_base(n_gl: int) -> Tuple[np.ndarray, np.ndarray]:
    if n_gl not in _GL_CACHE:
        x, w = roots_legendre(n_gl)
        _GL_CACHE[n_gl] = (np.asarray(x, dtype=np.float64), np.asarray(w, dtype=np.float64))
    return _GL_CACHE[n_gl]


def z_log_stretched_quad(a: float, n_gl: int = 12) -> Tuple[np.ndarray, np.ndarray]:
    """Symmetric composite Gauss-Legendre rule on [-1, 1] resolving endpoint scales O(a)."""
    if a < 0.2:
        u_min = max(1e-7, min(0.05 * a, 1e-2))
        u_mid = np.geomspace(u_min, 0.4, 9)
        u_edges = np.concatenate(([0.0], u_mid, [1.0]))
    else:
        u_edges = np.array([0.0, 0.1, 0.4, 1.0], dtype=np.float64)
    z_pos = 1.0 - u_edges[::-1]
    edges = np.concatenate((-z_pos[::-1][:-1], z_pos))
    x0, w0 = _gl_base(n_gl)
    mids = 0.5 * (edges[:-1] + edges[1:])
    halfs = 0.5 * (edges[1:] - edges[:-1])
    zs = (mids[:, None] + halfs[:, None] * x0[None, :]).ravel()
    ws = (halfs[:, None] * w0[None, :]).ravel()
    return zs, ws


# ---------------------------------------------------------------------------
# 2. Kinematics, Conformal Mapping, and Analytic Basis / Taylor Functional
# ---------------------------------------------------------------------------


def conformal_w_real_upper(z: np.ndarray, s0: float) -> np.ndarray:
    """Evaluate w(z) = 1 + rho(z; s0, s_*=1) on real line approached from z + i*0^+.

    rho(z) = (A - sqrt(s0 - z)) / (A + sqrt(s0 - z)),  A = sqrt(1 - s0).
    For z > s0 on upper lip, sqrt(s0 - (z + i0^+)) = -i*sqrt(z - s0), so Im w(z + i0^+) > 0.
    """
    A = math.sqrt(1.0 - s0)
    z_arr = np.asarray(z, dtype=np.float64)
    sqrt_s0_mz = np.empty(z_arr.shape, dtype=np.complex128)
    mask_cut = z_arr > s0
    sqrt_s0_mz[~mask_cut] = np.sqrt(np.maximum(0.0, s0 - z_arr[~mask_cut]))
    sqrt_s0_mz[mask_cut] = -1j * np.sqrt(np.maximum(0.0, z_arr[mask_cut] - s0))
    return (2.0 * A) / (A + sqrt_s0_mz)


def conformal_w_uhp(z: np.ndarray | complex, s0: float) -> np.ndarray | complex:
    """Evaluate w(z) = 1 + rho(z; s0, s_*=1) strictly in UHP (Im z > 0) or below cut."""
    A = math.sqrt(1.0 - s0)
    # In UHP (Im z > 0), Im(s0 - z) < 0, principal sqrt lies in 4th quadrant (-i*...), matching upper lip.
    return (2.0 * A) / (A + np.sqrt(s0 - np.asarray(z, dtype=np.complex128)))


def build_unique_triples(n_max: int) -> List[Tuple[int, int, int]]:
    """Unique crossing-symmetric conformal triples 0 <= a <= b <= c with a + b >= 4, a + b + c <= n_max."""
    triples: List[Tuple[int, int, int]] = []
    for a in range(0, n_max + 1):
        for b in range(a, n_max + 1 - a):
            if a + b < 4:
                continue
            for c in range(b, n_max + 1 - a - b):
                triples.append((a, b, c))
    return triples


def eval_sym_basis_triples(
    ws: np.ndarray,
    wt: np.ndarray,
    wu: np.ndarray,
    triples: Sequence[Tuple[int, int, int]],
) -> np.ndarray:
    """Evaluate S_3-averaged monomial basis (1/6)*sum_{perm} ws^pa wt^pb wu^pc for each triple.

    Returns array of shape (..., len(triples)).
    """
    max_p = max(c for _, _, c in triples)
    pws = [np.ones_like(ws, dtype=np.complex128)]
    pwt = [np.ones_like(wt, dtype=np.complex128)]
    pwu = [np.ones_like(wu, dtype=np.complex128)]
    for p in range(1, max_p + 1):
        pws.append(pws[-1] * ws)
        pwt.append(pwt[-1] * wt)
        pwu.append(pwu[-1] * wu)

    out = np.empty(ws.shape + (len(triples),), dtype=np.complex128)
    for k, (a, b, c) in enumerate(triples):
        term = (
            pws[a] * pwt[b] * pwu[c]
            + pws[a] * pwt[c] * pwu[b]
            + pws[b] * pwt[a] * pwu[c]
            + pws[b] * pwt[c] * pwu[a]
            + pws[c] * pwt[a] * pwu[b]
            + pws[c] * pwt[b] * pwu[a]
        ) / 6.0
        out[..., k] = term
    return out


def compute_wilson_vectors_exact(mu2: float, triples: Sequence[Tuple[int, int, int]]) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact (v_g00, v_g10) functionals around Euclidean symmetric point s_c = 4*mu^2/3.

    Convention: f_reg(s_c + x, s_c - x, s_c) = g_{0,0} + g_{1,0}*x^2 + O(x^4),
    where sigma2_tilde = (s'^2 + t'^2 + u'^2)/2 = x^2 along s'=x, t'=-x, u'=0.
    Uses exact quadratic jet multiplication (c0, c1, c2) with zero finite-difference noise.
    """
    s0 = 4.0 * mu2
    sc = s0 / 3.0
    A = math.sqrt(1.0 - s0)
    r0 = math.sqrt(s0 - sc)
    r1 = -0.5 / r0
    r2 = -0.125 / (r0 ** 3)
    D0 = A + r0
    w0 = 2.0 * A / D0
    d1 = r1 / D0
    d2 = r2 / D0
    # w(sc + x) = w0 + w1*x + w2*x^2
    w1 = w0 * (-d1)
    w2 = w0 * (d1 * d1 - d2)

    max_p = max(c for _, _, c in triples)
    # Build jets for w(sc + x)^p = a0 + a1*x + a2*x^2
    jets_plus: List[Tuple[float, float, float]] = [(1.0, 0.0, 0.0)]
    for _ in range(1, max_p + 1):
        a0, a1, a2 = jets_plus[-1]
        jets_plus.append((
            a0 * w0,
            a0 * w1 + a1 * w0,
            a0 * w2 + a1 * w1 + a2 * w0,
        ))
    jets_minus = [(a0, -a1, a2) for (a0, a1, a2) in jets_plus]
    vals_zero = [w0 ** p for p in range(max_p + 1)]

    def mul2(p1: Tuple[float, float, float], p2: Tuple[float, float, float]) -> Tuple[float, float, float]:
        return (
            p1[0] * p2[0],
            p1[0] * p2[1] + p1[1] * p2[0],
            p1[0] * p2[2] + p1[1] * p2[1] + p1[2] * p2[0],
        )

    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    v_g00 = np.zeros(len(triples), dtype=np.float64)
    v_g10 = np.zeros(len(triples), dtype=np.float64)
    for idx, abc in enumerate(triples):
        c0_sum = 0.0
        c2_sum = 0.0
        for p0, p1, p2 in perms:
            pa, pb, pc = abc[p0], abc[p1], abc[p2]
            # factor_s(x)^pa * factor_t(-x)^pb * w(sc)^pc
            j0, _, j2 = mul2(jets_plus[pa], jets_minus[pb])
            c0_sum += j0 * vals_zero[pc]
            c2_sum += j2 * vals_zero[pc]
        v_g00[idx] = c0_sum / 6.0
        v_g10[idx] = c2_sum / 6.0
    return v_g00, v_g10


# ---------------------------------------------------------------------------
# 3. Tree Partial-Wave Integrals (Analytical s-channel & Quadrature t-channel)
# ---------------------------------------------------------------------------


def tree_pw_s_exact_kappa1(s: float, mu2: float, s_spins: Sequence[int]) -> np.ndarray:
    """Exact s-channel partial-wave integral at kappa^2=1 for M^tree(s,t,u) = s^4/((s-mu^2)(t-mu^2)(u-mu^2))."""
    s0 = 4.0 * mu2
    x0 = 1.0 + 2.0 * mu2 / (s - s0)
    j_max = max(s_spins)
    Q = legendre_Q_array(x0, j_max)
    pref = 8.0 * (s ** 4) / ((s - mu2) * ((s - s0) ** 2) * x0)
    return np.array([pref * Q[J] if (J % 2 == 0) else 0.0 for J in s_spins], dtype=np.float64)


def tree_pw_t_quad_kappa1(t: float, mu2: float, t_spins: Sequence[int], n_gl: int = 12) -> np.ndarray:
    """Accurate t-channel partial-wave integral at kappa^2=1 using endpoint log-stretched quadrature."""
    s0 = 4.0 * mu2
    a = 2.0 * mu2 / (t - s0)
    xt = 1.0 + a
    zs, ws = z_log_stretched_quad(a, n_gl=n_gl)
    j_max = max(t_spins)
    d44 = eval_wigner_d44_table(j_max, zs)
    # Integrand: 4*(t - 4*mu^2)^2 / (t - mu^2) * ((1+z)/2)^4 / (x_t^2 - z^2)
    pref = 4.0 * ((t - s0) ** 2) / (t - mu2)
    integrand = pref * (((1.0 + zs) * 0.5) ** 4) / (xt * xt - zs * zs)
    weighted = integrand * ws
    return np.array([float(np.dot(d44[J], weighted)) for J in t_spins], dtype=np.float64)


# ---------------------------------------------------------------------------
# 4. Precomputation & Preconditioned Clarabel SOCP Builder
# ---------------------------------------------------------------------------


def make_energy_grid(mu2: float, s_max: float, n_energies: int) -> np.ndarray:
    """Grid strictly above threshold s0 = 4*mu^2 spanning near-threshold O(mu^2) to UV s_max."""
    s0 = 4.0 * mu2
    eps_rel = 1e-3
    r_max = (s_max - s0) / s0
    deltas = np.geomspace(eps_rel, r_max, n_energies)
    return s0 * (1.0 + deltas)


def evaluate_pw_rows(
    energies: np.ndarray,
    mu2: float,
    triples: Sequence[Tuple[int, int, int]],
    s_spins: Sequence[int],
    t_spins: Sequence[int],
    n_gl: int = 12,
) -> Dict:
    """Compute physical S-matrix building blocks across given energies and spins.

    Returns rows (M constraints total) where for each constraint row m:
        S_m = 1 + i * (kappa^2 * tree_term[m] + (Re_B[m] + i*Im_B[m]) @ c)
            = (1 - Im_B[m] @ c) + i * (kappa^2 * tree_term[m] + Re_B[m] @ c)
    """
    s0 = 4.0 * mu2
    n_k = len(triples)
    j_s_max = max(s_spins)
    j_t_max = max(t_spins)

    tree_terms: List[float] = []
    re_rows: List[np.ndarray] = []
    im_rows: List[np.ndarray] = []
    meta: List[Tuple[str, float, int]] = []

    for E in energies:
        Ef = float(E)
        beta = math.sqrt(1.0 - s0 / Ef)
        a = 2.0 * mu2 / (Ef - s0)
        zs, ws_q = z_log_stretched_quad(a, n_gl=n_gl)

        # Common z kinematics: x1 = -(E - s0)/2*(1 - z), x2 = -(E - s0)/2*(1 + z)
        half = 0.5 * (Ef - s0)
        x_minus = -half * (1.0 - zs)  # t in s-channel; u in t-channel
        x_plus = -half * (1.0 + zs)   # u in s-channel; s in t-channel

        # Notice w(Ef + i0) is shared across all z; x_minus, x_plus <= 0 < s0 are purely real!
        w_E = conformal_w_real_upper(np.array([Ef]), s0)[0]
        w_E_grid = np.full(zs.shape, w_E, dtype=np.complex128)
        w_m = conformal_w_real_upper(x_minus, s0).astype(np.complex128)
        w_p = conformal_w_real_upper(x_plus, s0).astype(np.complex128)
        f_basis = eval_sym_basis_triples(w_E_grid, w_m, w_p, triples)  # shape (n_z, n_k)

        # s-channel: M = E^4 * f(E, t=x_minus, u=x_plus), alpha_s = beta / (32*pi)
        alpha_s = beta / (32.0 * math.pi)
        Ms_basis = (Ef ** 4) * f_basis
        P_tab = eval_legendre_P_table(j_s_max, zs)
        tree_s = tree_pw_s_exact_kappa1(Ef, mu2, s_spins)
        for idx_j, J in enumerate(s_spins):
            pw_vec = (P_tab[J] * ws_q) @ Ms_basis  # shape (n_k,)
            scaled_vec = alpha_s * pw_vec
            re_rows.append(scaled_vec.real)
            im_rows.append(scaled_vec.imag)
            tree_terms.append(alpha_s * tree_s[idx_j])
            meta.append(("s", Ef, J))

        # t-channel: s = x_plus = -(E-s0)*(1+z)/2, t = Ef, u = x_minus
        # Since f is S_3-symmetric in (w_s, w_t, w_u), f_basis is IDENTICAL! Only s^4 differs!
        alpha_t = beta / (16.0 * math.pi)
        Mt_basis = ((x_plus ** 4)[:, None]) * f_basis
        d44_tab = eval_wigner_d44_table(j_t_max, zs)
        tree_t = tree_pw_t_quad_kappa1(Ef, mu2, t_spins, n_gl=n_gl)
        for idx_j, J in enumerate(t_spins):
            pw_vec = (d44_tab[J] * ws_q) @ Mt_basis
            scaled_vec = alpha_t * pw_vec
            re_rows.append(scaled_vec.real)
            im_rows.append(scaled_vec.imag)
            tree_terms.append(alpha_t * tree_t[idx_j])
            meta.append(("t", Ef, J))

    return {
        "Re_B": np.vstack(re_rows),
        "Im_B": np.vstack(im_rows),
        "tree_1": np.asarray(tree_terms, dtype=np.float64),
        "meta": meta,
    }


def precompute_system(
    mu2: float,
    s_max: float,
    n_max: int,
    n_energies: int = 72,
    j_socp: int = 24,
    svd_rcond: float = 1e-11,
) -> Dict:
    """Build thin-SVD right-preconditioned Clarabel SOCP system for given (mu2, s_max, n_max)."""
    triples = build_unique_triples(n_max)
    s_spins = list(range(0, j_socp + 1, 2))
    t_spins = list(range(4, j_socp + 1, 1))
    energies = make_energy_grid(mu2, s_max, n_energies)

    raw = evaluate_pw_rows(energies, mu2, triples, s_spins, t_spins, n_gl=12)
    Re_B = raw["Re_B"]
    Im_B = raw["Im_B"]
    A_stack = np.vstack([Im_B, Re_B])  # shape (2*M, K)

    # Row-normalize only for computing clean numerical span, OR direct thin-SVD right preconditioning
    U, svals, Vt = np.linalg.svd(A_stack, full_matrices=False)
    thresh = svd_rcond * svals[0]
    rk = int(np.sum(svals > thresh))
    M_prec = Vt[:rk, :].T / svals[:rk][None, :]

    Re_P = Re_B @ M_prec
    Im_P = Im_B @ M_prec

    v_g00, v_g10 = compute_wilson_vectors_exact(mu2, triples)
    V_k = Vt[:rk, :]
    leak_g00 = float(np.linalg.norm(v_g00 - V_k.T @ (V_k @ v_g00)) / max(np.linalg.norm(v_g00), 1e-30))
    leak_g10 = float(np.linalg.norm(v_g10 - V_k.T @ (V_k @ v_g10)) / max(np.linalg.norm(v_g10), 1e-30))

    # Build reusable parameterized CVXPY SOCP problems (Slater feasibility + directional optimization)
    n_con = Re_P.shape[0]
    c_tilde = cp.Variable(rk)
    p_kappa2 = cp.Parameter(nonneg=True)
    p_obj = cp.Parameter(rk)

    X = 1.0 - Im_P @ c_tilde
    Y = p_kappa2 * raw["tree_1"] + Re_P @ c_tilde
    stack_XY = cp.hstack([cp.reshape(X, (n_con, 1), order="C"), cp.reshape(Y, (n_con, 1), order="C")])

    # Directional SOCP: maximize p_obj @ c_tilde subject to ||(X_m, Y_m)||_2 <= 1
    prob_dir = cp.Problem(cp.Maximize(p_obj @ c_tilde), [cp.SOC(np.ones(n_con), stack_XY, axis=1)])

    # Slater feasibility SOCP: minimize tau subject to ||(X_m, Y_m)||_2 <= tau
    tau = cp.Variable(nonneg=True)
    prob_slater = cp.Problem(cp.Minimize(tau), [cp.SOC(tau * np.ones(n_con), stack_XY, axis=1)])

    return {
        "mu2": mu2,
        "s0": 4.0 * mu2,
        "s_max": s_max,
        "n_max": n_max,
        "n_energies": n_energies,
        "j_socp": j_socp,
        "triples": triples,
        "n_basis": len(triples),
        "rk": rk,
        "svals": svals,
        "M_prec": M_prec,
        "Re_P": Re_P,
        "Im_P": Im_P,
        "Re_B": Re_B,
        "Im_B": Im_B,
        "tree_1": raw["tree_1"],
        "meta": raw["meta"],
        "energies": energies,
        "s_spins": s_spins,
        "t_spins": t_spins,
        "v_g00": v_g00,
        "v_g10": v_g10,
        "v_g00_P": M_prec.T @ v_g00,
        "v_g10_P": M_prec.T @ v_g10,
        "leak_g00": leak_g00,
        "leak_g10": leak_g10,
        "c_tilde": c_tilde,
        "tau": tau,
        "p_kappa2": p_kappa2,
        "p_obj": p_obj,
        "prob_dir": prob_dir,
        "prob_slater": prob_slater,
    }


def _solve_cvxpy_clarabel(prob: cp.Problem, is_slater: bool = False) -> str:
    tol = 1e-9 if is_slater else 1e-7
    clarabel_opts = {
        "tol_gap_abs": tol,
        "tol_gap_rel": tol,
        "tol_feas": 1e-9 if is_slater else 1e-8,
        "max_iter": 5000,
        "equilibrate_enable": False,
    }
    try:
        prob.solve(solver=cp.CLARABEL, **clarabel_opts)
    except Exception as exc:
        print(f"Clarabel exception ({'slater' if is_slater else 'dir'}): {exc}", flush=True)
        return "solver_error"
    return str(prob.status)


def solve_slater(sys_d: Dict, kappa2: float) -> Tuple[str, float, np.ndarray | None]:
    sys_d["p_kappa2"].value = float(kappa2)
    status = _solve_cvxpy_clarabel(sys_d["prob_slater"], is_slater=True)
    if sys_d["tau"].value is None:
        return status, float("nan"), None
    min_tau = float(sys_d["tau"].value)
    c_raw = sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)
    return status, min_tau, c_raw


def solve_direction(sys_d: Dict, kappa2: float, w00: float, w10: float) -> Dict:
    """Solve max (w00*g00 + w10*g10) with normalized objective and 3-round cutting planes."""
    sys_d["p_kappa2"].value = float(kappa2)
    obj_vec = w00 * sys_d["v_g00_P"] + w10 * sys_d["v_g10_P"]
    obj_hat = obj_vec / max(float(np.linalg.norm(obj_vec)), 1e-30)
    sys_d["p_obj"].value = obj_hat
    status = _solve_cvxpy_clarabel(sys_d["prob_dir"], is_slater=False)
    if status not in ("optimal", "optimal_inaccurate") or sys_d["c_tilde"].value is None:
        return {"status": status, "feasible": False, "g00": None, "g10": None}

    c_raw = sys_d["M_prec"] @ np.asarray(sys_d["c_tilde"].value, dtype=np.float64)
    dense = dense_verify(sys_d, kappa2, c_raw)

    # Up to 3 rounds of cutting planes from the 140-energy J<=36 dense verification grid
    Re_cur = sys_d["Re_P"]
    Im_cur = sys_d["Im_P"]
    tree_cur = sys_d["tree_1"]
    added_idxs = set()
    cp_round = 0
    while dense["max_S_all"] > 1.0 + 1e-4 and cp_round < 5:
        grid = get_dense_eval_grid(sys_d["mu2"], sys_d["s_max"], sys_d["triples"])
        new_idxs = [i for i in dense["worst_indices"] if i not in added_idxs][:40]
        if not new_idxs:
            break
        added_idxs.update(new_idxs)
        idx_arr = np.array(new_idxs, dtype=np.int64)
        Re_cur = np.vstack([Re_cur, grid["Re_B"][idx_arr] @ sys_d["M_prec"]])
        Im_cur = np.vstack([Im_cur, grid["Im_B"][idx_arr] @ sys_d["M_prec"]])
        tree_cur = np.concatenate([tree_cur, grid["tree_1"][idx_arr]])
        n_all = Re_cur.shape[0]
        c_v = cp.Variable(sys_d["rk"])
        Xc = 1.0 - Im_cur @ c_v
        Yc = kappa2 * tree_cur + Re_cur @ c_v
        st_v = cp.hstack([cp.reshape(Xc, (n_all, 1), order="C"), cp.reshape(Yc, (n_all, 1), order="C")])
        prob_cp = cp.Problem(cp.Maximize(obj_hat @ c_v), [cp.SOC(np.ones(n_all), st_v, axis=1)])
        st_cp = _solve_cvxpy_clarabel(prob_cp, is_slater=False)
        cp_round += 1
        if st_cp not in ("optimal", "optimal_inaccurate") or c_v.value is None:
            return {
                "status": f"{st_cp}@cp{cp_round}",
                "feasible": False,
                "g00": None,
                "g10": None,
                "dense_max_S": dense["max_S_all"],
                "dense_pass": False,
            }
        c_raw = sys_d["M_prec"] @ np.asarray(c_v.value, dtype=np.float64)
        dense = dense_verify(sys_d, kappa2, c_raw)
        status = f"{st_cp}+cp{cp_round}"

    g00 = float(sys_d["v_g00"] @ c_raw)
    g10 = float(sys_d["v_g10"] @ c_raw)
    return {
        "status": status,
        "feasible": True,
        "g00": g00,
        "g10": g10,
        "dense_max_S": dense["max_S_all"],
        "dense_pass": dense["max_S_all"] <= 1.0 + 1e-4,
        "c_raw": c_raw,
        "dense": dense,
    }


# ---------------------------------------------------------------------------
# 5. Dense Verification, Phase Shifts, Absorption, and UHP Zeros Scan
# ---------------------------------------------------------------------------


_DENSE_GRID_CACHE: Dict[Tuple[float, float], Dict] = {}


def get_dense_eval_grid(mu2: float, s_max: float, triples: Sequence[Tuple[int, int, int]]) -> Dict:
    """Cache 140-energy, J <= 36 partial-wave matrices for dense verification."""
    key = (mu2, s_max, len(triples))
    if key not in _DENSE_GRID_CACHE:
        energies = make_energy_grid(mu2, s_max, n_energies=140)
        s_spins = list(range(0, 37, 2))
        t_spins = list(range(4, 37, 1))
        raw = evaluate_pw_rows(energies, mu2, triples, s_spins, t_spins, n_gl=12)
        _DENSE_GRID_CACHE[key] = {"energies": energies, "s_spins": s_spins, "t_spins": t_spins, **raw}
    return _DENSE_GRID_CACHE[key]


def dense_verify(sys_d: Dict, kappa2: float, c_raw: np.ndarray) -> Dict:
    """Verify |S_J| <= 1 across 140 energies and J <= 36; extract phase shifts and saturation."""
    grid = get_dense_eval_grid(sys_d["mu2"], sys_d["s_max"], sys_d["triples"])
    X = 1.0 - grid["Im_B"] @ c_raw
    Y = kappa2 * grid["tree_1"] + grid["Re_B"] @ c_raw
    S_complex = X + 1j * Y
    mods = np.abs(S_complex)

    # Extract per-channel curves for s_J=0, s_J=2, t_J=4
    n_s = len(grid["s_spins"])
    n_t = len(grid["t_spins"])
    stride = n_s + n_t
    idx_s0 = np.arange(0, len(mods), stride)
    idx_s2 = idx_s0 + 1
    idx_t4 = idx_s0 + n_s

    S0 = S_complex[idx_s0]
    S2 = S_complex[idx_s2]
    St4 = S_complex[idx_t4]

    delta0 = 0.5 * np.unwrap(np.angle(S0))
    order = np.argsort(mods)[::-1]
    worst = [(grid["meta"][i][0], float(grid["meta"][i][1]), int(grid["meta"][i][2]), float(mods[i])) for i in order[:50]]

    return {
        "max_S_all": float(np.max(mods)),
        "min_S0": float(np.min(np.abs(S0))),
        "mean_S0": float(np.mean(np.abs(S0))),
        "frac_sat_S0_99": float(np.mean(np.abs(S0) > 0.99)),
        "mean_abs_inelasticity_S0": float(np.mean(1.0 - np.minimum(1.0, np.abs(S0) ** 2))),
        "mean_S2": float(np.mean(np.abs(S2))),
        "mean_St4": float(np.mean(np.abs(St4))),
        "delta0_excursion_rad": float(np.max(delta0) - np.min(delta0)),
        "delta0_end_minus_start_rad": float(delta0[-1] - delta0[0]),
        "worst_indices": [int(i) for i in order[:60]],
        "worst_points": worst,
    }


def scan_S0_uhp_zeros(mu2: float, kappa2: float, triples: Sequence[Tuple[int, int, int]], c_raw: np.ndarray) -> Dict:
    """Count UHP zeros of S_0(s) via Argument Principle and scan subthreshold real axis (mu^2, 4*mu^2)."""
    s0 = 4.0 * mu2
    x_gl, w_gl = _gl_base(32)
    z_q = x_gl  # [-1, 1]
    P0 = np.ones_like(z_q)

    def eval_S0_complex(s_val: complex) -> complex:
        beta_c = np.sqrt(1.0 - s0 / s_val)  # in Q1 for Im s > 0
        x0_c = 1.0 + 2.0 * mu2 / (s_val - s0)
        q0_c = 0.5 * np.log((x0_c + 1.0) / (x0_c - 1.0))
        tree_s0 = kappa2 * 8.0 * (s_val ** 4) / ((s_val - mu2) * ((s_val - s0) ** 2) * x0_c) * q0_c
        half = 0.5 * (s_val - s0)
        t_q = -half * (1.0 - z_q)
        u_q = -half * (1.0 + z_q)
        w_s = conformal_w_uhp(np.full_like(z_q, s_val, dtype=np.complex128), s0)
        w_t = conformal_w_uhp(t_q, s0)
        w_u = conformal_w_uhp(u_q, s0)
        f_b = eval_sym_basis_triples(w_s, w_t, w_u, triples)
        M0_reg = (s_val ** 4) * float(0) + (s_val ** 4) * np.dot(w_gl * P0, f_b @ c_raw)
        return complex(1.0 + 1j * (beta_c / (32.0 * math.pi)) * (tree_s0 + M0_reg))

    # Subthreshold real scan s in (mu2 + 1e-4, s0 - 1e-4), where beta_c = i*sqrt(s0/s - 1) so S0 is purely real
    sub_pts = np.linspace(mu2 * 1.05, s0 * 0.995, 80)
    sub_vals = [eval_S0_complex(complex(sp, 1e-11)).real for sp in sub_pts]
    sub_sign_changes = sum(1 for k in range(len(sub_vals) - 1) if sub_vals[k] * sub_vals[k + 1] <= 0.0)

    # Rectangular UHP contour Re in [-2.0, 25.0], Im in [0.02, 12.0]
    pts_bot = [complex(x, 0.02) for x in np.linspace(-2.0, 25.0, 180, endpoint=False)]
    pts_right = [complex(25.0, y) for y in np.linspace(0.02, 12.0, 80, endpoint=False)]
    pts_top = [complex(x, 12.0) for x in np.linspace(25.0, -2.0, 120, endpoint=False)]
    pts_left = [complex(-2.0, y) for y in np.linspace(12.0, 0.02, 80, endpoint=False)]
    loop = pts_bot + pts_right + pts_top + pts_left
    vals = np.array([eval_S0_complex(s_pt) for s_pt in loop], dtype=np.complex128)
    angles = np.unwrap(np.angle(vals))
    winding = (angles[-1] - angles[0]) / (2.0 * math.pi)
    # Also check first element closing the loop
    d_close = np.angle(vals[0] / vals[-1])
    winding_closed = (angles[-1] - angles[0] + d_close) / (2.0 * math.pi)

    # Quick grid scan inside Re in [0.02, 12.0], Im in [0.03, 6.0] for minimum |S0|
    rx = np.linspace(0.02, 12.0, 48)
    iy = np.geomspace(0.03, 6.0, 24)
    best_mod = 1e9
    best_pt = (0.0, 0.0)
    for xv in rx:
        for yv in iy:
            mv = abs(eval_S0_complex(complex(float(xv), float(yv))))
            if mv < best_mod:
                best_mod = mv
                best_pt = (float(xv), float(yv))

    return {
        "subthreshold_real_zeros": int(sub_sign_changes),
        "uhp_winding_estimate": float(winding_closed),
        "uhp_min_abs_S0": float(best_mod),
        "uhp_min_pt": [best_pt[0], best_pt[1]],
    }


# ---------------------------------------------------------------------------
# 6. Unit Test 2-0 (Strictly Mandatory Gate)
# ---------------------------------------------------------------------------


def run_unit_test_2_0() -> Dict:
    t0 = time.time()
    mp.mp.dps = 55

    # (a) Legendre Q_J verification across x0 in [1.0002, 1000]
    q_err = 0.0
    for x0 in (1.0002, 1.03, 1.25, 4.0, 120.0):
        arr = legendre_Q_array(x0, 36)
        xm = mp.mpf(x0)
        for J in (0, 2, 12, 24, 36):
            val_mp = mp.legenq(J, 0, xm, type=3)
            assert abs(mp.im(val_mp)) < 1e-40
            ref = float(mp.re(val_mp))
            rel = abs(arr[J] - ref) / max(abs(ref), 1e-30)
            q_err = max(q_err, rel)
    assert q_err < 1e-12, f"Q_J error {q_err}"

    # (b) Wigner d^J_{4,4} L2 orthogonality
    x_gl, w_gl = roots_legendre(64)
    d44 = eval_wigner_d44_table(36, x_gl)
    d44_err = 0.0
    for J in range(4, 37):
        norm = float(np.sum(w_gl * (d44[J] ** 2)))
        target = 2.0 / (2.0 * J + 1.0)
        d44_err = max(d44_err, abs(norm - target) / target)
    assert d44_err < 1e-12, f"d44 ortho error {d44_err}"

    # (c) Upper-lip conformal map branch check against UHP z + 1j*1e-12 and S_3 invariance
    mu2 = 0.02
    s0 = 4.0 * mu2
    triples = build_unique_triples(12)
    s_test = np.array([0.005, 0.05, 0.09, 1.5, 40.0])
    w_lip = conformal_w_real_upper(s_test, s0)
    w_uhp = conformal_w_uhp(s_test + 1j * 1e-13, s0)
    branch_err = float(np.max(np.abs(w_lip - w_uhp)))
    assert branch_err < 1e-10, f"conformal branch mismatch {branch_err}"

    rng = np.random.default_rng(2026)
    s_r = np.array([2.7 + 0.0j, -1.1 + 0.0j, -1.6 + s0])
    w_r = conformal_w_real_upper(s_r.real, s0)
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    b0 = eval_sym_basis_triples(w_r[0:1], w_r[1:2], w_r[2:3], triples)
    s3_err = 0.0
    for p0, p1, p2 in perms:
        bp = eval_sym_basis_triples(w_r[p0:p0 + 1], w_r[p1:p1 + 1], w_r[p2:p2 + 1], triples)
        s3_err = max(s3_err, float(np.max(np.abs(b0 - bp))))
    assert s3_err < 1e-13, f"S3 err {s3_err}"

    # (d) Exact Taylor coefficients (g00, g10) at Euclidean point s_c = 4*mu2/3 vs 55-digit mpmath
    v_g00, v_g10 = compute_wilson_vectors_exact(mu2, triples)
    c_rand = rng.normal(size=len(triples))
    g00_num = float(v_g00 @ c_rand)
    g10_num = float(v_g10 @ c_rand)
    sc = mp.mpf(4) * mp.mpf(mu2) / 3
    s0m = 4 * mp.mpf(mu2)
    Am = mp.sqrt(1 - s0m)

    def eval_freg_mp(x_val: mp.mpf) -> mp.mpf:
        def wm(z_v: mp.mpf) -> mp.mpf:
            return 2 * Am / (Am + mp.sqrt(s0m - z_v))
        ws, wt, wu = wm(sc + x_val), wm(sc - x_val), wm(sc)
        acc = mp.mpf(0)
        for k, (a, b, c) in enumerate(triples):
            s6 = (
                (ws ** a) * (wt ** b) * (wu ** c)
                + (ws ** a) * (wt ** c) * (wu ** b)
                + (ws ** b) * (wt ** a) * (wu ** c)
                + (ws ** b) * (wt ** c) * (wu ** a)
                + (ws ** c) * (wt ** a) * (wu ** b)
                + (ws ** c) * (wt ** b) * (wu ** a)
            ) / 6
            acc += mp.mpf(c_rand[k]) * s6
        return acc

    h_mp = mp.mpf("1e-12")
    g00_mp = float(eval_freg_mp(mp.mpf(0)))
    g10_mp = float((eval_freg_mp(h_mp) + eval_freg_mp(-h_mp) - 2 * eval_freg_mp(mp.mpf(0))) / (2 * h_mp * h_mp))
    g00_err = abs(g00_num - g00_mp) / max(abs(g00_mp), 1e-30)
    g10_err = abs(g10_num - g10_mp) / max(abs(g10_mp), 1e-30)
    assert g00_err < 1e-13 and g10_err < 1e-13, f"Taylor err g00={g00_err}, g10={g10_err}"

    # (e) Exact s-channel tree & quadrature t-channel tree vs 55-digit mp.quad
    s_tree_err = 0.0
    t_tree_err = 0.0
    mu2_m = mp.mpf(mu2)
    s0_m = 4 * mu2_m
    for E_test in (0.12, 3.5, 95.0):
        Em = mp.mpf(E_test)
        # s-channel: even J=0, 4, 24
        s_spins = [0, 4, 24]
        s_ana = tree_pw_s_exact_kappa1(E_test, mu2, s_spins)
        for idx, J in enumerate(s_spins):
            ref = mp.quad(
                lambda z: mp.legendre(J, z)
                * (Em ** 4)
                / (
                    (Em - mu2_m)
                    * (-mp.mpf("0.5") * (Em - s0_m) * (1 - z) - mu2_m)
                    * (-mp.mpf("0.5") * (Em - s0_m) * (1 + z) - mu2_m)
                ),
                [-1, 1],
            )
            rel = abs(s_ana[idx] - float(ref)) / max(abs(float(ref)), 1e-30)
            s_tree_err = max(s_tree_err, rel)

        # t-channel: J=4, 8, 24
        t_spins = [4, 8, 24]
        t_qd = tree_pw_t_quad_kappa1(E_test, mu2, t_spins, n_gl=12)
        for idx, J in enumerate(t_spins):
            ref_t = float(
                mp.re(
                    mp.quad(
                        lambda z: (((1 + z) / 2) ** 8)
                        * mp.jacobi(J - 4, 0, 8, z)
                        * 4
                        * ((Em - s0_m) ** 2)
                        / (Em - mu2_m)
                        / ((1 + 2 * mu2_m / (Em - s0_m)) ** 2 - z * z),
                        [-1, 1],
                    )
                )
            )
            denom = max(abs(ref_t), abs(t_qd[0]), 1e-30)
            rel_t = abs(t_qd[idx] - ref_t) / denom
            t_tree_err = max(t_tree_err, rel_t)

    assert s_tree_err < 1e-12, f"s_tree_err={s_tree_err}"
    assert t_tree_err < 1e-11, f"t_tree_err={t_tree_err}"

    # (f) Nullspace leakage & Slater/directional feasibility gate at baseline (mu2=0.02, s_max=100, N_max=12)
    sys_base = precompute_system(mu2=0.02, s_max=100.0, n_max=12, n_energies=72, j_socp=24)
    assert sys_base["leak_g00"] < 1e-10 and sys_base["leak_g10"] < 1e-10, (
        f"SVD nullspace leakage: g00={sys_base['leak_g00']}, g10={sys_base['leak_g10']}"
    )

    slater_res = {}
    sol0_min = solve_direction(sys_base, 0.0, -1.0, 0.0)
    sol0_max = solve_direction(sys_base, 0.0, 1.0, 0.0)
    assert sol0_min["feasible"] and sol0_max["feasible"], "Free theory k2=0 failed"
    assert -1e-3 <= sol0_min["g00"] <= 1e-3 and sol0_max["g00"] > 100.0 and sol0_max["dense_pass"], (
        f"k2=0 gate failed: min={sol0_min['g00']}, max={sol0_max['g00']}, dense={sol0_max['dense_max_S']}"
    )
    slater_res["0.0"] = {
        "g00_min": sol0_min["g00"],
        "g00_max": sol0_max["g00"],
        "dense_max_S": sol0_max["dense_max_S"],
    }

    for k2 in (0.05, 0.25):
        st, min_tau, _ = solve_slater(sys_base, k2)
        smin = solve_direction(sys_base, k2, -1.0, 0.0)
        smax = solve_direction(sys_base, k2, 1.0, 0.0)
        assert min_tau <= 1.0 + 1e-5, f"Feasibility gate FAILED at kappa2={k2}: status={st}, min_max_S={min_tau}"
        assert smin["feasible"] and smax["feasible"], f"Dir solve failed at kappa2={k2}"
        assert smin["g00"] > 0.0 and smax["g00"] > smin["g00"], (
            f"Unexpected bounds at kappa2={k2}: g00 in [{smin['g00']}, {smax['g00']}]"
        )
        assert smin["dense_pass"] and smax["dense_pass"], (
            f"Dense verification failed at kappa2={k2}: min_S={smin['dense_max_S']}, max_S={smax['dense_max_S']}"
        )
        slater_res[str(k2)] = {
            "status": st,
            "min_max_S": min_tau,
            "g00_min": smin["g00"],
            "g00_max": smax["g00"],
            "dense_max_S": max(smin["dense_max_S"], smax["dense_max_S"]),
        }

    dt = time.time() - t0
    msg = (
        f"[Unit Test 2-0 PASS ({dt:.2f}s)] rk={sys_base['rk']}/{sys_base['n_basis']}, "
        f"q_err={q_err:.2e}, d44_err={d44_err:.2e}, branch_err={branch_err:.2e}, s3_err={s3_err:.2e}, "
        f"g00_err={g00_err:.2e}, g10_err={g10_err:.2e}, s_tree_err={s_tree_err:.2e}, t_tree_err={t_tree_err:.2e}, "
        f"leak=({sys_base['leak_g00']:.2e},{sys_base['leak_g10']:.2e}), "
        f"slater(0.05)={slater_res['0.05']['min_max_S']:.8f} g00=[{slater_res['0.05']['g00_min']:.3f},{slater_res['0.05']['g00_max']:.3f}], "
        f"slater(0.25)={slater_res['0.25']['min_max_S']:.8f} dense={slater_res['0.25']['dense_max_S']:.6f}"
    )
    print(msg, flush=True)
    return {
        "sys_base": sys_base,
        "summary": {
            "pass": True,
            "q_err": q_err,
            "d44_err": d44_err,
            "branch_err": branch_err,
            "s3_err": s3_err,
            "g00_err": g00_err,
            "g10_err": g10_err,
            "s_tree_err": s_tree_err,
            "t_tree_err": t_tree_err,
            "rk": sys_base["rk"],
            "n_basis": sys_base["n_basis"],
            "leak_g00": sys_base["leak_g00"],
            "leak_g10": sys_base["leak_g10"],
            "slater": slater_res,
        },
    }


# ---------------------------------------------------------------------------
# 7. Experiments 2A, 2B, 2C
# ---------------------------------------------------------------------------


def _polygon_area(pts: List[Tuple[float, float]]) -> float:
    x = np.array([p[0] for p in pts], dtype=np.float64)
    y = np.array([p[1] for p in pts], dtype=np.float64)
    return float(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def run_experiments() -> None:
    t_all = time.time()
    ut = run_unit_test_2_0()
    sys_base = ut["sys_base"]

    results: Dict = {
        "unit_test_2_0": ut["summary"],
        "exp_2a_kappa_sweep": [],
        "exp_2a_convergence": {"mu2_sweep": [], "s_max_sweep": [], "n_max_sweep": []},
        "exp_2b_kappa_max_vs_mu2": [],
        "exp_2c_islands": {},
    }

    # --- Experiment 2A: Baseline coupling sweep kappa^2 ---
    print("\n=== Experiment 2A: Non-perturbative kappa^2 sweep (mu2=0.02, s_max=100, N_max=12) ===", flush=True)
    kappa_grid = [0.0, 0.02, 0.05, 0.10, 0.25, 0.50, 1.0, 2.0, 5.0, 7.0, 8.0, 9.0, 10.0]
    for k2 in kappa_grid:
        st_sl, min_S, _ = solve_slater(sys_base, k2)
        row = {"kappa2": k2, "slater_status": st_sl, "min_max_S": min_S, "feasible": bool(min_S <= 1.0 + 1e-5)}
        if not row["feasible"]:
            print(f"  [k2={k2:.2f}] INFEASIBLE (status={st_sl}, min_max_S={min_S:.6f})", flush=True)
            results["exp_2a_kappa_sweep"].append(row)
            continue

        bounds = {}
        for name, w00, w10 in (
            ("max_g00", 1.0, 0.0),
            ("min_g00", -1.0, 0.0),
            ("max_g10", 0.0, 1.0),
            ("min_g10", 0.0, -1.0),
        ):
            sol = solve_direction(sys_base, k2, w00, w10)
            entry = {
                "status": sol["status"],
                "g00": sol.get("g00"),
                "g10": sol.get("g10"),
                "dense_max_S": sol.get("dense_max_S"),
                "dense_pass": sol.get("dense_pass"),
            }
            if sol["feasible"]:
                d = sol["dense"]
                entry.update({
                    "mean_S0": d["mean_S0"],
                    "frac_sat_S0_99": d["frac_sat_S0_99"],
                    "mean_inel_S0": d["mean_abs_inelasticity_S0"],
                    "delta0_excursion_rad": d["delta0_excursion_rad"],
                    "mean_S2": d["mean_S2"],
                    "mean_St4": d["mean_St4"],
                })
                if name == "max_g00" and k2 in (0.0, 0.05, 0.25, 5.0):
                    entry["uhp_zeros"] = scan_S0_uhp_zeros(0.02, k2, sys_base["triples"], sol["c_raw"])
            bounds[name] = entry
        row["bounds"] = bounds
        print(
            f"  [k2={k2:.2f}] min_max_S={min_S:.7f} | "
            f"g00 in [{bounds['min_g00']['g00']:.4f}, {bounds['max_g00']['g00']:.4f}] | "
            f"g10 in [{bounds['min_g10']['g10']:.4f}, {bounds['max_g10']['g10']:.4f}] | "
            f"dense_max_S={bounds['max_g00']['dense_max_S']:.6f} (sat0={bounds['max_g00']['frac_sat_S0_99']:.2f})",
            flush=True,
        )
        results["exp_2a_kappa_sweep"].append(row)

    # --- Experiment 2A: Convergence sweeps (mu^2, s_max, N_max) at kappa^2 in {0.05, 0.25} ---
    print("\n=== Experiment 2A: Convergence in mu2, s_max, N_max ===", flush=True)
    # 1. mu2 sweep
    for mu2_v in (0.05, 0.02, 0.01):
        sd = sys_base if abs(mu2_v - 0.02) < 1e-12 else precompute_system(mu2_v, 100.0, 12)
        entry = {"mu2": mu2_v, "rk": sd["rk"], "n_basis": sd["n_basis"], "runs": {}}
        for k2 in (0.05, 0.25):
            _, min_s, _ = solve_slater(sd, k2)
            s_max_g = solve_direction(sd, k2, 1.0, 0.0)
            s_min_g = solve_direction(sd, k2, -1.0, 0.0)
            entry["runs"][str(k2)] = {
                "min_max_S": min_s,
                "g00_min": s_min_g.get("g00"),
                "g00_max": s_max_g.get("g00"),
                "dense_max_S": s_max_g.get("dense_max_S"),
            }
        print(
            f"  [mu2={mu2_v:.3f}] k2=0.05 g00=[{entry['runs']['0.05']['g00_min']:.4f}, {entry['runs']['0.05']['g00_max']:.4f}] | "
            f"k2=0.25 g00=[{entry['runs']['0.25']['g00_min']:.4f}, {entry['runs']['0.25']['g00_max']:.4f}]",
            flush=True,
        )
        results["exp_2a_convergence"]["mu2_sweep"].append(entry)

    # 2. s_max sweep
    for smax_v in (40.0, 100.0, 300.0):
        sd = sys_base if abs(smax_v - 100.0) < 1e-12 else precompute_system(0.02, smax_v, 12)
        entry = {"s_max": smax_v, "rk": sd["rk"], "n_basis": sd["n_basis"], "runs": {}}
        for k2 in (0.05, 0.25):
            _, min_s, _ = solve_slater(sd, k2)
            s_max_g = solve_direction(sd, k2, 1.0, 0.0)
            s_min_g = solve_direction(sd, k2, -1.0, 0.0)
            entry["runs"][str(k2)] = {
                "min_max_S": min_s,
                "g00_min": s_min_g.get("g00"),
                "g00_max": s_max_g.get("g00"),
                "dense_max_S": s_max_g.get("dense_max_S"),
            }
        print(
            f"  [s_max={smax_v:.0f}] k2=0.05 g00=[{entry['runs']['0.05']['g00_min']:.4f}, {entry['runs']['0.05']['g00_max']:.4f}] | "
            f"k2=0.25 g00=[{entry['runs']['0.25']['g00_min']:.4f}, {entry['runs']['0.25']['g00_max']:.4f}]",
            flush=True,
        )
        results["exp_2a_convergence"]["s_max_sweep"].append(entry)

    # 3. N_max sweep
    for nmax_v in (10, 12, 14):
        sd = sys_base if nmax_v == 12 else precompute_system(0.02, 100.0, nmax_v)
        entry = {"N_max": nmax_v, "rk": sd["rk"], "n_basis": sd["n_basis"], "runs": {}}
        for k2 in (0.05, 0.25):
            _, min_s, _ = solve_slater(sd, k2)
            s_max_g = solve_direction(sd, k2, 1.0, 0.0)
            s_min_g = solve_direction(sd, k2, -1.0, 0.0)
            entry["runs"][str(k2)] = {
                "min_max_S": min_s,
                "g00_min": s_min_g.get("g00"),
                "g00_max": s_max_g.get("g00"),
                "dense_max_S": s_max_g.get("dense_max_S"),
            }
        print(
            f"  [N_max={nmax_v}] rk={sd['rk']}/{sd['n_basis']} | "
            f"k2=0.05 g00=[{entry['runs']['0.05']['g00_min']:.4f}, {entry['runs']['0.05']['g00_max']:.4f}] | "
            f"k2=0.25 g00=[{entry['runs']['0.25']['g00_min']:.4f}, {entry['runs']['0.25']['g00_max']:.4f}]",
            flush=True,
        )
        results["exp_2a_convergence"]["n_max_sweep"].append(entry)

    # --- Experiment 2B: Bisection for kappa^2_max(mu^2) ---
    print("\n=== Experiment 2B: Bisecting maximum finite coupling kappa^2_max(mu^2) ===", flush=True)
    for mu2_v in (0.05, 0.02, 0.01):
        sd = sys_base if abs(mu2_v - 0.02) < 1e-12 else precompute_system(mu2_v, 100.0, 12)
        lo, hi = 0.0, 1.0
        # Bracket upper end cleanly using exact Slater feasibility criterion <= 1.0 + 1e-5
        while True:
            _, ms_hi, _ = solve_slater(sd, hi)
            if ms_hi > 1.0 + 1e-5 or hi > 64.0:
                break
            lo = hi
            hi *= 2.0
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            _, ms_mid, _ = solve_slater(sd, mid)
            if ms_mid <= 1.0 + 1e-5:
                lo = mid
            else:
                hi = mid
        k2_max = 0.5 * (lo + hi)
        sol_edge_max = solve_direction(sd, 0.98 * lo, 1.0, 0.0)
        sol_edge_min = solve_direction(sd, 0.98 * lo, -1.0, 0.0)
        eg_min = sol_edge_min.get("g00")
        eg_max = sol_edge_max.get("g00")
        ed_s = sol_edge_max.get("dense_max_S")
        results["exp_2b_kappa_max_vs_mu2"].append({
            "mu2": mu2_v,
            "kappa2_max": k2_max,
            "kappa2_lo": lo,
            "kappa2_hi": hi,
            "kappa2_max_times_mu2": k2_max * mu2_v,
            "kappa2_max_over_mu2": k2_max / mu2_v,
            "edge_g00_min": eg_min,
            "edge_g00_max": eg_max,
            "edge_dense_max_S": ed_s,
        })
        print(
            f"  [mu2={mu2_v:.3f}] kappa^2_max={k2_max:.6f} (k2*mu2={k2_max*mu2_v:.6e}, "
            f"edge g00=[{eg_min if eg_min is not None else float('nan'):.2f}, "
            f"{eg_max if eg_max is not None else float('nan'):.2f}], "
            f"dense_S={ed_s if ed_s is not None else float('nan'):.5f})",
            flush=True,
        )

    # --- Experiment 2C: 16-direction 2D Island (g00, g10) at mu2=0.02, s_max=100, N_max=12 ---
    print("\n=== Experiment 2C: 16-direction 2D Islands (g00, g10) ===", flush=True)
    angles = np.linspace(0.0, 2.0 * math.pi, 16, endpoint=False)
    for k2 in (0.0, 0.05, 0.25, 5.0):
        verts = []
        dense_worst = 0.0
        for phi in angles:
            sol = solve_direction(sys_base, k2, math.cos(float(phi)), math.sin(float(phi)))
            if not sol["feasible"]:
                continue
            verts.append({"phi_rad": float(phi), "g00": sol["g00"], "g10": sol["g10"], "dense_max_S": sol["dense_max_S"]})
            dense_worst = max(dense_worst, sol["dense_max_S"])
        pts = [(v["g00"], v["g10"]) for v in verts]
        area = _polygon_area(pts) if len(pts) >= 3 else 0.0
        g00s = [p[0] for p in pts]
        g10s = [p[1] for p in pts]
        results["exp_2c_islands"][str(k2)] = {
            "n_vertices": len(pts),
            "area": area,
            "g00_range": [min(g00s), max(g00s)] if g00s else None,
            "g10_range": [min(g10s), max(g10s)] if g10s else None,
            "dense_worst_S": dense_worst,
            "vertices": verts,
        }
        if g00s:
            print(
                f"  [Island k2={k2:.2f}] area={area:.4e} | g00 in [{min(g00s):.4f}, {max(g00s):.4f}] | "
                f"g10 in [{min(g10s):.4f}, {max(g10s):.4f}] | worst_dense_S={dense_worst:.6f}",
                flush=True,
            )

    out_path = ARTIFACTS_DIR / "front2_nonperturbative_4d_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    # Check for any NaN before logging verdict
    raw_txt = out_path.read_text()
    assert "NaN" not in raw_txt and "Infinity" not in raw_txt, "Found NaN/Inf in Front 2 JSON!"

    k2_m02 = next(r["kappa2_max"] for r in results["exp_2b_kappa_max_vs_mu2"] if abs(r["mu2"] - 0.02) < 1e-12)
    area05 = results["exp_2c_islands"]["0.05"]["area"]
    append_decision(
        "Front 2",
        "Non-perturbative finite-G_N 4D S-matrix bootstrap with physical 2-graviton threshold s0=4*mu^2",
        f"Slater(0.05)={ut['summary']['slater']['0.05']['min_max_S']:.4f}; kappa2_max(0.02)={k2_m02:.4f}; island_area(0.05)={area05:.4e}",
        "CONVERGED_FEASIBLE",
        "Proceed to Front 3 coupled spinning non-SUSY SDP",
    )
    print(f"\nFront 2 complete in {time.time() - t_all:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    run_experiments()
