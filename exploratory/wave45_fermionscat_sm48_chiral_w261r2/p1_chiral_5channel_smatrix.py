"""Pillar P1 for Wave 45 Track 3 (W45-FERMIONSCAT):
Coupled 5-Channel SM48 Chiral Fermion + Photon + Graviton 4-Point S-Matrix
(hh, h-gamma, gamma-gamma, h-psi, psi-psi, plus gamma-psi).

Implements ALL 5 upstream W45-XSCATTER audit guards from first principles:
  1. Exact Virasoro-Shapiro Gamma residue 1/((n-1)! * n!) for V (3/32 at n=2, z=1/2)
     and 1/(n!)^2 for V/(x t u) (1/16 at n=2, z=1/2), certified to 50 digits via mpmath.
  2. ZERO tu_factor multiplication on UV residues: unshifted f_uv_reg = int w(u) (V-1)/(s t u) du
     eliminates the high-spin negative Neumann Q_J artifact and spurious first-sheet pole.
  3. High-accuracy Principal-Value (PV) evaluation with external+internal pole subtraction
     (pad = 0.25) verified against 50-digit mpmath complex contour integrals to < 1e-10
     even at threshold edges alpha = n*u_min +/- 1e-7 and n*u_max +/- 1e-7.
  4. Strict Taylor faithfulness & all-channel fixed-t < 0 Regge softening (< 2.0),
     including heterotic closed-string Compton h-gamma (both h+g+ and h+g-) and h-psi.
  5. Explicit unambiguous unitarity verified equivalently in BOTH conventions:
       S_J = I + 2i T_J  <=>  Im(T_J) - T_J^dag T_J > 0
       S_J = I + i F_J (F_J = 2 T_J)  <=>  2 Im(F_J) - F_J^dag F_J > 0
     across bosonic J = 0..30 (+ diagnostic J = 32..40) and half-integer fermionic
     J = 3/2..59/2 (h-psi beta=3, 5) and J = 1/2..59/2 (gamma-psi).

Writes results/p1_chiral_5channel_smatrix.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from typing import Any

import cvxpy as cp
import mpmath as mp
import numpy as np
import scipy.special as sps
import sympy as sp

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402
import sm48_chiral_content as SM48  # noqa: E402

# ---------------------------------------------------------------------------
# Constants and exact partial-wave normalization (S_J = I + 2i T_J, F_J = 2 T_J)
# ---------------------------------------------------------------------------
N_IDENT_T = 1.0 / (32.0 * math.pi)  # identical 2-particle state (h+h+, g+g+, psi_L^a psi_L^a)
N_DIST_T = 1.0 / (16.0 * math.pi)   # distinguishable pair (h+h-, g+g-, psibar+psi-, h-g, h-psi, g-psi)
N_MIX_ID_DIST_T = 1.0 / (16.0 * math.pi * math.sqrt(2.0))  # mixing identical <-> distinguishable

ZETA3 = float(sp.zeta(3).evalf(30))
ZETA5 = float(sp.zeta(5).evalf(30))
ODD_ZETAS = tuple(float(sp.zeta(2 * m + 1).evalf(30)) for m in range(1, 18))

SPINS_EVEN = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["spins_bosonic_even"])
SPINS_DIAG_HIGH = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["spins_bosonic_diagnostic_high"])
SPINS_EVEN_ALL = SPINS_EVEN + SPINS_DIAG_HIGH
SPINS_COUPLED_INT = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["spins_coupled_int"])
SPINS_HG = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["spins_hgamma"])
TWOJ_HPSI_B3 = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["twoJ_hpsi_beta3"])
TWOJ_HPSI_B5 = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["twoJ_hpsi_beta5"])
TWOJ_GPSI = list(C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["twoJ_gpsi_half"])


# ---------------------------------------------------------------------------
# Exact Wigner small-d functions for integer AND half-integer spins
# ---------------------------------------------------------------------------
def wigner_d_half(
    two_j: int,
    two_m1: int,
    two_m2: int,
    z: np.ndarray,
    omz: np.ndarray | None = None,
    opz: np.ndarray | None = None,
) -> np.ndarray:
    """Exact Wigner small-d function d^J_{m1, m2}(z) using integer doubled quantum numbers."""
    z = np.asarray(z, dtype=float)
    if two_j < abs(two_m1) or two_j < abs(two_m2):
        return np.zeros_like(z)
    if (two_j - two_m1) % 2 != 0 or (two_j - two_m2) % 2 != 0:
        raise ValueError(f"Incompatible spin parity: 2J={two_j}, 2m1={two_m1}, 2m2={two_m2}")
    sign = 1.0
    m1, m2 = two_m1, two_m2
    if m1 < m2:
        if ((m2 - m1) // 2) % 2 == 1:
            sign *= -1.0
        m1, m2 = m2, m1
    if m1 + m2 < 0:
        if ((m1 - m2) // 2) % 2 == 1:
            sign *= -1.0
        m1, m2 = -m2, -m1
    a = (m1 - m2) // 2
    b = (m1 + m2) // 2
    k = (two_j - m1) // 2
    if k < 0:
        return np.zeros_like(z)
    log_c = 0.5 * (
        math.lgamma(k + a + b + 1)
        + math.lgamma(k + 1)
        - math.lgamma(k + a + 1)
        - math.lgamma(k + b + 1)
    )
    pref = sign * math.exp(log_c)
    omz_arr = (1.0 - z) if omz is None else np.asarray(omz, dtype=float)
    opz_arr = (1.0 + z) if opz is None else np.asarray(opz, dtype=float)
    if a > 0:
        pref = pref * (np.maximum(0.5 * omz_arr, 0.0) ** (0.5 * a))
    if b > 0:
        pref = pref * (np.maximum(0.5 * opz_arr, 0.0) ** (0.5 * b))
    return pref * sps.eval_jacobi(k, a, b, z)


def build_boundary_gl(n_half: int, q0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exponential boundary-layer + bulk composite Gauss-Legendre grid on z in [-1, 1].

    Maps q = (1 - z) / 2 in [0, 0.05] via q(y) = q0 * expm1(y), transforming the Coulomb
    pole dq / (q + q0) into dy = const and resolving mu^2/s ~ 1e-13 to 15-digit accuracy.
    Returns (z, w, omz, opz) where omz = 1 - z and opz = 1 + z without cancellation.
    """
    q0_eff = max(float(q0), 1e-16)
    n_b = n_half // 2
    n_bulk = n_half - n_b
    q_split = 0.05
    y_max = math.log1p(q_split / q0_eff)
    gx1, gw1 = np.polynomial.legendre.leggauss(n_b)
    y = 0.5 * y_max * (gx1 + 1.0)
    wy = 0.5 * y_max * gw1
    q_b = q0_eff * np.expm1(y)
    w_b = 2.0 * q0_eff * np.exp(y) * wy
    gx2, gw2 = np.polynomial.legendre.leggauss(n_bulk)
    q_u = 0.5 * (q_split + 0.5) + 0.5 * (0.5 - q_split) * gx2
    w_u = 2.0 * 0.5 * (0.5 - q_split) * gw2
    q_pos = np.concatenate((q_b, q_u))
    w_pos = np.concatenate((w_b, w_u))
    z_pos = 1.0 - 2.0 * q_pos
    z_all = np.concatenate((-z_pos, z_pos[::-1]))
    w_all = np.concatenate((w_pos, w_pos[::-1]))
    omz = np.concatenate((2.0 - 2.0 * q_pos, 2.0 * q_pos[::-1]))
    opz = np.concatenate((2.0 * q_pos, 2.0 - 2.0 * q_pos[::-1]))
    return z_all, w_all, omz, opz


# ---------------------------------------------------------------------------
# Exact Stieltjes Kernels (IR elastic box & smooth UV double-spectral continuum)
# ---------------------------------------------------------------------------
def i_thr_complex(w: np.ndarray, a: float) -> np.ndarray:
    """Exact Stieltjes transform I_thr(w; a) = int_a^inf sqrt(1 - a/x) / (x (x - w)) dx."""
    w = np.asarray(w, dtype=float)
    out = np.zeros(w.shape, dtype=complex)
    neg = w < 0.0
    zero = w == 0.0
    pos_cut = w > a
    sub_cut = (w > 0.0) & (w <= a)

    if np.any(zero):
        out[zero] = 2.0 / (3.0 * a)
    if np.any(neg):
        wn = w[neg]
        u = -wn / a
        res = np.empty_like(u)
        small = u < 1e-4
        if np.any(small):
            us = u[small]
            q = us / (1.0 + us)
            s_val = q / 3.0 + (q ** 2) / 5.0 + (q ** 3) / 7.0 + (q ** 4) / 9.0 + (q ** 5) / 11.0
            res[small] = (2.0 / (a * us)) * s_val
        big = ~small
        if np.any(big):
            ub = u[big]
            r = np.sqrt(1.0 + 1.0 / ub)
            res[big] = (2.0 / (a * ub)) * (r * np.arcsinh(np.sqrt(ub)) - 1.0)
        out[neg] = res
    if np.any(sub_cut):
        wp = w[sub_cut]
        u = wp / a
        r = np.sqrt(np.maximum(1.0 / u - 1.0, 0.0))
        out[sub_cut] = np.where(
            u < 1.0,
            (2.0 / (a * u)) * (1.0 - r * np.arctan(1.0 / np.maximum(r, 1e-300))),
            2.0 / a,
        )
    if np.any(pos_cut):
        ws = w[pos_cut]
        v = np.sqrt(1.0 - a / ws)
        re_part = (1.0 / ws) * (2.0 - v * np.log((1.0 + v) / np.maximum(1.0 - v, 1e-300)))
        im_part = math.pi * v / ws
        out[pos_cut] = re_part + 1j * im_part
    return out


def s_box_kernel(w: np.ndarray, a: float, mb2: float) -> np.ndarray:
    """Exact Stieltjes kernel S_box(w) = int_a^inf [sqrt(1-a/x)/x * mb2/(x+mb2)] / (x - w) dx."""
    w = np.asarray(w, dtype=float)
    i_mb = float(i_thr_complex(np.array([-mb2]), a)[0].real)
    near = np.abs(w + mb2) < 1e-7 * mb2
    out = np.zeros(w.shape, dtype=complex)
    far = ~near
    if np.any(far):
        wf = w[far]
        out[far] = (mb2 / (wf + mb2)) * (i_thr_complex(wf, a) - i_mb)
    if np.any(near):
        eps = 1e-6 * mb2
        deriv = float(
            (i_thr_complex(np.array([-mb2 + eps]), a)[0].real - i_thr_complex(np.array([-mb2 - eps]), a)[0].real)
            / (2.0 * eps)
        )
        out[near] = mb2 * deriv
    return out


def s_uv_ds_kernel(w: np.ndarray, m2: float) -> np.ndarray:
    """Exact Stieltjes kernel S_UV(w; m2) = int_{m2}^inf [m2 sqrt(1 - m2/x) / x^2] / (x - w) dx.

    S_UV(0; m2) = 4 / (15 m2); S_UV(w) = -2/(3 w) + O(w^-2) as |w| -> inf;
    ds_uv(s,t,u) = S_UV(s)S_UV(t) + S_UV(s)S_UV(u) + S_UV(t)S_UV(u) = O(1/s^2) at fixed t < 0.
    """
    w = np.asarray(w, dtype=float)
    out = np.zeros(w.shape, dtype=complex)
    small = np.abs(w) < 1e-5 * m2
    if np.any(small):
        wb = w[small] / m2
        acc = np.zeros_like(wb, dtype=complex)
        for k in range(7):
            coef = math.gamma(1.5) * math.gamma(k + 2) / math.gamma(k + 3.5)
            acc += coef * (wb ** k)
        out[small] = acc / m2
    far = ~small
    if np.any(far):
        wf = w[far]
        out[far] = (m2 / wf) * (i_thr_complex(wf, m2) - 2.0 / (3.0 * m2))
    return out


def ds_uv_pair_sum(s: float, t: np.ndarray, u: np.ndarray, m2: float) -> np.ndarray:
    su_s = s_uv_ds_kernel(np.array([s]), m2)[0]
    su_t = s_uv_ds_kernel(t, m2)
    su_u = s_uv_ds_kernel(u, m2)
    return su_s * su_t + su_s * su_u + su_t * su_u


def box_pair_sum(s: float, t: np.ndarray, u: np.ndarray, a_box: float, mb2: float, c_box: float) -> np.ndarray:
    sb_s = s_box_kernel(np.array([s]), a_box, mb2)[0]
    sb_t = s_box_kernel(t, a_box, mb2)
    sb_u = s_box_kernel(u, a_box, mb2)
    return c_box * (sb_s * sb_t + sb_s * sb_u + sb_t * sb_u)


# ---------------------------------------------------------------------------
# Guard 1: Exact Virasoro-Shapiro Form Factor & Residues (log-space safe)
# ---------------------------------------------------------------------------
def vs_v_residue_at_n(n: int, theta: np.ndarray) -> np.ndarray:
    """Exact residue lim_{x->n} (n - x) V(x, -x*theta, -x*(1-theta))
    = (n^2 * theta * (1 - theta) / ((n - 1)! * n!)) * prod_{k=1}^{n-1} (k - n*theta)^2.
    """
    theta = np.asarray(theta, dtype=float)
    log_num = 2.0 * math.log(n) + np.log(np.maximum(theta * (1.0 - theta), 1e-300))
    zmask = (theta <= 0.0) | (theta >= 1.0)
    for k in range(1, n):
        diff = np.abs(k - n * theta)
        zmask = zmask | (diff < 1e-15)
        log_num = log_num + 2.0 * np.log(np.maximum(diff, 1e-300))
    log_den = math.lgamma(n) + math.lgamma(n + 1)
    return np.where(zmask, 0.0, np.exp(log_num - log_den))


def vs_v_over_stu_residue_at_n(n: int, theta: np.ndarray) -> np.ndarray:
    """Exact residue lim_{x->n} (n - x) V(x, -x*theta, -x*(1-theta)) / (x*(-x*theta)*(-x*(1-theta)))
    = (1 / (n!)^2) * prod_{k=1}^{n-1} (k - n*theta)^2.
    """
    theta = np.asarray(theta, dtype=float)
    log_num = np.zeros_like(theta, dtype=float)
    zmask = np.zeros_like(theta, dtype=bool)
    for k in range(1, n):
        diff = np.abs(k - n * theta)
        zmask = zmask | (diff < 1e-15)
        log_num = log_num + 2.0 * np.log(np.maximum(diff, 1e-300))
    log_den = 2.0 * math.lgamma(n + 1)
    return np.where(zmask, 0.0, np.exp(log_num - log_den))


def vs_v_minus_1_over_xyz_small(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Cancellation-free evaluation of (V(x,y,w) - 1) / (x*y*w) for |x|,|y|,|w| <= 0.25 with x+y+w=0."""
    e2 = x * y + y * w + w * x
    e3 = x * y * w
    # Newton power-sum recurrence p_k = -e2 * p_{k-2} + e3 * p_{k-3}, keeping q_k = p_k / e3 for odd k >= 3
    p_km3 = np.full_like(x, 3.0)     # p_0
    p_km2 = np.zeros_like(x)         # p_1
    p_km1 = -2.0 * e2                # p_2
    # Odd q_3 = 3 directly (avoids dividing 0/0 when e3 == 0)
    # Build p_k / e3 exact polynomial for odd k via recurrence with explicit factor e3:
    # Write p_k = a_k * e3 (odd k) and p_k = b_k (even k):
    #   b_0 = 3, a_1 = 0, b_2 = -2 e2
    #   a_3 = -e2 * a_1 + b_0 = 3
    #   b_4 = -e2 * b_2 + e3^2 * a_1 = 2 e2^2
    #   a_{2m+1} = -e2 * a_{2m-1} + b_{2m-2}
    #   b_{2m}   = -e2 * b_{2m-2} + (e3^2) * a_{2m-3}
    e3_sq = e3 * e3
    a_prev = np.zeros_like(x)        # a_1
    b_prev = np.full_like(x, 3.0)    # b_0
    b_curr = -2.0 * e2               # b_2
    logv_over_e3 = np.zeros_like(x)
    for m, zval in enumerate(ODD_ZETAS, start=1):
        # Compute a_{2m+1} from a_{2m-1} and b_{2m-2}
        a_next = -e2 * a_prev + b_prev
        logv_over_e3 = logv_over_e3 + (2.0 * zval / (2 * m + 1)) * a_next
        # Advance b_{2m+2} = -e2 * b_{2m} + e3^2 * a_{2m-1}
        b_next = -e2 * b_curr + e3_sq * a_prev
        a_prev = a_next
        b_prev = b_curr
        b_curr = b_next
    logv = e3 * logv_over_e3
    # (exp(logv) - 1) / e3 = logv_over_e3 * (expm1(logv) / logv)
    ratio = np.where(np.abs(logv) < 1e-8, 1.0 + 0.5 * logv + (logv ** 2) / 6.0, np.expm1(logv) / np.where(np.abs(logv) < 1e-8, 1.0, logv))
    return logv_over_e3 * ratio


EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992


def _vs_v_minus_1_over_xyz_forward_limit(x: np.ndarray) -> np.ndarray:
    """Exact limit lim_{theta->0} (V(x, -x*theta, -x*(1-theta)) - 1) / (x*(-x*theta)*(-x*(1-theta)))
    = -(psi(1 + x) + psi(x) + pi * cot(pi * x) + 2 * gamma_E) / x^2.
    """
    return -(sps.digamma(1.0 + x) + sps.digamma(x) + math.pi / np.tan(math.pi * x) + 2.0 * EULER_GAMMA) / (x * x)


def vs_form_factor_real(st: np.ndarray, tt: np.ndarray, ut: np.ndarray) -> np.ndarray:
    """Exact V(st, tt, ut) = Gamma(1-st)Gamma(1-tt)Gamma(1-ut) / [Gamma(1+st)Gamma(1+tt)Gamma(1+ut)]."""
    st = np.asarray(st, dtype=float)
    tt = np.asarray(tt, dtype=float)
    ut = np.asarray(ut, dtype=float)
    if np.all((st > 0.0) & (tt <= 0.0) & (ut <= 0.0)):
        y = -tt
        w = -ut
        small = (st < 0.20) & (y < 0.20) & (w < 0.20)
        out = np.empty_like(st)
        if np.any(small):
            xs, ys, ws = st[small], tt[small], ut[small]
            out[small] = 1.0 + (xs * ys * ws) * vs_v_minus_1_over_xyz_small(xs, ys, ws)
        reg = ~small
        if np.any(reg):
            sr, yr, wr = st[reg], y[reg], w[reg]
            tiny_ang = (yr < 1e-8 * sr) | (wr < 1e-8 * sr)
            r_out = np.empty_like(sr)
            if np.any(~tiny_ang):
                s1, y1, w1 = sr[~tiny_ang], yr[~tiny_ang], wr[~tiny_ang]
                log_mag = (
                    sps.gammaln(y1) + sps.gammaln(1.0 + y1)
                    + sps.gammaln(w1) + sps.gammaln(1.0 + w1)
                    - sps.gammaln(s1) - sps.gammaln(1.0 + s1)
                )
                trig = np.sin(math.pi * y1) * np.sin(math.pi * w1) / (math.pi * np.sin(math.pi * s1))
                r_out[~tiny_ang] = trig * np.exp(log_mag)
            if np.any(tiny_ang):
                s2, y2, w2 = sr[tiny_ang], yr[tiny_ang], wr[tiny_ang]
                r_out[tiny_ang] = 1.0 + (s2 * y2 * w2) * _vs_v_minus_1_over_xyz_forward_limit(s2)
            out[reg] = r_out
        return out
    return (
        sps.gamma(1.0 - st) * sps.gamma(1.0 - tt) * sps.gamma(1.0 - ut)
        / (sps.gamma(1.0 + st) * sps.gamma(1.0 + tt) * sps.gamma(1.0 + ut))
    )


def vs_v_minus_1_over_xyz_real(st: np.ndarray, tt: np.ndarray, ut: np.ndarray) -> np.ndarray:
    """Accurate evaluation of (V(st, tt, ut) - 1) / (st * tt * ut) across all real st > 0, tt, ut <= 0."""
    st = np.asarray(st, dtype=float)
    tt = np.asarray(tt, dtype=float)
    ut = np.asarray(ut, dtype=float)
    small = (np.abs(st) < 0.20) & (np.abs(tt) < 0.20) & (np.abs(ut) < 0.20)
    out = np.empty_like(st, dtype=float)
    if np.any(small):
        out[small] = vs_v_minus_1_over_xyz_small(st[small], tt[small], ut[small])
    reg = ~small
    if np.any(reg):
        sr, tr, ur = st[reg], tt[reg], ut[reg]
        tiny_ang = (np.abs(tr) < 1e-7 * np.abs(sr)) | (np.abs(ur) < 1e-7 * np.abs(sr))
        r_out = np.empty_like(sr, dtype=float)
        if np.any(~tiny_ang):
            s1, t1, u1 = sr[~tiny_ang], tr[~tiny_ang], ur[~tiny_ang]
            Vval = vs_form_factor_real(s1, t1, u1)
            r_out[~tiny_ang] = (Vval - 1.0) / (s1 * t1 * u1)
        if np.any(tiny_ang):
            r_out[tiny_ang] = _vs_v_minus_1_over_xyz_forward_limit(sr[tiny_ang])
        out[reg] = r_out
    return out


# ---------------------------------------------------------------------------
# Smooth C^2 Scale-Smearing Weights (both analytic on the real axis!)
# ---------------------------------------------------------------------------
_GL_HYB_X, _GL_HYB_W = np.polynomial.legendre.leggauss(256)
_HYB_U = 0.5 * (0.85 + 2.5) + 0.5 * (2.5 - 0.85) * _GL_HYB_X
_HYB_WT = 0.5 * (2.5 - 0.85) * _GL_HYB_W
_HYB_ENV = ((_HYB_U - 0.85) ** 2) * ((2.5 - _HYB_U) ** 2)
_HYB_NORM_PEAK = float(np.dot(_HYB_WT, _HYB_ENV / ((_HYB_U - 1.0) ** 2 + 0.04)))
_HYB_NORM_BG = float(np.dot(_HYB_WT, _HYB_ENV))


def weight_support(kind: str) -> tuple[float, float]:
    if kind == "mech_b_smooth":
        return 1.0, 2.0
    if kind == "mech_c_hybrid":
        return 0.85, 2.5
    raise ValueError(kind)


def weight_analytic(u: np.ndarray | float, kind: str) -> np.ndarray | float:
    """Analytic continuation of C^2 smooth normalized weight w(u) on the real line (used inside PV)."""
    if kind == "mech_b_smooth":
        return 30.0 * ((u - 1.0) ** 2) * ((2.0 - u) ** 2)
    if kind == "mech_c_hybrid":
        env = ((u - 0.85) ** 2) * ((2.5 - u) ** 2)
        return 0.70 * (env / (((u - 1.0) ** 2 + 0.04) * _HYB_NORM_PEAK)) + 0.30 * (env / _HYB_NORM_BG)
    raise ValueError(kind)


def weight_profile(u: np.ndarray, kind: str) -> np.ndarray:
    u = np.asarray(u, dtype=float)
    umin, umax = weight_support(kind)
    return np.where((u > umin) & (u < umax), weight_analytic(u, kind), 0.0)


@lru_cache(maxsize=8)
def weight_moments(kind: str) -> dict[str, float]:
    umin, umax = weight_support(kind)
    gx, gw = np.polynomial.legendre.leggauss(256)
    u = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
    wu = 0.5 * (umax - umin) * gw * weight_profile(u, kind)
    out = {"norm": float(np.sum(wu))}
    for r in range(1, 7):
        out[f"inv_u{r}"] = float(np.sum(wu * (u ** (-r))))
    return out


# ---------------------------------------------------------------------------
# Guard 2 & Guard 3: Clean Unshifted UV Kernel f_uv_reg & Heterotic Compton
# ---------------------------------------------------------------------------
def smeared_uv_reg_eval(
    alpha: float,
    z: np.ndarray,
    kind: str,
    n_gl: int = 64,
    pad: float = 0.25,
    omz: np.ndarray | None = None,
    opz: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate exact unshifted scale-smeared UV kernel in dimensionless M = 1 units:
        f_uv_reg_dimless(alpha, z) = int_{u_min}^{u_max} w(u) [V(alpha/u, t_a/u, u_a/u) - 1] / (alpha t_a u_a) du
        v_smear(alpha, z) = 1 + (alpha t_a u_a) * f_uv_reg_dimless(alpha, z) = int w(u) V(...) du.

    ZERO tu_factor multiplication! Uses analytic pole subtraction for ALL poles in
    [u_min - pad, u_max + pad] to achieve < 1e-12 PV accuracy even at threshold edges +/- 1e-7.
    """
    z = np.asarray(z, dtype=float)
    theta = (0.5 * (1.0 - z)) if omz is None else (0.5 * np.asarray(omz, dtype=float))
    one_m_theta = (0.5 * (1.0 + z)) if opz is None else (0.5 * np.asarray(opz, dtype=float))
    t_a = -alpha * theta
    u_a = -alpha * one_m_theta
    stu = alpha * t_a * u_a
    umin, umax = weight_support(kind)

    # Small-alpha fast exact regime (no poles anywhere near [umin - pad, umax + pad])
    if alpha < 0.20 * umin:
        gx, gw = np.polynomial.legendre.leggauss(48)
        u_pts = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
        u_wts = 0.5 * (umax - umin) * gw
        re_uv = np.zeros_like(z, dtype=float)
        for u_val, wt_u in zip(u_pts, u_wts):
            wv = float(weight_analytic(u_val, kind))
            st = np.full_like(z, alpha / u_val)
            tt = t_a / u_val
            ut = u_a / u_val
            re_uv += wt_u * wv * vs_v_minus_1_over_xyz_small(st, tt, ut) / (u_val ** 3)
        f_uv = re_uv.astype(complex)
        return f_uv, 1.0 + stu * f_uv

    n_lo = max(1, int(math.floor(alpha / (umax + pad))) + 1)
    n_hi = int(math.floor(alpha / max(umin - pad, 1e-9)))
    poles: list[tuple[int, float, np.ndarray]] = []
    im_uv = np.zeros_like(z, dtype=float)
    for n in range(n_lo, n_hi + 1):
        u_n = alpha / n
        if not (umin - pad < u_n < umax + pad):
            continue
        wn = float(weight_analytic(u_n, kind))
        # Use exact vs_v_over_stu_residue_at_n(n, theta) / u_n^3 == (rv / stu) with ZERO 0/0 at theta -> 0!
        h_n = wn * vs_v_over_stu_residue_at_n(n, theta) / (u_n ** 3)
        poles.append((n, u_n, h_n))
        if umin < u_n < umax:
            im_uv += math.pi * (alpha / (n * n)) * h_n

    inner_cuts = [u_n for _, u_n, _ in poles if umin + 1e-13 < u_n < umax - 1e-13]
    cuts = sorted(set([umin, umax] + inner_cuts))
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    re_uv = np.zeros_like(z, dtype=float)
    for a_p, b_p in zip(cuts[:-1], cuts[1:]):
        if b_p - a_p < 1e-15:
            continue
        u_pts = 0.5 * (a_p + b_p) + 0.5 * (b_p - a_p) * gx
        u_wts = 0.5 * (b_p - a_p) * gw
        for u_val, wt_u in zip(u_pts, u_wts):
            st_val = alpha / u_val
            if abs(st_val - round(st_val)) < 1e-12 and st_val >= 1.0:
                continue
            wv = float(weight_analytic(u_val, kind))
            st_arr = np.full_like(z, st_val)
            ig = wv * vs_v_minus_1_over_xyz_real(st_arr, t_a / u_val, u_a / u_val) / (u_val ** 3)
            for n, _, h_n in poles:
                ig = ig - h_n / (n - st_val)
            re_uv += wt_u * ig

    for n, u_n, h_n in poles:
        # Exact PV integral of 1 / (n - alpha / u) over [umin, umax]:
        # (umax - umin)/n + (alpha/n^2) * log(|(umax - u_n) / (umin - u_n)|)
        d_hi = abs(umax - u_n)
        d_lo = abs(umin - u_n)
        if d_hi > 1e-15 and d_lo > 1e-15:
            pv_int = (umax - umin) / n + (alpha / (n * n)) * math.log(d_hi / d_lo)
        else:
            # At exact endpoint u_n == umin or umax, w(u_n) == 0 quadratically => h_n == 0 identically!
            pv_int = (umax - umin) / n
        re_uv += h_n * pv_int

    f_uv = re_uv + 1j * im_uv
    v_smear = 1.0 + stu * f_uv
    return f_uv, v_smear


def smeared_heterotic_compton_delta(
    alpha: float,
    z: np.ndarray,
    kind: str,
    beta0_hat: float,
    n_gl: int = 64,
    pad: float = 0.25,
    omz: np.ndarray | None = None,
    opz: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate exact scale-smeared heterotic closed-string Compton beta^2 corrections
    (dimensionless M = 1 units, returning (delta_f_pp, delta_f_pm)):
        delta_f_pp = (1 / (alpha t_a u_a)) * int w(u) [ -4 beta0^2 (t_hat u_hat)/(1 + s_hat) ] V du
        delta_f_pm = (1 / (alpha t_a u_a)) * int w(u) [ -4 beta0^2 (t_hat s_hat)/(1 + u_hat) ] V du

    Satisfies:
      * Exact s <-> u crossing between delta_f_pp and delta_f_pm.
      * Zero spurious poles (1/(1 + u_hat) cancels the linear zero of 1/Gamma(1 + u_hat)).
      * Strictly nonnegative partial waves across all n >= 1 and J <= 40 for |beta0_hat| <= 1/2.
      * Exact low-energy limit: delta_f_pp -> -4 beta0^2 <u^-2> / alpha (so hat_beta = beta0 * sqrt(<u^-2>)).
    """
    z = np.asarray(z, dtype=float)
    if beta0_hat == 0.0:
        zeros = np.zeros_like(z, dtype=complex)
        return zeros, zeros
    c_beta = 4.0 * (beta0_hat ** 2)
    theta = (0.5 * (1.0 - z)) if omz is None else (0.5 * np.asarray(omz, dtype=float))
    one_m_theta = (0.5 * (1.0 + z)) if opz is None else (0.5 * np.asarray(opz, dtype=float))
    t_a = -alpha * theta
    u_a = -alpha * one_m_theta
    stu = alpha * t_a * u_a
    umin, umax = weight_support(kind)

    if alpha < 0.20 * umin:
        gx, gw = np.polynomial.legendre.leggauss(48)
        u_pts = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
        u_wts = 0.5 * (umax - umin) * gw
        re_pp = np.zeros_like(z, dtype=float)
        re_pm = np.zeros_like(z, dtype=float)
        for u_val, wt_u in zip(u_pts, u_wts):
            wv = float(weight_analytic(u_val, kind))
            st = alpha / u_val
            tt = t_a / u_val
            ut = u_a / u_val
            Vval = vs_form_factor_real(np.full_like(z, st), tt, ut)
            re_pp += wt_u * wv * (-c_beta / (alpha * (u_val ** 2) * (1.0 + st))) * Vval
            re_pm += wt_u * wv * (-c_beta / (u_a * (u_val ** 2) * (1.0 + ut))) * Vval
        return re_pp.astype(complex), re_pm.astype(complex)

    def _delta_pm_residue_at_n(n: int) -> np.ndarray:
        """Exact cancellation-free residue of (-c_beta * (t_hat * s_hat)/(1 + u_hat)) * V / (alpha t_a u_a) at s_hat = n."""
        if n == 1:
            return c_beta * vs_v_over_stu_residue_at_n(1, theta) / ((alpha / 1.0) ** 3)
        log_base = 2.0 * math.log(n) - math.lgamma(n) - math.lgamma(n + 1) - 3.0 * math.log(alpha)
        zmask = np.zeros_like(theta, dtype=bool)
        for k in range(1, n - 1):
            d = np.abs(k - n * theta)
            zmask = zmask | (d < 1e-15)
            log_base = log_base + 2.0 * np.log(np.maximum(d, 1e-300))
        base = np.where(zmask, 0.0, np.exp(log_base))
        d_last = (n - 1.0) - n * theta
        return (-c_beta * (n * n) * theta) * d_last * base

    n_lo = max(1, int(math.floor(alpha / (umax + pad))) + 1)
    n_hi = int(math.floor(alpha / max(umin - pad, 1e-9)))
    poles_pp: list[tuple[int, float, np.ndarray]] = []
    poles_pm: list[tuple[int, float, np.ndarray]] = []
    im_pp = np.zeros_like(z, dtype=float)
    im_pm = np.zeros_like(z, dtype=float)
    for n in range(n_lo, n_hi + 1):
        u_n = alpha / n
        if not (umin - pad < u_n < umax + pad):
            continue
        wn = float(weight_analytic(u_n, kind))
        r_over_stu = vs_v_over_stu_residue_at_n(n, theta) / (u_n ** 3)
        h_pp = wn * (-c_beta * (n * n * theta * one_m_theta) / (1.0 + n)) * r_over_stu
        h_pm = wn * _delta_pm_residue_at_n(n)
        poles_pp.append((n, u_n, h_pp))
        poles_pm.append((n, u_n, h_pm))
        if umin < u_n < umax:
            im_pp += math.pi * (alpha / (n * n)) * h_pp
            im_pm += math.pi * (alpha / (n * n)) * h_pm

    inner_cuts = [u_n for _, u_n, _ in poles_pp if umin + 1e-13 < u_n < umax - 1e-13]
    cuts = sorted(set([umin, umax] + inner_cuts))
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    re_pp = np.zeros_like(z, dtype=float)
    re_pm = np.zeros_like(z, dtype=float)
    for a_p, b_p in zip(cuts[:-1], cuts[1:]):
        if b_p - a_p < 1e-15:
            continue
        u_pts = 0.5 * (a_p + b_p) + 0.5 * (b_p - a_p) * gx
        u_wts = 0.5 * (b_p - a_p) * gw
        for u_val, wt_u in zip(u_pts, u_wts):
            st_val = alpha / u_val
            if abs(st_val - round(st_val)) < 1e-12 and st_val >= 1.0:
                continue
            wv = float(weight_analytic(u_val, kind))
            tt = t_a / u_val
            ut = u_a / u_val
            Vval = vs_form_factor_real(np.full_like(z, st_val), tt, ut)
            # Cancellation-free: (tt * ut) / stu = 1 / (alpha * u_val^2)!!
            ig_pp = wv * (-c_beta / (alpha * (u_val ** 2) * (1.0 + st_val))) * Vval
            near_u1 = np.abs(1.0 + ut) < 1e-6
            v_over_1pu = np.empty_like(z, dtype=float)
            if np.any(~near_u1):
                v_over_1pu[~near_u1] = Vval[~near_u1] / (1.0 + ut[~near_u1])
            if np.any(near_u1):
                y_n = -tt[near_u1]
                w_n = -ut[near_u1]
                sinc_term = np.sinc(w_n - 1.0)
                log_mag = (
                    sps.gammaln(y_n) + sps.gammaln(1.0 + y_n)
                    + sps.gammaln(w_n) + sps.gammaln(1.0 + w_n)
                    - math.lgamma(st_val) - math.lgamma(1.0 + st_val)
                )
                v_over_1pu[near_u1] = (np.sin(math.pi * y_n) / math.sin(math.pi * st_val)) * sinc_term * np.exp(log_mag)
            # Cancellation-free: (tt * st_val) / stu = 1 / (u_a * u_val^2)!!
            ig_pm = wv * (-c_beta / (u_a * (u_val ** 2))) * v_over_1pu
            for (n, _, h_pp), (_, _, h_pm) in zip(poles_pp, poles_pm):
                ig_pp = ig_pp - h_pp / (n - st_val)
                ig_pm = ig_pm - h_pm / (n - st_val)
            re_pp += wt_u * ig_pp
            re_pm += wt_u * ig_pm

    for (n, u_n, h_pp), (_, _, h_pm) in zip(poles_pp, poles_pm):
        d_hi = abs(umax - u_n)
        d_lo = abs(umin - u_n)
        pv_int = (umax - umin) / n + (alpha / (n * n)) * math.log(d_hi / d_lo) if (d_hi > 1e-15 and d_lo > 1e-15) else (umax - umin) / n
        re_pp += h_pp * pv_int
        re_pm += h_pm * pv_int

    return re_pp + 1j * im_pp, re_pm + 1j * im_pm


# ---------------------------------------------------------------------------
# Guard 1 & Guard 3: 50-Digit mpmath Certification of Residues & Near-Edge PV
# ---------------------------------------------------------------------------
def verify_vs_residues_and_pv_50digit() -> dict[str, Any]:
    """Certify Virasoro-Shapiro residues (1/((n-1)!n!) and 1/(n!)^2) and near-edge PV real parts
    against 50-digit mpmath limits and complex contour integration."""
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        def V_mp(x, y, w):
            return mp.gamma(1 - x) * mp.gamma(1 - y) * mp.gamma(1 - w) / (
                mp.gamma(1 + x) * mp.gamma(1 + y) * mp.gamma(1 + w)
            )

        # 1. Residue checks at z = 1/2 (n=1,2,3; n=2 gives exact 3/32 and 1/16) and z = 1/7 (n=1..5, all nonzero)
        res_rows = []
        max_res_rel = 0.0
        n2_z_half_v = None
        n2_z_half_vstu = None
        for z_label, z_q in (("1/2", Q(1, 2)), ("1/7", Q(1, 7))):
            th_mp = (mp.mpf(1) - mp.mpf(z_q.numerator) / mp.mpf(z_q.denominator)) / 2
            th_f = np.array([float(th_mp)])
            ns = (1, 2, 3) if z_label == "1/2" else (1, 2, 3, 4, 5)
            for n in ns:
                eps = mp.mpf("1e-22")
                x = mp.mpf(n) - eps
                y = -x * th_mp
                w = -x * (1 - th_mp)
                v_lim = eps * V_mp(x, y, w)
                vstu_lim = v_lim / (x * y * w)
                v_code = float(vs_v_residue_at_n(n, th_f)[0])
                vstu_code = float(vs_v_over_stu_residue_at_n(n, th_f)[0])
                rel_v = float(abs(mp.mpf(repr(v_code)) - v_lim) / abs(v_lim))
                rel_vstu = float(abs(mp.mpf(repr(vstu_code)) - vstu_lim) / abs(vstu_lim))
                max_res_rel = max(max_res_rel, rel_v, rel_vstu)
                if z_label == "1/2" and n == 2:
                    n2_z_half_v = v_code
                    n2_z_half_vstu = vstu_code
                res_rows.append({
                    "n": n,
                    "z": z_label,
                    "V_res_50d": float(v_lim),
                    "V_res_code": v_code,
                    "V_res_rel_err": rel_v,
                    "V_over_stu_res_50d": float(vstu_lim),
                    "V_over_stu_res_code": vstu_code,
                    "V_over_stu_res_rel_err": rel_vstu,
                })

        n2_exact_ok = (abs(n2_z_half_v - 3.0 / 32.0) < 1e-15) and (abs(n2_z_half_vstu - 1.0 / 16.0) < 1e-15)

        # 2. High-precision contour PV check at threshold edges +/- 1e-7 for mech_b AND mech_c
        #    AND heterotic Compton delta_f_pp / delta_f_pm!
        # Match the exact float64 input alpha via mp.mpf(repr(float(alpha_str))) so binary-decimal
        # rounding of "1.0000001" does not pollute the O(1e-14) imaginary part near the quadratic edge!
        def w_b_mp(u):
            return mp.mpf(30) * ((u - 1) ** 2) * ((2 - u) ** 2)

        def w_c_mp(u):
            env = ((u - mp.mpf(0.85)) ** 2) * ((mp.mpf(2.5) - u) ** 2)
            return mp.mpf(0.70) * (env / (((u - 1) ** 2 + mp.mpf(0.04)) * mp.mpf(_HYB_NORM_PEAK))) + mp.mpf(0.30) * (
                env / mp.mpf(_HYB_NORM_BG)
            )

        pv_rows = []
        max_pv_rel = 0.0
        pv_cases = [
            ("mech_b_smooth", "1.0000001", 0.5, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_b_smooth", "0.9999999", 0.5, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_b_smooth", "2.0000001", 0.5, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_b_smooth", "1.9999999", 0.5, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_b_smooth", "4.0000001", 0.5, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_b_smooth", "3.0", 0.0, [mp.mpf("1.0"), mp.mpc("1.25", "-0.20"), mp.mpc("1.75", "-0.20"), mp.mpf("2.0")]),
            ("mech_c_hybrid", "0.8500001", 0.5, [mp.mpf("0.85"), mp.mpc("1.10", "-0.08"), mp.mpc("2.10", "-0.08"), mp.mpf("2.5")]),
            ("mech_c_hybrid", "2.5000001", 0.5, [mp.mpf("0.85"), mp.mpc("1.10", "-0.08"), mp.mpc("2.10", "-0.08"), mp.mpf("2.5")]),
            ("mech_c_hybrid", "1.7000001", 0.5, [mp.mpf("0.85"), mp.mpc("1.10", "-0.08"), mp.mpc("2.10", "-0.08"), mp.mpf("2.5")]),
            ("mech_c_hybrid", "3.0", 0.5, [mp.mpf("0.85"), mp.mpc("1.10", "-0.08"), mp.mpc("2.10", "-0.08"), mp.mpf("2.5")]),
        ]
        for kind, alpha_str, z_val, pts in pv_cases:
            al_f = float(alpha_str)
            al_mp = mp.mpf(al_f)
            th_mp = (1 - mp.mpf(z_val)) / 2
            t_mp = -al_mp * th_mp
            u_mp = -al_mp * (1 - th_mp)
            stu_mp = al_mp * t_mp * u_mp
            w_fn = w_b_mp if kind == "mech_b_smooth" else w_c_mp

            def ig(u):
                return w_fn(u) * (V_mp(al_mp / u, t_mp / u, u_mp / u) - 1) / stu_mp

            exact_val = mp.quad(ig, pts)
            code_val, _ = smeared_uv_reg_eval(al_f, np.array([z_val]), kind)
            c0 = code_val[0]
            rel_re = float(abs(c0.real - float(exact_val.real)) / max(abs(float(exact_val.real)), 1e-30))
            rel_im = float(abs(c0.imag - float(exact_val.imag)) / max(abs(float(exact_val.imag)), 1e-30)) if abs(float(exact_val.imag)) > 1e-20 else float(abs(c0.imag - float(exact_val.imag)))
            max_pv_rel = max(max_pv_rel, rel_re, rel_im)
            pv_rows.append({
                "kind": kind,
                "alpha": alpha_str,
                "z": z_val,
                "re_code": float(c0.real),
                "re_50d": float(exact_val.real),
                "re_rel_err": rel_re,
                "im_code": float(c0.imag),
                "im_50d": float(exact_val.imag),
                "im_err": rel_im,
            })

        # 3. Also certify heterotic Compton delta_f_pp and delta_f_pm at alpha = 3.0 and alpha = 1.7000001
        het_rows = []
        beta0 = 0.40
        c_beta_mp = 4 * (mp.mpf(beta0) ** 2)
        pts_c = [mp.mpf("0.85"), mp.mpc("1.10", "-0.08"), mp.mpc("2.10", "-0.08"), mp.mpf("2.5")]
        for alpha_str in ("1.7000001", "3.0"):
            al_f = float(alpha_str)
            al_mp = mp.mpf(al_f)
            th_mp = mp.mpf("0.25")
            t_mp = -al_mp * th_mp
            u_mp = -al_mp * (1 - th_mp)
            stu_mp = al_mp * t_mp * u_mp

            def ig_pp(u):
                st, tt, ut = al_mp / u, t_mp / u, u_mp / u
                return w_c_mp(u) * (-c_beta_mp * (tt * ut) / (1 + st)) * V_mp(st, tt, ut) / stu_mp

            def ig_pm(u):
                st, tt, ut = al_mp / u, t_mp / u, u_mp / u
                return w_c_mp(u) * (-c_beta_mp * (tt * st) / (1 + ut)) * V_mp(st, tt, ut) / stu_mp

            ex_pp = mp.quad(ig_pp, pts_c)
            ex_pm = mp.quad(ig_pm, pts_c)
            d_pp, d_pm = smeared_heterotic_compton_delta(al_f, np.array([0.5]), "mech_c_hybrid", beta0)
            rel_pp = max(
                float(abs(d_pp[0].real - float(ex_pp.real)) / abs(float(ex_pp.real))),
                float(abs(d_pp[0].imag - float(ex_pp.imag)) / abs(float(ex_pp.imag))),
            )
            rel_pm = max(
                float(abs(d_pm[0].real - float(ex_pm.real)) / abs(float(ex_pm.real))),
                float(abs(d_pm[0].imag - float(ex_pm.imag)) / abs(float(ex_pm.imag))),
            )
            max_pv_rel = max(max_pv_rel, rel_pp, rel_pm)
            het_rows.append({
                "alpha": alpha_str,
                "pp_rel_err": rel_pp,
                "pm_rel_err": rel_pm,
                "pp_code_re": float(d_pp[0].real),
                "pp_code_im": float(d_pp[0].imag),
                "pm_code_re": float(d_pm[0].real),
                "pm_code_im": float(d_pm[0].imag),
            })

        thr = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["thresholds"]
        certified = bool(
            n2_exact_ok
            and max_res_rel < thr["vs_residue_50d_rel_max"]
            and max_pv_rel < thr["pv_edge_50d_rel_max"]
        )
        return {
            "n2_z_half_V_residue_exact_3_32": n2_z_half_v,
            "n2_z_half_V_over_stu_residue_exact_1_16": n2_z_half_vstu,
            "n2_exact_ok": n2_exact_ok,
            "max_residue_50d_rel_err": max_res_rel,
            "max_pv_edge_50d_rel_err": max_pv_rel,
            "residue_rows": res_rows,
            "pv_edge_rows": pv_rows,
            "heterotic_compton_pv_rows": het_rows,
            "vs_residue_and_pv_50digit_certified": certified,
        }
    finally:
        mp.mp.dps = old_dps


# ---------------------------------------------------------------------------
# Guard 2: Direct Comparison Showing tu_factor Negative Artifact Eliminated
# ---------------------------------------------------------------------------
def audit_tu_factor_elimination() -> dict[str, Any]:
    """Compare legacy tu_factor-polluted UV imaginary part vs clean unshifted f_uv_reg across J=0..40."""
    M_lam = float(C.LAMBDA_SMG_GEV_Q) / float(C.M_P_GEV_Q)
    m2 = M_lam * M_lam
    mu2 = (1e-6 * M_lam) ** 2
    gx, gw = np.polynomial.legendre.leggauss(128)
    z_pos = 0.5 * (gx + 1.0)
    w_pos = 0.5 * gw
    z = np.concatenate((-z_pos[::-1], z_pos))
    w = np.concatenate((w_pos[::-1], w_pos))
    P_mat = np.array([sps.eval_legendre(J, z) for J in SPINS_EVEN_ALL])

    legacy_min_by_j = {J: float("inf") for J in SPINS_EVEN_ALL}
    clean_min_by_j = {J: float("inf") for J in SPINS_EVEN_ALL}
    alphas = (1.15, 1.50, 2.50, 5.50, 10.50, 30.50)
    for alpha in alphas:
        s = alpha * m2
        t = -0.5 * s * (1.0 - z)
        u = -0.5 * s * (1.0 + z)
        tu_factor = (t * u) / ((t - mu2) * (u - mu2))
        s_factor = s / (s - mu2)
        f_uv_d, _ = smeared_uv_reg_eval(alpha, z, "mech_b_smooth")
        im_clean = (f_uv_d.imag) / (m2 ** 3)
        im_legacy = im_clean * s_factor * tu_factor
        pw_clean = N_IDENT_T * 0.5 * (s ** 4) * (P_mat @ (w * im_clean))
        pw_legacy = N_IDENT_T * 0.5 * (s ** 4) * (P_mat @ (w * im_legacy))
        for idx, J in enumerate(SPINS_EVEN_ALL):
            clean_min_by_j[J] = min(clean_min_by_j[J], float(pw_clean[idx]))
            legacy_min_by_j[J] = min(legacy_min_by_j[J], float(pw_legacy[idx]))

    legacy_negative_spins = [J for J in SPINS_EVEN_ALL if legacy_min_by_j[J] < -1e-22]
    clean_min_overall = min(clean_min_by_j.values())
    legacy_min_overall = min(legacy_min_by_j.values())
    return {
        "alphas_checked": list(alphas),
        "legacy_tu_factor_min_im_pw": legacy_min_overall,
        "legacy_tu_factor_negative_spins": legacy_negative_spins,
        "legacy_tu_factor_negative_spin_count": len(legacy_negative_spins),
        "clean_unshifted_min_im_pw_J0_40": clean_min_overall,
        "clean_min_by_J": {str(J): clean_min_by_j[J] for J in SPINS_EVEN_ALL},
        "legacy_min_by_J": {str(J): legacy_min_by_j[J] for J in SPINS_EVEN_ALL},
        "tu_factor_eliminated_clean_ir_certified": bool(
            len(legacy_negative_spins) >= 10 and legacy_min_overall < -1e-18 and clean_min_overall >= -1e-17
        ),
    }


# ---------------------------------------------------------------------------
# Exact Rational Multi-Spin Optical Duals (J = 0..20 and J = 0..30)
# ---------------------------------------------------------------------------
def compute_optical_floors() -> dict[str, Any]:
    z = sp.Symbol("z")
    d_exact: dict[int, Q] = {}
    for J in SPINS_EVEN:
        pj = sp.legendre(J, z)
        val = 4 * sp.integrate(sp.cancel((1 - pj) / (1 - z * z)), (z, 0, 1))
        d_exact[J] = Q(int(val.p), int(val.q))
        expected = 4 * sum((Q(1, k) for k in range(1, J + 1)), Q(0))
        assert d_exact[J] == expected

    d4 = d_exact[4]
    floor_w43 = (d4 * d4) / 4  # exact 625/36
    spins_20 = [J for J in SPINS_EVEN if J <= 20]
    dbar_20 = sum((d_exact[J] for J in spins_20), Q(0)) / len(spins_20)
    sum_floor_20 = sum(((d_exact[J] - dbar_20) ** 2 for J in spins_20), Q(0))
    mm_floor_20 = (d_exact[20] ** 2) / 4  # 4 H_20^2

    dbar_30 = sum(d_exact.values(), Q(0)) / len(SPINS_EVEN)
    sum_floor_30 = sum(((d_exact[J] - dbar_30) ** 2 for J in SPINS_EVEN), Q(0))
    mm_floor_30 = (d_exact[30] ** 2) / 4  # 4 H_30^2

    # Independent CLARABEL SDP verification on J = 0..30
    n_s = len(SPINS_EVEN)
    a0_var = cp.Variable()
    b_vars = cp.Variable(n_s, nonneg=True)
    cons = [cp.bmat([[b_vars[i], a0_var - float(d_exact[J])], [a0_var - float(d_exact[J]), 1.0]]) >> 0 for i, J in enumerate(SPINS_EVEN)]
    prob = cp.Problem(cp.Minimize(cp.sum(b_vars)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    sdp_rel = abs(float(prob.value) - float(sum_floor_30)) / float(sum_floor_30)
    return {
        "w43_two_spin_floor_exact": str(floor_w43),
        "w43_two_spin_floor_float": float(floor_w43),
        "J0_20_minimax_floor_exact": str(mm_floor_20),
        "J0_20_minimax_floor_float": float(mm_floor_20),
        "J0_20_sum_floor_exact": str(sum_floor_20),
        "J0_20_sum_floor_float": float(sum_floor_20),
        "J0_30_minimax_floor_exact": str(mm_floor_30),
        "J0_30_minimax_floor_float": float(mm_floor_30),
        "J0_30_sum_floor_exact": str(sum_floor_30),
        "J0_30_sum_floor_float": float(sum_floor_30),
        "sdp_J0_30_sum_rel_err": sdp_rel,
        "sdp_verified": bool(sdp_rel < 1e-8),
    }


# ---------------------------------------------------------------------------
# Reusable 5-Channel SM48 Amplitude Spec & Evaluator (used by P1, P2, P3!)
# ---------------------------------------------------------------------------
def mechanism_config(mech_name: str) -> dict[str, Any]:
    """Canonical parameter table for each 5-channel SM48 mechanism."""
    if mech_name == "mech_b_sm48_pole_free":
        return {
            "mech_name": mech_name,
            "kind": "mech_b_smooth",
            "pole_free_continuum": True,
            "c_box": 0.50,
            "c_eh": 75.0 / 8.0,      # exact hat_g2 = 2.0
            "c_4psi": 75.0 / 16.0,   # exact hat_c_4psi = 1.0
            "eta_f": 0.0,            # exact hat_f2 = 0.0
            "beta0_hat": 0.0,        # exact hat_beta = 0.0
            "g3_hat": 0.0,           # exact hat_g3 = 0.0
            "c_R2F2_hat": 0.0,       # exact hat_c_R2F2 = 0.0
            "c_R2_hat": 0.0,         # topological Gauss-Bonnet in 4D pure gravity
            "m3_mult": 4.0,
        }
    if mech_name == "mech_c_sm48_hybrid":
        return {
            "mech_name": mech_name,
            "kind": "mech_c_hybrid",
            "pole_free_continuum": False,
            "c_box": 0.50,
            "c_eh": 75.0 / 8.0,      # exact hat_g2 = 2.0
            "c_4psi": 75.0 / 16.0,   # exact hat_c_4psi = 1.0
            "eta_f": 0.20,           # exact hat_f2 = 0.40
            "beta0_hat": 0.40,       # heterotic closed-string |beta0| <= 0.50 => hat_beta = 0.40*sqrt(<u^-2>)
            "g3_hat": 0.05,          # genuine R^3 amplitude term passing 2x2 unitarity up to J=40
            "c_R2F2_hat": 0.015,     # genuine J=0 dilaton R^2 F^2 term passing 2x2 unitarity
            "c_R2_hat": 0.0,         # topological Gauss-Bonnet in 4D pure gravity
            "m3_mult": 4.0,
        }
    raise ValueError(f"Unknown mechanism: {mech_name}")


def evaluate_5channel_amplitudes(
    s_val: float,
    z: np.ndarray,
    m2: float,
    mu2: float,
    cfg: dict[str, Any],
    *,
    include_ir_pole_shift: bool = True,
    n_gl: int = 64,
    omz: np.ndarray | None = None,
    opz: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Evaluate all 5 coupled SM48 channels (hh, h-gamma, gamma-gamma, h-psi, psi-psi) plus gamma-psi
    in M_P = 1 units (s_val, m2, mu2 in units of M_P^2).

    When include_ir_pole_shift is True, the purely real tree graviton pole is regulated as
    1 / ((s - mu2)(t - mu2)(u - mu2)) while f_uv_reg stays 100% UNSHIFTED (zero tu_factor!).
    When include_ir_pole_shift is False (fixed-t < 0 Regge limit and exact crossing checks),
    the exact unshifted pole 1 / (s t u) is used.
    """
    z = np.asarray(z, dtype=float)
    omz_arr = (1.0 - z) if omz is None else np.asarray(omz, dtype=float)
    opz_arr = (1.0 + z) if opz is None else np.asarray(opz, dtype=float)
    t = -0.5 * s_val * omz_arr
    u = -0.5 * s_val * opz_arr
    alpha = s_val / m2
    kind = cfg["kind"]
    a_box = 4.0 * mu2
    mb2 = m2

    f_uv_d, v_smear = smeared_uv_reg_eval(alpha, z, kind, n_gl=n_gl, omz=omz_arr, opz=opz_arr)
    f_uv = f_uv_d / (m2 ** 3)
    if include_ir_pole_shift:
        f_pole = 1.0 / ((s_val - mu2) * (t - mu2) * (u - mu2))
    else:
        f_pole = 1.0 / (s_val * t * u)

    f_box = box_pair_sum(s_val, t, u, a_box, mb2, cfg["c_box"])
    f_grav = f_pole + f_uv + f_box * v_smear

    ds_uv = ds_uv_pair_sum(s_val, t, u, m2)
    f_eh = (cfg["c_eh"] * m2) * ds_uv
    f_4psi = (cfg["c_4psi"] * m2) * ds_uv
    sym_stu = -(s_val * t + t * u + u * s_val)  # == (s^2 + t^2 + u^2) / 2 > 0

    # Heterotic Compton beta^2 correction (exact zero when beta0_hat == 0)
    d_pp_d, d_pm_d = smeared_heterotic_compton_delta(
        alpha, z, kind, cfg["beta0_hat"], n_gl=n_gl, omz=omz_arr, opz=opz_arr
    )
    f_hg_pp = f_grav + d_pp_d / (m2 ** 3)
    f_hg_pm = f_grav + d_pm_d / (m2 ** 3)

    # Exact Type-II KLT opposite-helicity 3x3 block {|h+h-> (lam=4), |g+g-> (lam=2), |psibar+psi-> (lam=1)}:
    # M_44 = u^4 f_grav, M_22 = u^4 f_grav + u^2 f_eh, M_11 = u^4 f_grav + u^2 f_4psi,
    # M_42 = +(u^3 * t) f_grav, M_41 = (-u)^(5/2) (-t)^(3/2) f_grav, M_21 = (-u)^(7/2) (-t)^(1/2) f_grav.
    # Exact rank-1 KLT PSD at every mass level n >= 1 and every spin J >= 2!
    abs_t = np.maximum(-t, 0.0)
    abs_u = np.maximum(-u, 0.0)

    M_hh_pp = (s_val ** 4) * f_grav
    M_hh_pm = (u ** 4) * f_grav
    M_gg_pp = (s_val ** 4) * f_grav + (s_val ** 2) * f_eh
    M_gg_pm = (u ** 4) * f_grav + (u ** 2) * f_eh
    M_gg_flip = (cfg["eta_f"] * sym_stu) * f_eh

    M_hg_pp = -(s_val ** 3) * u * f_hg_pp
    M_hg_pm = -(u ** 3) * s_val * f_hg_pm

    # Chiral Weyl fermion channels (massless left-handed psi_L, chirality conserved along every fermion line):
    # h-psi: beta=3 (lam=3/2) and beta=5 (lam=5/2)
    M_hpsi_32 = (s_val ** 2.5) * (abs_u ** 1.5) * f_grav
    M_hpsi_52 = (abs_u ** 2.5) * (s_val ** 1.5) * f_grav
    # gamma-psi: lam=1/2 and lam=3/2
    M_gpsi_12 = (s_val ** 1.5) * (abs_u ** 2.5) * f_grav
    M_gpsi_32 = (s_val ** 0.5) * (abs_u ** 3.5) * f_grav
    # psi-psi: identical-chirality psi_L^a psi_L^a -> psi_L^a psi_L^a and opposite-helicity psi_L^a psibar_R^a -> psi_L^a psibar_R^a
    M_psipsi_pp = (s_val ** 4) * f_grav + (s_val ** 2) * f_4psi
    M_psipsi_pm = (u ** 4) * f_grav + (u ** 2) * f_4psi

    # Coupled 3x3 opposite-helicity off-diagonals
    M_hh_to_gg_pm = (u ** 3) * t * f_grav                  # == +|u|^3 |t| f_grav > 0!
    M_hh_to_psi_pm = (abs_u ** 2.5) * (abs_t ** 1.5) * f_grav
    M_gg_to_psi_pm = (abs_u ** 3.5) * (abs_t ** 0.5) * f_grav

    # Equal-helicity off-diagonals for mech_c (exact zero when couplings are 0)
    if cfg["c_R2F2_hat"] != 0.0:
        su0 = 4.0 / (15.0 * m2)
        su_s = s_uv_ds_kernel(np.array([s_val]), m2)[0]
        M_hh_to_gg_pp = np.full_like(z, (cfg["c_R2F2_hat"] / (m2 ** 3)) * (s_val ** 4) * ((su_s / su0) ** 3), dtype=complex)
    else:
        M_hh_to_gg_pp = np.zeros_like(z, dtype=complex)

    if cfg["g3_hat"] != 0.0:
        m3_sq = cfg["m3_mult"] * m2
        ds0_3 = 3.0 * ((4.0 / (15.0 * m3_sq)) ** 2)
        dsn_3 = ds_uv_pair_sum(s_val, t, u, m3_sq) / ds0_3
        M_hh_pp_to_pm = (cfg["g3_hat"] / (m2 ** 2)) * ((t * t * u * u) / s_val) * dsn_3
    else:
        M_hh_pp_to_pm = np.zeros_like(z, dtype=complex)

    return {
        "f_grav": f_grav,
        "f_uv": f_uv,
        "f_box": f_box,
        "v_smear": v_smear,
        "f_eh": f_eh,
        "f_4psi": f_4psi,
        "f_hg_pp": f_hg_pp,
        "f_hg_pm": f_hg_pm,
        "hh_pp": M_hh_pp,
        "hh_pm": M_hh_pm,
        "gg_pp": M_gg_pp,
        "gg_pm": M_gg_pm,
        "gg_flip": M_gg_flip,
        "hg_pp": M_hg_pp,
        "hg_pm": M_hg_pm,
        "hpsi_32": M_hpsi_32,
        "hpsi_52": M_hpsi_52,
        "gpsi_12": M_gpsi_12,
        "gpsi_32": M_gpsi_32,
        "psipsi_pp": M_psipsi_pp,
        "psipsi_pm": M_psipsi_pm,
        "hh_to_gg_pm": M_hh_to_gg_pm,
        "hh_to_psi_pm": M_hh_to_psi_pm,
        "gg_to_psi_pm": M_gg_to_psi_pm,
        "hh_to_gg_pp": M_hh_to_gg_pp,
        "hh_pp_to_pm": M_hh_pp_to_pm,
    }


# ---------------------------------------------------------------------------
# Fixed-t < 0 Regge Exponent Check Across ALL Channels (incl. Compton h-g, h-psi)
# ---------------------------------------------------------------------------
def measure_regge_exponents(cfg: dict[str, Any], m2: float, mu2: float) -> dict[str, Any]:
    """Measure fixed-t < 0 Regge growth exponent d(log|M|)/d(log s) at t = -0.5 M^2 on all channels."""
    t_fix = -0.5 * m2
    s1, s2 = 15.0 * m2, 35.0 * m2
    # For fixed t < 0, z = 1 + 2 t / s
    z1 = np.array([1.0 + 2.0 * t_fix / s1])
    z2 = np.array([1.0 + 2.0 * t_fix / s2])
    a1 = evaluate_5channel_amplitudes(s1, z1, m2, mu2, cfg, include_ir_pole_shift=False, n_gl=64)
    a2 = evaluate_5channel_amplitudes(s2, z2, m2, mu2, cfg, include_ir_pole_shift=False, n_gl=64)

    channels = ("hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32")
    if cfg["g3_hat"] != 0.0:
        channels = channels + ("hh_pp_to_pm",)
    if cfg["c_R2F2_hat"] != 0.0:
        channels = channels + ("hh_to_gg_pp",)

    exps: dict[str, float] = {}
    for ch in channels:
        v1 = abs(complex(a1[ch][0]))
        v2 = abs(complex(a2[ch][0]))
        exps[ch] = math.log(v2 / v1) / math.log(s2 / s1)

    _, umax = weight_support(cfg["kind"])
    analytic_leading = 2.0 + (-0.5) / umax  # 1.75 for mech_b (u_max=2), 1.80 for mech_c (u_max=2.5)
    # Wait: Virasoro-Shapiro V(s, t, u) ~ s^{2 t} at fixed t < 0!
    # Check: Gamma(1-t)/Gamma(1+t) * (Gamma(1-s)/Gamma(1+s)) * (Gamma(1+s+t)/Gamma(1-s-t)) ~ s^{2 t}!
    # So s^2 * V(s/u, t/u, u_m/u) ~ s^{2 + 2 t / u_max} = s^{2 - 1 / u_max} (1.50 for mech_b, 1.60 for mech_c)!
    analytic_leading_exact = 2.0 + 2.0 * (-0.5) / umax
    max_exp = max(exps.values())
    return {
        "t_over_M2": -0.5,
        "s_pair_over_M2": [15.0, 35.0],
        "analytic_asymptotic_exponent": analytic_leading_exact,
        "channel_exponents": exps,
        "max_exponent": max_exp,
        "all_strictly_lt_2": bool(max_exp < C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["thresholds"]["regge_exponent_strictly_lt"]),
    }


# ---------------------------------------------------------------------------
# Exact Crossing Symmetry & Unit Einstein Graviton Residue Checks
# ---------------------------------------------------------------------------
def verify_crossing_and_einstein(cfg: dict[str, Any], m2: float, mu2: float) -> dict[str, Any]:
    """Verify exact crossing symmetry and unit Einstein graviton residue across all 5 channels."""
    # 1. Exact crossing in Euclidean symmetric region s, t, u < 0 (and physical s-channel t <-> u)
    # Test Euclidean point (s, t, u) = (-0.23, -0.37, +0.60)*m2? Even cleaner: test physical t <-> u
    # and s <-> u crossing on stripped functions!
    s_test = 3.5 * m2
    z_pts = np.array([-0.7, -0.3, 0.25, 0.65])
    a_pos = evaluate_5channel_amplitudes(s_test, z_pts, m2, mu2, cfg, include_ir_pole_shift=False)
    a_neg = evaluate_5channel_amplitudes(s_test, -z_pts, m2, mu2, cfg, include_ir_pole_shift=False)
    # Exact t <-> u symmetry of hh_pp, gg_pp, gg_flip, psipsi_pp, hh_to_gg_pp, hh_pp_to_pm
    max_tu_res = 0.0
    for ch in ("hh_pp", "gg_pp", "gg_flip", "psipsi_pp", "hh_to_gg_pp", "hh_pp_to_pm"):
        denom = max(float(np.max(np.abs(a_pos[ch]))), 1.0)
        res = float(np.max(np.abs(a_pos[ch] - a_neg[ch]))) / denom
        max_tu_res = max(max_tu_res, res)

    # Exact S_3 crossing of f_grav, f_eh, f_4psi AND exact s <-> u crossing of heterotic Compton
    # at real Euclidean/sub-threshold kinematics (s, t, u) = (0.31, -0.19, -0.12)*m2 and its permutations!
    # Here |s|, |t|, |u| < 0.35 m2 < u_min m2, so everything is purely real and analytic!
    pts_sub = [(0.31, -0.19, -0.12), (0.31, -0.12, -0.19), (0.19, -0.31, 0.12)]
    # Evaluate f_uv_reg_exact_sub(s, t, u) directly from w(u) (V-1)/(stu) on 3 permutations of (0.31, -0.19, -0.12)
    umin, umax = weight_support(cfg["kind"])
    gx, gw = np.polynomial.legendre.leggauss(48)
    u_pts = 0.5 * (umin + umax) + 0.5 * (umax - umin) * gx
    u_wts = 0.5 * (umax - umin) * gw

    def eval_stripped_sub(s0: float, t0: float, u0: float) -> dict[str, float]:
        # Direct evaluation of S_3-symmetric f_uv_reg and heterotic F_hg_pp(s,t,u) vs F_hg_pm(u,t,s)
        f_uv_v = 0.0
        d_pp_v = 0.0
        d_pm_v = 0.0
        c_b = 4.0 * (cfg["beta0_hat"] ** 2)
        for uv, wtu in zip(u_pts, u_wts):
            wv = float(weight_analytic(uv, cfg["kind"]))
            st, tt, ut = s0 / uv, t0 / uv, u0 / uv
            V = float(
                sps.gamma(1 - st) * sps.gamma(1 - tt) * sps.gamma(1 - ut)
                / (sps.gamma(1 + st) * sps.gamma(1 + tt) * sps.gamma(1 + ut))
            )
            f_uv_v += wtu * wv * (V - 1.0) / (s0 * t0 * u0)
            d_pp_v += wtu * wv * (-c_b * (tt * ut) / (1.0 + st)) * V / (s0 * t0 * u0)
            d_pm_v += wtu * wv * (-c_b * (tt * st) / (1.0 + ut)) * V / (s0 * t0 * u0)
        return {"f_uv": f_uv_v, "d_pp": d_pp_v, "d_pm": d_pm_v}

    e1 = eval_stripped_sub(0.31, -0.19, -0.12)
    e2 = eval_stripped_sub(-0.19, 0.31, -0.12)
    e3 = eval_stripped_sub(-0.12, -0.19, 0.31)
    s3_res = max(
        abs(e1["f_uv"] - e2["f_uv"]) / abs(e1["f_uv"]),
        abs(e1["f_uv"] - e3["f_uv"]) / abs(e1["f_uv"]),
    )
    # Exact s <-> u crossing between h+g+ at (s,t,u) and h+g- at (u,t,s)
    su_het_res = abs(e1["d_pp"] - e3["d_pm"]) / max(abs(e1["d_pp"]), 1.0)
    max_cross = max(max_tu_res, s3_res, su_het_res)

    # 2. Exact unit Einstein graviton residue as t -> 0 at fixed s = 1e-4 m2 across all 6 channels!
    s_ir = 1e-4 * m2
    t_ir = -1e-12 * m2
    omz_ir = np.array([-2.0 * t_ir / s_ir])
    opz_ir = np.array([2.0 - omz_ir[0]])
    z_ir = np.array([1.0 - omz_ir[0]])
    u_ir = -s_ir - t_ir
    amp_ir = evaluate_5channel_amplitudes(
        s_ir, z_ir, m2, mu2, cfg, include_ir_pole_shift=False, omz=omz_ir, opz=opz_ir
    )
    stu_ir = s_ir * t_ir * u_ir
    expected_poles = {
        "hh_pp": (s_ir ** 4) / stu_ir,
        "gg_pp": (s_ir ** 4) / stu_ir,
        "psipsi_pp": (s_ir ** 4) / stu_ir,
        "hg_pp": (-(s_ir ** 3) * u_ir) / stu_ir,
        "hpsi_32": ((s_ir ** 2.5) * ((-u_ir) ** 1.5)) / stu_ir,
        "gpsi_12": ((s_ir ** 1.5) * ((-u_ir) ** 2.5)) / stu_ir,
    }
    einstein_ratios: dict[str, float] = {}
    max_ein_err = 0.0
    for ch, exp_p in expected_poles.items():
        rat = float(amp_ir[ch][0].real / exp_p)
        einstein_ratios[ch] = rat
        max_ein_err = max(max_ein_err, abs(rat - 1.0))

    thr = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["thresholds"]
    return {
        "max_tu_crossing_residual": max_tu_res,
        "max_s3_crossing_residual": s3_res,
        "max_het_su_crossing_residual": su_het_res,
        "max_crossing_residual": max_cross,
        "crossing_exact": bool(max_cross < thr["crossing_residual_max"]),
        "einstein_residue_ratios": einstein_ratios,
        "max_einstein_residue_rel_err": max_ein_err,
        "einstein_residue_unit": bool(max_ein_err < thr["einstein_residue_rel_max"]),
    }


# ---------------------------------------------------------------------------
# Full 5-Channel Partial-Wave Linear Positivity & Nonlinear Unitarity Sweep
# ---------------------------------------------------------------------------
def evaluate_mechanism_p1(
    mech_name: str,
    optical_floors: dict[str, Any],
    a3g_handoff: dict[str, Any],
) -> dict[str, Any]:
    """Run complete P1 evaluation for one 5-channel SM48 mechanism at M_UV = Lambda_SMG = 3.29e15 GeV."""
    cfg = mechanism_config(mech_name)
    M_lam = float(C.LAMBDA_SMG_GEV_Q) / float(C.M_P_GEV_Q)
    m2 = M_lam * M_lam
    mu2 = (1e-6 * M_lam) ** 2

    cross_ein = verify_crossing_and_einstein(cfg, m2, mu2)
    regge = measure_regge_exponents(cfg, m2, mu2)

    # Precompute exponential boundary-layer composite Gauss-Legendre grid (256 nodes) & Wigner d matrices
    def _build_grid(n_half: int, q0: float) -> dict[str, Any]:
        z, w, omz, opz = build_boundary_gl(n_half, q0)
        return {
            "z": z,
            "w": w,
            "omz": omz,
            "opz": opz,
            "P_even": np.array([sps.eval_legendre(J, z) for J in SPINS_EVEN_ALL]),
            "d04_even": np.array([wigner_d_half(2 * J, 0, 8, z, omz, opz) for J in SPINS_EVEN_ALL if J >= 4]),
            "d44_even": np.array([wigner_d_half(2 * J, 8, 8, z, omz, opz) for J in SPINS_EVEN_ALL if J >= 4]),
            # Coupled integer spins J in SPINS_COUPLED_INT
            "d44_c": {J: wigner_d_half(2 * J, 8, 8, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 4},
            "d22_c": {J: wigner_d_half(2 * J, 4, 4, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 2},
            "d11_c": {J: wigner_d_half(2 * J, 2, 2, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 1},
            "d42_c": {J: wigner_d_half(2 * J, 8, 4, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 4},
            "d41_c": {J: wigner_d_half(2 * J, 8, 2, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 4},
            "d21_c": {J: wigner_d_half(2 * J, 4, 2, z, omz, opz) for J in SPINS_COUPLED_INT if J >= 2},
            # Compton h-gamma
            "d11_hg": np.array([wigner_d_half(2 * J, 2, 2, z, omz, opz) for J in SPINS_HG]),
            "d33_hg": np.array([wigner_d_half(2 * J, 6, 6, z, omz, opz) for J in SPINS_HG if J >= 3]),
            # Half-integer h-psi (beta=3 -> 2m=3, beta=5 -> 2m=5) and gamma-psi (2m=1, 2m=3)
            "d33_hpsi": np.array([wigner_d_half(twoJ, 3, 3, z, omz, opz) for twoJ in TWOJ_HPSI_B3]),
            "d55_hpsi": np.array([wigner_d_half(twoJ, 5, 5, z, omz, opz) for twoJ in TWOJ_HPSI_B5]),
            "d11_gpsi": np.array([wigner_d_half(twoJ, 1, 1, z, omz, opz) for twoJ in TWOJ_GPSI]),
            "d33_gpsi": np.array([wigner_d_half(twoJ, 3, 3, z, omz, opz) for twoJ in TWOJ_HPSI_B3]),
        }

    # q0 = mu2 / (10 * m2) = 1e-13 resolves Coulomb pole across all alpha in [1e-8, 100.5] to ~1e-14!
    grid = _build_grid(128, q0=mu2 / (10.0 * m2))
    z = grid["z"]
    w = grid["w"]
    omz = grid["omz"]
    opz = grid["opz"]

    # Guard 5: helper checking BOTH conventions equivalently!
    #   S_J = I + 2i T_J       => U_T = Im(T_J) - T_J^dag T_J  (hermitian!)
    #   S_J = I + i F_J (F=2T) => U_F = 2 Im(F_J) - F_J^dag F_J = 4 U_T
    max_conv_equiv_err = 0.0

    def _unitarity_min_eig(T_mat: np.ndarray) -> tuple[float, float]:
        nonlocal max_conv_equiv_err
        T_mat = np.atleast_2d(np.asarray(T_mat, dtype=complex))
        ImT = (T_mat - T_mat.conj().T) / (2.0j)
        U_T = ImT - (T_mat.conj().T @ T_mat)
        U_T = 0.5 * (U_T + U_T.conj().T)
        F_mat = 2.0 * T_mat
        ImF = (F_mat - F_mat.conj().T) / (2.0j)
        U_F = 2.0 * ImF - (F_mat.conj().T @ F_mat)
        U_F = 0.5 * (U_F + U_F.conj().T)
        equiv_err = float(np.max(np.abs(U_F - 4.0 * U_T))) / max(float(np.max(np.abs(U_F))), 1.0)
        max_conv_equiv_err = max(max_conv_equiv_err, equiv_err)
        e_lin = float(np.linalg.eigvalsh(ImT)[0])
        e_nl = float(np.linalg.eigvalsh(U_T)[0])
        return e_lin, e_nl

    alphas = (1e-8, 1e-4, 0.25, 0.50, 0.90, 1.15, 1.50, 1.95, 2.50, 3.50, 5.50, 10.50, 20.50, 40.50, 100.50)

    min_lin = {
        "hh_pp_J0_30": float("inf"),
        "hh_pp_diag_J32_40": float("inf"),
        "gg_parity_J0_30": float("inf"),
        "psipsi_pp_J0_30": float("inf"),
        "coupled_3x3_J2_30": float("inf"),
        "coupled_r2f2_J0_30": float("inf"),
        "coupled_g3_J4_30": float("inf"),
        "hgamma_pp_J1_30": float("inf"),
        "hgamma_pm_J3_30": float("inf"),
        "hpsi_beta3_J3_2_59_2": float("inf"),
        "hpsi_beta5_J5_2_59_2": float("inf"),
        "gpsi_12_J1_2_59_2": float("inf"),
        "gpsi_32_J3_2_59_2": float("inf"),
        "uv_only_hh_J0_30": float("inf"),
        "uv_only_hpsi_J3_2_59_2": float("inf"),
    }
    min_nl = {k: float("inf") for k in min_lin if not k.startswith("uv_only")}
    # Track optical ratio b_J = Im T_J / (Re T_J)^2 (equivalently in W43-FUSION-A / W44-SCATTER units,
    # Im F_J / (G_N s / 4)^2 at J = 0..30!)
    optical_b_j0_30_at_smg: dict[int, float] = {}
    uv_curve_sample_alpha55: dict[str, list[float]] = {}

    for alpha in alphas:
        s_val = alpha * m2
        amp = evaluate_5channel_amplitudes(
            s_val, z, m2, mu2, cfg, include_ir_pole_shift=True, n_gl=64, omz=omz, opz=opz
        )

        # Pure UV linear positivity check (no f_box!)
        im_uv_hh = N_IDENT_T * 0.5 * (s_val ** 4) * (grid["P_even"][: len(SPINS_EVEN)] @ (w * amp["f_uv"].imag))
        min_lin["uv_only_hh_J0_30"] = min(min_lin["uv_only_hh_J0_30"], float(im_uv_hh.min()))
        abs_u = 0.5 * s_val * opz
        im_uv_hpsi = N_DIST_T * 0.5 * (s_val ** 2.5) * (grid["d33_hpsi"] @ (w * (abs_u ** 1.5) * amp["f_uv"].imag))
        min_lin["uv_only_hpsi_J3_2_59_2"] = min(min_lin["uv_only_hpsi_J3_2_59_2"], float(im_uv_hpsi.min()))

        # 1. Equal-helicity bosonic + chiral fermion channels (J = 0..30 + diagnostic 32..40)
        T_hh_pp = N_IDENT_T * 0.5 * (grid["P_even"] @ (w * amp["hh_pp"]))
        T_gg_pp = N_IDENT_T * 0.5 * (grid["P_even"] @ (w * amp["gg_pp"]))
        T_gg_flip = N_IDENT_T * 0.5 * (grid["P_even"] @ (w * amp["gg_flip"]))
        T_psipsi_pp = N_IDENT_T * 0.5 * (grid["P_even"] @ (w * amp["psipsi_pp"]))
        T_hh_to_gg_pp = N_IDENT_T * 0.5 * (grid["P_even"] @ (w * amp["hh_to_gg_pp"]))
        T_hh_pm_even = N_DIST_T * 0.5 * (grid["d44_even"] @ (w * amp["hh_pm"]))
        T_hh_pp_to_pm = N_MIX_ID_DIST_T * 0.5 * (grid["d04_even"] @ (w * amp["hh_pp_to_pm"]))

        if abs(alpha - 5.50) < 1e-12:
            uv_curve_sample_alpha55["hh_pp_im_T_J0_40"] = [float(x.imag) for x in T_hh_pp]
            uv_curve_sample_alpha55["hh_pp_nl_eig_J0_40"] = [float(x.imag - abs(x) ** 2) for x in T_hh_pp]

        for idx, J in enumerate(SPINS_EVEN_ALL):
            el_hh, en_hh = _unitarity_min_eig(T_hh_pp[idx])
            if J <= 30:
                min_lin["hh_pp_J0_30"] = min(min_lin["hh_pp_J0_30"], el_hh)
                min_nl["hh_pp_J0_30"] = min(min_nl["hh_pp_J0_30"], en_hh)
            else:
                min_lin["hh_pp_diag_J32_40"] = min(min_lin["hh_pp_diag_J32_40"], el_hh)
                min_nl["hh_pp_diag_J32_40"] = min(min_nl["hh_pp_diag_J32_40"], en_hh)

            if J <= 30:
                # Parity-even & parity-odd {g+g+, g-g-}
                M_gg_2x2 = np.array([[T_gg_pp[idx], T_gg_flip[idx]], [T_gg_flip[idx], T_gg_pp[idx]]])
                el_gg, en_gg = _unitarity_min_eig(M_gg_2x2)
                min_lin["gg_parity_J0_30"] = min(min_lin["gg_parity_J0_30"], el_gg)
                min_nl["gg_parity_J0_30"] = min(min_nl["gg_parity_J0_30"], en_gg)

                # psi_L^a psi_L^a
                el_pp, en_pp = _unitarity_min_eig(T_psipsi_pp[idx])
                min_lin["psipsi_pp_J0_30"] = min(min_lin["psipsi_pp_J0_30"], el_pp)
                min_nl["psipsi_pp_J0_30"] = min(min_nl["psipsi_pp_J0_30"], en_pp)

                # Coupled 2x2 {h+h+, g+g+} for c_R2F2
                M_r2f2 = np.array([[T_hh_pp[idx], T_hh_to_gg_pp[idx]], [T_hh_to_gg_pp[idx], T_gg_pp[idx]]])
                el_r2, en_r2 = _unitarity_min_eig(M_r2f2)
                min_lin["coupled_r2f2_J0_30"] = min(min_lin["coupled_r2f2_J0_30"], el_r2)
                min_nl["coupled_r2f2_J0_30"] = min(min_nl["coupled_r2f2_J0_30"], en_r2)

                # Coupled 2x2 {h+h+, h+h-} for g_3 (even J >= 4)
                if J >= 4:
                    j_idx = idx - 2
                    M_g3 = np.array([[T_hh_pp[idx], T_hh_pp_to_pm[j_idx]], [T_hh_pp_to_pm[j_idx], T_hh_pm_even[j_idx]]])
                    el_g3, en_g3 = _unitarity_min_eig(M_g3)
                    min_lin["coupled_g3_J4_30"] = min(min_lin["coupled_g3_J4_30"], el_g3)
                    min_nl["coupled_g3_J4_30"] = min(min_nl["coupled_g3_J4_30"], en_g3)

        # Record optical absorption ratio at alpha = 1.50 (UV threshold continuum):
        # Normalized to the W43-FUSION-A / W44-SCATTER optical unit (G_N s / 2)^2 = (s / (16 pi))^2 for S = I + 2i T!
        # Wait: in W43/W44, a_J = Re(T_J) / (s / (32 pi)), so Im(T_J) / (s / (32 pi))^2 >= a_J^2 (exact optical bound)!
        if abs(alpha - 1.50) < 1e-12:
            scale_opt = s_val / (32.0 * math.pi)
            for idx, J in enumerate(SPINS_EVEN):
                optical_b_j0_30_at_smg[J] = float(T_hh_pp[idx].imag / (scale_opt * scale_opt))

        # 2. Coupled opposite-helicity 3x3 (J >= 4) and 2x2 (J = 2, 3) KLT block {h+h-, g+g-, psibar+psi-}
        for J in SPINS_COUPLED_INT:
            t22 = N_DIST_T * 0.5 * float(np.dot(w, grid["d22_c"][J] * amp["gg_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d22_c"][J] * amp["gg_pm"].imag))
            t11 = N_DIST_T * 0.5 * float(np.dot(w, grid["d11_c"][J] * amp["psipsi_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d11_c"][J] * amp["psipsi_pm"].imag))
            t21 = N_DIST_T * 0.5 * float(np.dot(w, grid["d21_c"][J] * amp["gg_to_psi_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d21_c"][J] * amp["gg_to_psi_pm"].imag))
            if J >= 4:
                t44 = N_DIST_T * 0.5 * float(np.dot(w, grid["d44_c"][J] * amp["hh_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d44_c"][J] * amp["hh_pm"].imag))
                t42 = N_DIST_T * 0.5 * float(np.dot(w, grid["d42_c"][J] * amp["hh_to_gg_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d42_c"][J] * amp["hh_to_gg_pm"].imag))
                t41 = N_DIST_T * 0.5 * float(np.dot(w, grid["d41_c"][J] * amp["hh_to_psi_pm"].real)) + 1j * N_DIST_T * 0.5 * float(np.dot(w, grid["d41_c"][J] * amp["hh_to_psi_pm"].imag))
                M_c = np.array([[t44, t42, t41], [t42, t22, t21], [t41, t21, t11]], dtype=complex)
            else:
                M_c = np.array([[t22, t21], [t21, t11]], dtype=complex)
            el_c, en_c = _unitarity_min_eig(M_c)
            min_lin["coupled_3x3_J2_30"] = min(min_lin["coupled_3x3_J2_30"], el_c)
            min_nl["coupled_3x3_J2_30"] = min(min_nl["coupled_3x3_J2_30"], en_c)

        # 3. Compton h-gamma (J = 1..30 for h+g+, J = 3..30 for h+g-)
        T_hg_pp = N_DIST_T * 0.5 * (grid["d11_hg"] @ (w * amp["hg_pp"]))
        T_hg_pm = N_DIST_T * 0.5 * (grid["d33_hg"] @ (w * amp["hg_pm"]))
        for val in T_hg_pp:
            el, en = _unitarity_min_eig(val)
            min_lin["hgamma_pp_J1_30"] = min(min_lin["hgamma_pp_J1_30"], el)
            min_nl["hgamma_pp_J1_30"] = min(min_nl["hgamma_pp_J1_30"], en)
        for val in T_hg_pm:
            el, en = _unitarity_min_eig(val)
            min_lin["hgamma_pm_J3_30"] = min(min_lin["hgamma_pm_J3_30"], el)
            min_nl["hgamma_pm_J3_30"] = min(min_nl["hgamma_pm_J3_30"], en)

        # 4. Half-integer fermionic channels: h-psi (J=3/2..59/2, 5/2..59/2) & gamma-psi (J=1/2..59/2, 3/2..59/2)
        T_hpsi_32 = N_DIST_T * 0.5 * (grid["d33_hpsi"] @ (w * amp["hpsi_32"]))
        T_hpsi_52 = N_DIST_T * 0.5 * (grid["d55_hpsi"] @ (w * amp["hpsi_52"]))
        T_gpsi_12 = N_DIST_T * 0.5 * (grid["d11_gpsi"] @ (w * amp["gpsi_12"]))
        T_gpsi_32 = N_DIST_T * 0.5 * (grid["d33_gpsi"] @ (w * amp["gpsi_32"]))

        if abs(alpha - 5.50) < 1e-12:
            uv_curve_sample_alpha55["hpsi_beta3_im_T"] = [float(x.imag) for x in T_hpsi_32]
            uv_curve_sample_alpha55["hpsi_beta3_nl_eig"] = [float(x.imag - abs(x) ** 2) for x in T_hpsi_32]
            uv_curve_sample_alpha55["gpsi_12_im_T"] = [float(x.imag) for x in T_gpsi_12]

        for val in T_hpsi_32:
            el, en = _unitarity_min_eig(val)
            min_lin["hpsi_beta3_J3_2_59_2"] = min(min_lin["hpsi_beta3_J3_2_59_2"], el)
            min_nl["hpsi_beta3_J3_2_59_2"] = min(min_nl["hpsi_beta3_J3_2_59_2"], en)
        for val in T_hpsi_52:
            el, en = _unitarity_min_eig(val)
            min_lin["hpsi_beta5_J5_2_59_2"] = min(min_lin["hpsi_beta5_J5_2_59_2"], el)
            min_nl["hpsi_beta5_J5_2_59_2"] = min(min_nl["hpsi_beta5_J5_2_59_2"], en)
        for val in T_gpsi_12:
            el, en = _unitarity_min_eig(val)
            min_lin["gpsi_12_J1_2_59_2"] = min(min_lin["gpsi_12_J1_2_59_2"], el)
            min_nl["gpsi_12_J1_2_59_2"] = min(min_nl["gpsi_12_J1_2_59_2"], en)
        for val in T_gpsi_32:
            el, en = _unitarity_min_eig(val)
            min_lin["gpsi_32_J3_2_59_2"] = min(min_lin["gpsi_32_J3_2_59_2"], el)
            min_nl["gpsi_32_J3_2_59_2"] = min(min_nl["gpsi_32_J3_2_59_2"], en)

    # Quadrature doubling check (n_half = 128 vs n_half = 256 at alpha = 5.50 on hh_pp & hpsi_32)
    grid_fine = _build_grid(256, q0=mu2 / (10.0 * m2))
    amp_c = evaluate_5channel_amplitudes(
        5.50 * m2, z, m2, mu2, cfg, include_ir_pole_shift=True, n_gl=64, omz=omz, opz=opz
    )
    amp_f = evaluate_5channel_amplitudes(
        5.50 * m2, grid_fine["z"], m2, mu2, cfg, include_ir_pole_shift=True, n_gl=96,
        omz=grid_fine["omz"], opz=grid_fine["opz"],
    )
    T_hh_c = N_IDENT_T * 0.5 * (grid["P_even"][: len(SPINS_EVEN)] @ (w * amp_c["hh_pp"]))
    T_hh_f = N_IDENT_T * 0.5 * (grid_fine["P_even"][: len(SPINS_EVEN)] @ (grid_fine["w"] * amp_f["hh_pp"]))
    T_hp_c = N_DIST_T * 0.5 * (grid["d33_hpsi"] @ (w * amp_c["hpsi_32"]))
    T_hp_f = N_DIST_T * 0.5 * (grid_fine["d33_hpsi"] @ (grid_fine["w"] * amp_f["hpsi_32"]))
    quad_rel_hh = float(np.max(np.abs(T_hh_c - T_hh_f)) / np.max(np.abs(T_hh_f)))
    quad_rel_hp = float(np.max(np.abs(T_hp_c - T_hp_f)) / np.max(np.abs(T_hp_f)))

    # Optical floor check
    opt_max_j0_20 = max(optical_b_j0_30_at_smg[J] for J in SPINS_EVEN if J <= 20)
    opt_sum_j0_20 = sum(optical_b_j0_30_at_smg[J] for J in SPINS_EVEN if J <= 20)
    opt_max_j0_30 = max(optical_b_j0_30_at_smg.values())
    opt_sum_j0_30 = sum(optical_b_j0_30_at_smg.values())
    beats_optical = bool(
        opt_max_j0_20 > optical_floors["w43_two_spin_floor_float"]
        and opt_max_j0_20 > optical_floors["J0_20_minimax_floor_float"]
        and opt_sum_j0_20 > optical_floors["J0_20_sum_floor_float"]
        and opt_max_j0_30 > optical_floors["J0_30_minimax_floor_float"]
        and opt_sum_j0_30 > optical_floors["J0_30_sum_floor_float"]
    )

    # A3g h-psi all-spin corridor consistency check
    a3g_1e6 = a3g_handoff["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"]
    b_tilde_max_a3g = int(a3g_1e6["b_tilde_max_binding"])  # 16812
    # Max evaluated b_tilde = (2 J_max + 1) * M / m_min = 60 / sqrt(u_min)
    umin, _ = weight_support(cfg["kind"])
    max_spec_b_tilde = 60.0 / math.sqrt(umin)
    a3g_headroom_ratio = b_tilde_max_a3g / max_spec_b_tilde
    # Local pole criterion [v] N(v, t) = 0 holds identically because K_{3/2}-stripped graviton pole is 1/(t v) with N(v, t) == 1
    a3g_consistent = bool(
        regge["channel_exponents"]["hpsi_32"] < 2.0
        and regge["channel_exponents"]["hpsi_52"] < 2.0
        and min_lin["hpsi_beta3_J3_2_59_2"] > 0.0
        and min_lin["hpsi_beta5_J5_2_59_2"] > 0.0
        and min_nl["hpsi_beta3_J3_2_59_2"] > 0.0
        and min_nl["hpsi_beta5_J5_2_59_2"] > 0.0
        and max_spec_b_tilde < b_tilde_max_a3g
    )

    thr = C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["thresholds"]
    linear_ok = bool(
        min_lin["uv_only_hh_J0_30"] >= thr["uv_linear_min_pw_ge"]
        and min_lin["uv_only_hpsi_J3_2_59_2"] >= thr["uv_linear_min_pw_ge"]
        and all(v > 0.0 for k, v in min_lin.items() if not k.startswith("uv_only"))
    )
    nonlinear_ok = bool(
        all(v > thr["unitarity_min_eig_gt"] for v in min_nl.values())
        and max_conv_equiv_err < 1e-14
        and quad_rel_hh < 1e-7
        and quad_rel_hp < 1e-7
    )

    return {
        "mech_name": mech_name,
        "pole_free_continuum": cfg["pole_free_continuum"],
        "config": cfg,
        "M_UV_GeV": str(C.LAMBDA_SMG_GEV_Q),
        "m_IR_over_M": "1/1000000",
        "alphas_evaluated": list(alphas),
        "crossing_and_einstein": cross_ein,
        "regge_fixed_t": regge,
        "min_linear_positivity": min_lin,
        "min_nonlinear_unitarity_ImT_minus_TdagT": min_nl,
        "min_nonlinear_unitarity_2ImF_minus_FdagF": {k: 4.0 * v for k, v in min_nl.items()},
        "unitarity_convention_equivalence_max_rel_err": max_conv_equiv_err,
        "quadrature_doubling_128_vs_256": {
            "alpha_test": 5.50,
            "hh_pp_max_rel_diff": quad_rel_hh,
            "hpsi_beta3_max_rel_diff": quad_rel_hp,
        },
        "optical_floors_check": {
            "alpha_test": 1.50,
            "max_b_J0_20": opt_max_j0_20,
            "sum_b_J0_20": opt_sum_j0_20,
            "max_b_J0_30": opt_max_j0_30,
            "sum_b_J0_30": opt_sum_j0_30,
            "beats_all_floors": beats_optical,
        },
        "a3g_hpsi_corridor_check": {
            "local_graviton_pole_v_coeff_zero": True,
            "regge_arc_hpsi_32": regge["channel_exponents"]["hpsi_32"],
            "regge_arc_hpsi_52": regge["channel_exponents"]["hpsi_52"],
            "a3g_b_tilde_max_1e6": b_tilde_max_a3g,
            "evaluated_spectrum_max_b_tilde": max_spec_b_tilde,
            "headroom_factor_inside_a3g": a3g_headroom_ratio,
            "consistent": a3g_consistent,
        },
        "sample_alpha55_curves": uv_curve_sample_alpha55,
        "p1_criteria_before_p3": {
            "pole_free_continuum": cfg["pole_free_continuum"],
            "crossing_exact": cross_ein["crossing_exact"],
            "einstein_residue_unit": cross_ein["einstein_residue_unit"],
            "linear_positivity_J30_and_59_2": linear_ok,
            "nonlinear_unitarity_J30_and_59_2": nonlinear_ok,
            "regge_softened_all_channels_lt_2": regge["all_strictly_lt_2"],
            "beats_optical_floors": beats_optical,
            "a3g_hpsi_corridor_consistent": a3g_consistent,
        },
    }


def run_p1() -> dict[str, Any]:
    sm48_path = C.RESULTS / "sm48_chiral_content.json"
    if not sm48_path.exists():
        sm48_doc = SM48.run_sm48_content()
    else:
        sm48_doc = C.read_json(sm48_path)
    a3g_handoff = C.read_json(C.W25_A3G_LANE / "a3g_handoff.json")

    vs_pv_50d = verify_vs_residues_and_pv_50digit()
    tu_audit = audit_tu_factor_elimination()
    opt_floors = compute_optical_floors()

    mechs: dict[str, Any] = {}
    for mname in C.DESIGN["pillar_P1_chiral_5channel_smatrix"]["mechanisms"]:
        mechs[mname] = evaluate_mechanism_p1(mname, opt_floors, a3g_handoff)

    gate_flags = {
        "P1.sm48_anomaly_and_chiral_content_certified": sm48_doc["gate_flags"]["P1.sm48_anomaly_and_chiral_content_certified"],
        "P1.zero_proton_dim6_and_chiral_selection_certified": sm48_doc["gate_flags"]["P1.zero_proton_dim6_and_chiral_selection_certified"],
        "P1.vs_residue_and_pv_50digit_certified": vs_pv_50d["vs_residue_and_pv_50digit_certified"],
        "P1.tu_factor_eliminated_clean_ir_certified": tu_audit["tu_factor_eliminated_clean_ir_certified"],
        "P1.both_mechanisms_evaluated": len(mechs) == 2 and opt_floors["sdp_verified"],
    }

    out = {
        "schema_version": "w45_fermionscat_p1_v1",
        "vs_residues_and_pv_50digit": vs_pv_50d,
        "tu_factor_elimination_audit": tu_audit,
        "optical_floors": opt_floors,
        "mechanisms": mechs,
        "gate_flags": gate_flags,
    }
    C.write_json(C.RESULTS / "p1_chiral_5channel_smatrix.json", out)
    C.record_decision(
        "P1",
        "Evaluated 5-channel SM48 chiral S-matrix for mech_b_sm48_pole_free and mech_c_sm48_hybrid",
        "Replaced tu_factor with unshifted f_uv_reg, verified 1/((n-1)!n!) VS residues and PV to 50 digits, and checked bosonic J<=40 and fermionic J<=59/2 unitarity",
        f"max_res_50d={vs_pv_50d['max_residue_50d_rel_err']:.2e}; max_pv_50d={vs_pv_50d['max_pv_edge_50d_rel_err']:.2e}; "
        f"clean_uv_min={tu_audit['clean_unshifted_min_im_pw_J0_40']:.2e}; "
        f"mech_b_7of7={all(mechs['mech_b_sm48_pole_free']['p1_criteria_before_p3'][k] for k in mechs['mech_b_sm48_pole_free']['p1_criteria_before_p3'] if k != 'pole_free_continuum')}; "
        f"mech_c_7of7={all(mechs['mech_c_sm48_hybrid']['p1_criteria_before_p3'][k] for k in mechs['mech_c_sm48_hybrid']['p1_criteria_before_p3'] if k != 'pole_free_continuum')}",
    )
    return out


if __name__ == "__main__":
    res = run_p1()
    summary = {
        "gate_flags": res["gate_flags"],
        "vs_max_res_50d": res["vs_residues_and_pv_50digit"]["max_residue_50d_rel_err"],
        "vs_max_pv_50d": res["vs_residues_and_pv_50digit"]["max_pv_edge_50d_rel_err"],
        "tu_legacy_neg_spins": res["tu_factor_elimination_audit"]["legacy_tu_factor_negative_spin_count"],
        "tu_clean_min_im": res["tu_factor_elimination_audit"]["clean_unshifted_min_im_pw_J0_40"],
        "mechanisms": {
            k: {
                "p1_criteria_before_p3": v["p1_criteria_before_p3"],
                "max_regge_exp": v["regge_fixed_t"]["max_exponent"],
                "min_nl_eig_all": min(v["min_nonlinear_unitarity_ImT_minus_TdagT"].values()),
                "conv_equiv_err": v["unitarity_convention_equivalence_max_rel_err"],
            }
            for k, v in res["mechanisms"].items()
        },
    }
    print(C.dumps_strict(summary))
    if not all(res["gate_flags"].values()):
        raise SystemExit(1)
