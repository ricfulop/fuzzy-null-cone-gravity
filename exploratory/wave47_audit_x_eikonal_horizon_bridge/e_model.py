"""Independent model of the W46-EIKONAL-BRIDGE eikonal phases (W47-XEIKONAL audit).

Re-derived and re-implemented from the definitions stated in the W46 source and the W45 formulas it consumes;
no audited module is imported. Model definitions that W46 fixes (the regime boundaries alpha = 1 and 25, the
large-b tail switch b > 9 b_I_max with b_I_max taken over the 64-node smearing rule, the q cut-offs, the
partial-wave clamp and the helicity-flip tails) are reproduced as definitions; every integral is evaluated with
the audit's own quadrature, converged by node doubling.

Units: reduced Planck units M_P = 1, G = 1/(8 pi), R_s = 2 G sqrt(s).

Independent derivations used here (each checked in tests/test_audit.py):
  * S_UV(w) = int_0^1 y sqrt(1 - y) / (m^2 - w y) dy, so S_UV(w) + 2/(3w) has the closed form below and
    S_UV(s) + S_UV(-s) is evaluated without the float64 1 - v cancellation of the W45 kernel.
  * int_0^inf q dq J_0(b q) S_UV(-q^2) = int_0^1 sqrt(1 - y) K_0(m b / sqrt(y)) dy.
  * int_0^inf q dq J_0(b q) e^{-a q^2}(1 + i a_I q^2) / (q^2 + mu^2) -> K_0(mu b) - E_1(b^2/4a)/2 + i a_I e^{-b^2/4a} / (2a).
  * The smeared Virasoro-Shapiro amplitude at s + i0 equals its u-integral along a contour in the lower half
    u-plane (the s-channel poles u_n = (alpha + i0)/n lie above the real axis).
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Any

import numpy as np
import scipy.linalg as sla
import scipy.special as sps

G = 1.0 / (8.0 * math.pi)
M_P_GEV = 2.43536e18
EPS_IR = 1e-6
EULER = 0.57721566490153286060651209008240243104215933593992
C_EH = 75.0 / 8.0
C_4PSI = 75.0 / 16.0
N_IDENT = 1.0 / (32.0 * math.pi)
N_DIST = 1.0 / (16.0 * math.pi)
ALPHA_SPH = 25.0

# Helicity-preserving kernel exponents p_c of K_c(xi) = (1 - xi)^p_c, and identical-particle flags (W46 model).
W46_SPECS: dict[str, tuple[float, bool]] = {
    "hh_pp": (-1.0, True), "hh_pm": (3.0, False), "hg_pp": (0.0, False), "hg_pm": (2.0, False),
    "gg_pp": (-1.0, True), "gg_pm": (3.0, False), "hpsi_32": (0.5, False), "hpsi_52": (1.5, False),
    "psipsi_pp": (-1.0, True), "psipsi_pm": (3.0, False), "gpsi_12": (1.5, False), "gpsi_32": (2.5, False),
}
CHANNELS = tuple(W46_SPECS)


# ------------------------------------------------------------------------------------------------ model variants
class Variant:
    """Prefactor definitions. 'w46' = as implemented by W46 (W45 prefactors); 'repaired' = F3 repair_rule;
    'repaired_a' = F3a diagnostic (only gpsi_12, gpsi_32 and gg_to_psi_pm with sign -1)."""

    def __init__(self, name: str):
        if name not in ("w46", "repaired", "repaired_a"):
            raise ValueError(name)
        self.name = name
        self.fix_gpsi = name in ("repaired", "repaired_a")
        self.fix_ggpsi = name in ("repaired", "repaired_a")
        self.fix_psipsi = name == "repaired"

    # eikonal kernel K_c(xi) multiplying V / q^2 in a helicity-preserving channel (includes the (1 - xi)^-1)
    def kernel(self, ch: str, xi: np.ndarray) -> np.ndarray:
        xi = np.asarray(xi, dtype=float)
        if self.fix_gpsi and ch == "gpsi_12":
            return (1.0 - xi) ** 0.5
        if self.fix_gpsi and ch == "gpsi_32":
            return (1.0 - xi) ** 1.5
        if self.fix_psipsi and ch == "psipsi_pp":
            return (1.0 - 1.5 * xi * (1.0 - xi)) / (1.0 - xi)
        if self.fix_psipsi and ch == "psipsi_pm":
            return (1.0 - xi) * ((1.0 - xi) ** 2 + 1.5 * xi)
        return (1.0 - xi) ** W46_SPECS[ch][0]

    # gamma-gamma -> psi-psibar off-diagonal: returns (power of q in the q-measure, J order, xi exponent, sign,
    # overall factor as a function of sqrt(s)); integrand = factor * q^qpow * J_1(bq) (1 - xi)^xpow * V
    def d21_spec(self, sqs: float) -> tuple[int, float, float]:
        if self.fix_ggpsi:
            return 2, 1.5, -G / sqs
        return 0, 2.5, G * sqs

    def uv_amp(self, ch: str, s: float, t: np.ndarray, u: np.ndarray, f_uv: np.ndarray,
               f_eh: np.ndarray, f_4p: np.ndarray) -> np.ndarray:
        at = np.maximum(-t, 0.0)
        au = np.maximum(-u, 0.0)
        if ch == "gpsi_12" and self.fix_gpsi:
            return s ** 2.5 * au ** 1.5 * f_uv
        if ch == "gpsi_32" and self.fix_gpsi:
            return s ** 1.5 * au ** 2.5 * f_uv
        if ch == "gg_to_psi_pm" and self.fix_ggpsi:
            return -(au ** 2.5) * at ** 1.5 * f_uv
        if ch == "psipsi_pp" and self.fix_psipsi:
            return s ** 2 * np.abs(s ** 2 - 1.5 * t * u) * f_uv + s ** 2 * f_4p
        if ch == "psipsi_pm" and self.fix_psipsi:
            return u ** 2 * np.abs(u ** 2 - 1.5 * s * t) * f_uv + u ** 2 * f_4p
        table = {
            "hh_pp": s ** 4 * f_uv, "hh_pm": u ** 4 * f_uv,
            "hg_pp": -(s ** 3) * u * f_uv, "hg_pm": -(u ** 3) * s * f_uv,
            "gg_pp": s ** 4 * f_uv + s ** 2 * f_eh, "gg_pm": u ** 4 * f_uv + u ** 2 * f_eh,
            "hpsi_32": s ** 2.5 * au ** 1.5 * f_uv, "hpsi_52": au ** 2.5 * s ** 1.5 * f_uv,
            "psipsi_pp": s ** 4 * f_uv + s ** 2 * f_4p, "psipsi_pm": u ** 4 * f_uv + u ** 2 * f_4p,
            "gpsi_12": s ** 1.5 * au ** 2.5 * f_uv, "gpsi_32": s ** 0.5 * au ** 3.5 * f_uv,
            "hh_to_gg_pm": u ** 3 * t * f_uv, "hh_to_psi_pm": au ** 2.5 * at ** 1.5 * f_uv,
            "gg_to_psi_pm": au ** 3.5 * at ** 0.5 * f_uv,
        }
        return table[ch]


# ------------------------------------------------------------------------------------------------ quadrature
@lru_cache(maxsize=64)
def gauss_legendre(n: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def gl_interval(n: int, a: float, b: float) -> tuple[np.ndarray, np.ndarray]:
    x, w = gauss_legendre(n)
    return 0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * (b - a) * w


def smear_weight(u: np.ndarray) -> np.ndarray:
    return 30.0 * (u - 1.0) ** 2 * (2.0 - u) ** 2


@lru_cache(maxsize=16)
def smear_rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    u, w = gl_interval(n, 1.0, 2.0)
    return u, w * smear_weight(u)


# W46 model definition: b_I_max and a_R(min) are taken over the 64-node Gauss-Legendre smearing rule.
_DEF_U64 = gl_interval(64, 1.0, 2.0)[0]
_DEF_W64 = smear_rule(64)[1]


def a_r_of(alpha: float, m2: float, u: np.ndarray) -> np.ndarray:
    return (2.0 / (u * m2)) * (np.log(alpha / u) + EULER)


def a_i_of(m2: float, u: np.ndarray) -> np.ndarray:
    return math.pi / (u * m2)


def b_i_max_def(alpha: float, m2: float) -> float:
    return math.sqrt(4.0 * float(np.max(a_r_of(alpha, m2, _DEF_U64))))


def a_r_min_def(alpha: float, m2: float) -> float:
    return float(np.min(a_r_of(alpha, m2, _DEF_U64)))


def b_i_mean_def(alpha: float, m2: float) -> float:
    """Unweighted node mean used by the W46 overlap certification."""
    return math.sqrt(4.0 * float(np.mean(a_r_of(alpha, m2, _DEF_U64))))


def b_regge_width(sqs: float, m_uv: float, n_u: int = 96) -> float:
    """Weighted Regge width b_I = sqrt(4 <a_R>_w) (W46 E2 definition; 1/m_uv for alpha <= 2)."""
    m2 = m_uv * m_uv
    alpha = sqs * sqs / m2
    if alpha <= 2.0:
        return 1.0 / m_uv
    u, w = smear_rule(n_u)
    return math.sqrt(4.0 * float(np.dot(w, a_r_of(alpha, m2, u))))


# ------------------------------------------------------------------------------------------------ ACV Gaussian
def delta_gauss(b: float, s: float, m2: float, mu: float, n_u: int = 96) -> complex:
    alpha = s / m2
    u, w = smear_rule(n_u)
    a_r = a_r_of(alpha, m2, u)
    a_i = a_i_of(m2, u)
    z0 = b * b / (4.0 * a_r)
    re = float(sps.k0(mu * b)) - 0.5 * sps.exp1(z0)
    im = (a_i / (2.0 * a_r)) * np.exp(-z0)
    return complex(G * s * float(np.dot(w, re)), G * s * float(np.dot(w, im)))


def im_delta_gauss(b: float, sqs: float, m_uv: float, n_u: int = 96) -> float:
    s = sqs * sqs
    m2 = m_uv * m_uv
    if s / m2 <= 1.0:
        return 0.0
    u, w = smear_rule(n_u)
    a_r = a_r_of(s / m2, m2, u)
    return G * s * float(np.dot(w, (a_i_of(m2, u) / (2.0 * a_r)) * np.exp(-b * b / (4.0 * a_r))))


# ------------------------------------------------------------------------------------------------ Regge form factor
_BERN = (1.0 / 6.0, -1.0 / 30.0, 1.0 / 42.0, -1.0 / 30.0, 5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0, -3617.0 / 510.0)


def log_gamma_shift(x: np.ndarray, tau: np.ndarray) -> np.ndarray:
    """log Gamma(x - tau) - log Gamma(x) for x > tau >= 0 (Stirling-Binet difference for x >= 40)."""
    x = np.broadcast_to(np.asarray(x, dtype=float), np.broadcast(np.asarray(x), np.asarray(tau)).shape)
    tau = np.broadcast_to(np.asarray(tau, dtype=float), x.shape)
    out = np.empty(x.shape, dtype=float)
    big = x >= 40.0
    if np.any(big):
        xb, tb = x[big], tau[big]
        y = xb - tb
        acc = -tb * np.log(xb) + (y - 0.5) * np.log1p(-tb / xb) + tb
        for k, b2k in enumerate(_BERN, start=1):
            acc = acc + (b2k / (2 * k * (2 * k - 1))) * (y ** (1 - 2 * k) - xb ** (1 - 2 * k))
        out[big] = acc
    sm = ~big
    if np.any(sm):
        out[sm] = sps.gammaln(x[sm] - tau[sm]) - sps.gammaln(x[sm])
    return out


def v_regge(x: np.ndarray, tau: np.ndarray) -> np.ndarray:
    """V_Regge(x, -tau) = e^{i pi tau} Gamma(1+tau)/Gamma(1-tau) Gamma(x-tau)Gamma(x+1-tau)/(Gamma(x)Gamma(x+1))."""
    x = np.asarray(x, dtype=float)
    tau = np.asarray(tau, dtype=float)
    lg = log_gamma_shift(x, tau) + log_gamma_shift(x + 1.0, tau)
    mag = sps.rgamma(1.0 - tau) * np.exp(sps.gammaln(1.0 + tau) + lg)
    return mag * np.exp(1j * math.pi * tau)


def v_smear_regge(alpha: float, qq: np.ndarray, n_u: int = 96) -> np.ndarray:
    """int w(u) V_Regge(alpha/u, qq/u) du with qq = q^2 / m^2."""
    u, w = smear_rule(n_u)
    qq = np.asarray(qq, dtype=float)
    vals = v_regge((alpha / u)[:, None], qq[None, :] / u[:, None])
    return w @ vals


# ------------------------------------------------------------------------------------------------ exact smeared VS
def _contour(n_phi: int, h: float) -> tuple[np.ndarray, np.ndarray]:
    phi, wphi = gl_interval(n_phi, 0.0, math.pi)
    u = 1.5 - 0.5 * np.cos(phi) - 1j * h * np.sin(phi)
    du = (0.5 * np.sin(phi) - 1j * h * np.cos(phi)) * wphi
    return u, du * smear_weight(u)


def vs_log(sp: np.ndarray, tp: np.ndarray, up: np.ndarray) -> np.ndarray:
    return (sps.loggamma(1.0 - sp) - sps.loggamma(1.0 + sp) + sps.loggamma(1.0 - tp) - sps.loggamma(1.0 + tp)
            + sps.loggamma(1.0 - up) - sps.loggamma(1.0 + up))


def vsmear_minus_one_exact(alpha: float, theta: np.ndarray, n_phi: int = 256, h: float = 0.25) -> np.ndarray:
    """int w(u) [V(alpha/u, -alpha theta/u, -alpha (1-theta)/u) - 1] du at s + i0 (lower-half-plane contour)."""
    theta = np.asarray(theta, dtype=float)
    u, wu = _contour(n_phi, h)
    sp = (alpha / u)[:, None]
    tp = -(alpha * theta)[None, :] / u[:, None]
    up = -(alpha * (1.0 - theta))[None, :] / u[:, None]
    lv = vs_log(np.broadcast_to(sp, tp.shape), tp, up)
    return wu @ np.expm1(lv)


def f_uv_dimless(alpha: float, theta: np.ndarray, n_phi: int = 256, h: float = 0.25) -> np.ndarray:
    """f_uv(alpha, theta) = int w [V - 1] du / (alpha t_a u_a), t_a = -alpha theta, u_a = -alpha (1 - theta)."""
    theta = np.asarray(theta, dtype=float)
    return vsmear_minus_one_exact(alpha, theta, n_phi, h) / (alpha ** 3 * theta * (1.0 - theta))


# ------------------------------------------------------------------------------------------------ Stieltjes contact
_SER = [math.gamma(k + 2) * math.gamma(1.5) / math.gamma(k + 3.5) for k in range(40)]


def s_uv(w: np.ndarray, m2: float) -> np.ndarray:
    """S_UV(w; m2) = int_0^1 y sqrt(1-y) / (m2 - (w + i0) y) dy, cancellation-free closed form."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    rho = w / m2
    out = np.zeros(w.shape, dtype=complex)
    small = np.abs(rho) < 1e-2
    if np.any(small):
        r = rho[small]
        acc = np.zeros_like(r)
        for k in range(len(_SER) - 1, -1, -1):
            acc = acc * r + _SER[k]
        out[small] = acc / m2
    rest = ~small
    if np.any(rest):
        out[rest] = s_uv_plus_2_over_3w(w[rest], m2) - 2.0 / (3.0 * w[rest])
    return out


def s_uv_plus_2_over_3w(w: np.ndarray, m2: float) -> np.ndarray:
    """S_UV(w) + 2/(3 w) = (2 / (m2 rho)) [1/rho - beta (1 + beta) F(beta)], beta = (1 - rho)/rho, rho = w/m2."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    rho = w / m2
    beta = (1.0 - rho) / rho
    bb = (1.0 - rho) / (rho * rho)  # = beta (1 + beta), formed without the 1 + beta cancellation
    fval = np.zeros(w.shape, dtype=complex)
    # 0 < rho < 1: beta > 0
    m1 = (rho > 0) & (rho < 1)
    if np.any(m1):
        sb = np.sqrt(beta[m1])
        fval[m1] = np.arctan(1.0 / sb) / sb
    # rho > 1: beta in (-1, 0), principal value plus the i0 pole
    m2_ = rho > 1
    if np.any(m2_):
        x0 = np.sqrt(-beta[m2_])  # = v = sqrt(1 - m2/w)
        one_minus_x0 = (1.0 / rho[m2_]) / (1.0 + x0)
        fval[m2_] = np.log(one_minus_x0 / (1.0 + x0)) / (2.0 * x0)
    # rho < 0: beta < -1; artanh(1/c) = log(1 + c) + log(-rho)/2 exactly, since c^2 - 1 = -1/rho
    m3 = rho < 0
    if np.any(m3):
        c = np.sqrt(-beta[m3])
        fval[m3] = -(np.log1p(c) + 0.5 * np.log(-rho[m3])) / c
    out = (2.0 / (m2 * rho)) * (1.0 / rho - bb * fval)
    if np.any(m2_):
        x0 = np.sqrt(-beta[m2_])
        out[m2_] = out[m2_] + 1j * math.pi * m2 * x0 / (w[m2_] ** 2)
    return out


def ds_uv_pair_sum(s: float, t: np.ndarray, u: np.ndarray, m2: float) -> np.ndarray:
    ss = s_uv(np.array([s]), m2)[0]
    st = s_uv(t, m2)
    su = s_uv(u, m2)
    return ss * st + ss * su + st * su


def hankel_s_uv(b: float, m_uv: float, n: int = 128) -> float:
    """int_0^1 sqrt(1-y) K_0(m b / sqrt(y)) dy via y = (1 - cos phi)/2 composite Gauss-Legendre."""
    phi, wphi = gl_interval(n, 0.0, math.pi)
    y = 0.5 * (1.0 - np.cos(phi))
    jac = 0.5 * np.sin(phi)
    arg = m_uv * b / np.sqrt(y)
    k0 = np.where(arg > 700.0, 0.0, sps.k0(np.minimum(arg, 700.0)))
    return float(np.dot(wphi, jac * np.sqrt(1.0 - y) * k0))


def delta_contact(b: float, s: float, m_uv: float, c: float) -> complex:
    m2 = m_uv * m_uv
    pair = complex(s_uv_plus_2_over_3w(np.array([s]), m2)[0] + s_uv_plus_2_over_3w(np.array([-s]), m2)[0])
    return (c * m2 * s / (8.0 * math.pi)) * pair * hankel_s_uv(b, m_uv)


# ------------------------------------------------------------------------------------------------ Wigner d
def wigner_d_std(two_j: int, two_mp: int, two_m: int, z: np.ndarray) -> np.ndarray:
    """Standard d^j_{m' m}(beta), cos(beta) = z (Wikipedia / Sakurai sign convention), via Jacobi polynomials."""
    z = np.asarray(z, dtype=float)
    if two_j < abs(two_mp) or two_j < abs(two_m):
        return np.zeros_like(z)
    sign = 1.0
    mp_, m_ = two_mp, two_m
    # reduce to m >= |m'| with d_{m'm} = (-1)^{m-m'} d_{m m'} and d_{m'm} = (-1)^{m-m'} d_{-m', -m}
    if abs(mp_) > abs(m_):
        sign *= (-1.0) ** (((m_ - mp_) // 2) % 2)
        mp_, m_ = m_, mp_
    if m_ < 0:
        sign *= (-1.0) ** (((m_ - mp_) // 2) % 2)
        mp_, m_ = -mp_, -m_
    k = (two_j - m_) // 2
    a = (m_ - mp_) // 2
    bb = (m_ + mp_) // 2
    jpm, jmm = (two_j + m_) // 2, (two_j - m_) // 2
    jpmp, jmmp = (two_j + mp_) // 2, (two_j - mp_) // 2
    logc = 0.5 * (math.lgamma(jpm + 1) + math.lgamma(jmm + 1) - math.lgamma(jpmp + 1) - math.lgamma(jmmp + 1))
    sh = np.sqrt(np.maximum(0.5 * (1.0 - z), 0.0))
    ch = np.sqrt(np.maximum(0.5 * (1.0 + z), 0.0))
    return sign * math.exp(logc) * sh ** a * ch ** bb * sps.eval_jacobi(k, a, bb, z)


def wigner_d_w46conv(two_j: int, two_m1: int, two_m2: int, z: np.ndarray) -> np.ndarray:
    """The W45/W46 projection function for m1 >= m2 >= 0 equals the standard d^J_{m2 m1}."""
    return wigner_d_std(two_j, two_m2, two_m1, z)


@lru_cache(maxsize=8)
def pw_tables(n_z: int) -> dict[str, Any]:
    z, wz = gauss_legendre(n_z)
    j_even = list(range(0, 58, 2))
    j_int = list(range(1, 58))
    twoj_half = list(range(1, 117, 2))
    d = {
        "P_even": np.array([sps.eval_legendre(j, z) for j in j_even]),
        "d44": np.array([wigner_d_w46conv(2 * j, 8, 8, z) for j in j_int]),
        "d22": np.array([wigner_d_w46conv(2 * j, 4, 4, z) for j in j_int]),
        "d11": np.array([wigner_d_w46conv(2 * j, 2, 2, z) for j in j_int]),
        "d33": np.array([wigner_d_w46conv(2 * j, 6, 6, z) for j in j_int]),
        "d42": np.array([wigner_d_w46conv(2 * j, 8, 4, z) for j in j_int]),
        "d41": np.array([wigner_d_w46conv(2 * j, 8, 2, z) for j in j_int]),
        "d21": np.array([wigner_d_w46conv(2 * j, 4, 2, z) for j in j_int]),
        "h33": np.array([wigner_d_w46conv(tj, 3, 3, z) for tj in twoj_half]),
        "h55": np.array([wigner_d_w46conv(tj, 5, 5, z) for tj in twoj_half]),
        "h11": np.array([wigner_d_w46conv(tj, 1, 1, z) for tj in twoj_half]),
    }
    return {"z": z, "w": wz, "j_even": np.array(j_even, float), "j_int": np.array(j_int, float),
            "j_half": np.array([t * 0.5 for t in twoj_half]), "d": d}


_PW_MAP = {
    "hh_pp": ("P_even", N_IDENT, "j_even"), "gg_pp": ("P_even", N_IDENT, "j_even"),
    "psipsi_pp": ("P_even", N_IDENT, "j_even"),
    "hh_pm": ("d44", N_DIST, "j_int"), "gg_pm": ("d22", N_DIST, "j_int"), "psipsi_pm": ("d11", N_DIST, "j_int"),
    "hg_pp": ("d11", N_DIST, "j_int"), "hg_pm": ("d33", N_DIST, "j_int"),
    "hpsi_32": ("h33", N_DIST, "j_half"), "hpsi_52": ("h55", N_DIST, "j_half"),
    "gpsi_12": ("h11", N_DIST, "j_half"), "gpsi_32": ("h33", N_DIST, "j_half"),
    "hh_to_gg_pm": ("d42", N_DIST, "j_int"), "hh_to_psi_pm": ("d41", N_DIST, "j_int"),
    "gg_to_psi_pm": ("d21", N_DIST, "j_int"),
}


_PW_CACHE: dict[tuple, dict[str, Any]] = {}


def spherical_pw(alpha: float, m2: float, variant: Variant, n_z: int = 512, n_phi: int = 256) -> dict[str, Any]:
    key = (round(alpha, 12), round(m2, 16), variant.name, n_z, n_phi)
    if key in _PW_CACHE:
        return _PW_CACHE[key]
    tab = pw_tables(n_z)
    z, wz = tab["z"], tab["w"]
    s = alpha * m2
    theta = 0.5 * (1.0 - z)
    t = -s * theta
    u = -s * (1.0 - theta)
    f_uv = f_uv_dimless(alpha, theta, n_phi) / m2 ** 3
    ds = ds_uv_pair_sum(s, t, u, m2)
    f_eh = C_EH * m2 * ds
    f_4p = C_4PSI * m2 * ds
    out: dict[str, Any] = {k: tab[k] for k in ("j_even", "j_int", "j_half")}
    for ch, (dkey, norm, _) in _PW_MAP.items():
        amp = variant.uv_amp(ch, s, t, u, f_uv, f_eh, f_4p)
        out[ch] = (0.5 * norm) * (tab["d"][dkey] @ (wz * amp))
    if len(_PW_CACHE) > 256:
        _PW_CACHE.clear()
    _PW_CACHE[key] = out
    return out


def interp_pw(jg: np.ndarray, vals: np.ndarray, j_eff: float) -> complex:
    if j_eff <= jg[0]:
        return complex(vals[0])
    if j_eff >= jg[-1]:
        return 0j
    i = max(0, min(int(np.searchsorted(jg, j_eff)) - 1, len(jg) - 2))
    lam = (j_eff - jg[i]) / (jg[i + 1] - jg[i])
    return complex((1.0 - lam) * vals[i] + lam * vals[i + 1])


# ------------------------------------------------------------------------------------------------ q quadrature
def q_rule(q_max: float, b: float, n_node: int = 24, phase: float = 1.5, min_panels: int = 24) -> tuple[np.ndarray, np.ndarray]:
    n_pan = max(min_panels, int(math.ceil(b * q_max / phase)))
    edges = np.linspace(0.0, q_max, n_pan + 1)
    x, w = gauss_legendre(n_node)
    a, c = edges[:-1, None], edges[1:, None]
    q = (0.5 * (a + c) + 0.5 * (c - a) * x[None, :]).ravel()
    wq = (0.5 * (c - a) * w[None, :]).ravel()
    return q, wq


# ------------------------------------------------------------------------------------------------ evaluator
class Numerics:
    def __init__(self, n_u: int = 96, n_node: int = 24, phase: float = 1.5, min_panels: int = 24,
                 n_z: int = 512, n_phi: int = 256, n_hankel: int = 128):
        self.n_u, self.n_node, self.phase, self.min_panels = n_u, n_node, phase, min_panels
        self.n_z, self.n_phi, self.n_hankel = n_z, n_phi, n_hankel

    def doubled(self) -> "Numerics":
        return Numerics(2 * self.n_u, self.n_node, 0.5 * self.phase, 2 * self.min_panels, 2 * self.n_z,
                        2 * self.n_phi, 2 * self.n_hankel)


BASE = Numerics()


def mode_of(alpha: float, b: float, m2: float) -> str:
    if alpha < 1.0:
        return "subthreshold"
    if alpha < ALPHA_SPH:
        return "spherical"
    if b > 9.0 * b_i_max_def(alpha, m2):
        return "tail"
    return "regge"


def evaluate(sqs: float, b: float, m_uv: float, variant: Variant, num: Numerics = BASE, *,
             force_mode: str | None = None, include_3pm: bool = True) -> dict[str, Any]:
    """Twelve diagonal phases and the 3x3 block (h+h-, g+g-, psibar+psi-) at (sqrt(s), b, m_uv)."""
    s = sqs * sqs
    m2 = m_uv * m_uv
    mu = EPS_IR * m_uv
    alpha = s / m2
    gs = G * s
    d1 = gs * float(sps.k0(mu * b))
    d3 = 2.0 * G ** 3 * s * s / (b * b) if include_3pm else 0.0
    if force_mode is not None:
        mode = force_mode
    elif alpha < 1.0:
        mode = "subthreshold"
    elif alpha < ALPHA_SPH:
        mode = "spherical"
    else:
        mode = "regge"
    # W46 definition: outside the two low-energy regimes the large-b tail applies whenever b > 9 b_I_max,
    # also under a forced Regge mode; only the exact pole-sum overlap mode is exempt.
    if mode == "regge" and b > 9.0 * b_i_max_def(alpha, m2):
        mode = "tail"
    diag: dict[str, complex] = {}

    if mode == "subthreshold":
        q, wq = q_rule(math.sqrt(0.5 * s), b, num.n_node, num.phase, num.min_panels)
        q2 = q * q
        xi = q2 / s
        v_re = 1.0 + np.real(vsmear_minus_one_exact(alpha, xi, num.n_phi))
        ds = np.real(ds_uv_pair_sum(s, -q2, -s + q2, m2))
        j0 = sps.j0(b * q)
        for ch, (_p, is_id) in W46_SPECS.items():
            ig = (variant.kernel(ch, xi) * v_re - 1.0) / q2
            if ch.startswith("gg_"):
                ig = ig + (1.0 if is_id else (1.0 - xi) ** 2) * C_EH * m2 * ds
            elif ch.startswith("psipsi_"):
                ig = ig + (1.0 if is_id else (1.0 - xi) ** 2) * C_4PSI * m2 * ds
            diag[ch] = complex(d1 + gs * float(np.dot(wq, q * j0 * ig)) + d3, 0.0)
        qp, xp, sg = variant.d21_spec(sqs)
        d21 = sg * float(np.dot(wq, q ** qp * sps.j1(b * q) * (1.0 - xi) ** xp * v_re))
        d42 = G * float(np.dot(wq, q * sps.jv(2, b * q) * (1.0 - xi) ** 2 * v_re))
        d41 = (G / sqs) * float(np.dot(wq, q2 * sps.jv(3, b * q) * (1.0 - xi) ** 1.5 * v_re))
        off = (complex(d42), complex(d41), complex(d21))
    elif mode == "spherical":
        pw = spherical_pw(alpha, m2, variant, num.n_z, num.n_phi)
        j_eff = max(0.5 * b * sqs - 0.5, 0.0)
        for ch, (_p, is_id) in W46_SPECS.items():
            jg = pw["j_even"] if is_id else (pw["j_half"] if ch in ("hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32")
                                             else pw["j_int"])
            diag[ch] = complex(d1 + d3, 0.0) + interp_pw(jg, pw[ch], j_eff)
        bb = max(b, 1.0 / m_uv)
        t21 = 0.0 if variant.fix_ggpsi else G * sqs / bb
        t42 = 2.0 * G / bb ** 2
        t41 = 8.0 * G / (sqs * bb ** 3)
        off = (interp_pw(pw["j_int"], pw["hh_to_gg_pm"], j_eff) + t42,
               interp_pw(pw["j_int"], pw["hh_to_psi_pm"], j_eff) + t41,
               interp_pw(pw["j_int"], pw["gg_to_psi_pm"], j_eff) + t21)
    elif mode == "tail":
        d_eh = delta_contact(b, s, m_uv, C_EH)
        d_4p = delta_contact(b, s, m_uv, C_4PSI)
        for ch in CHANNELS:
            dc = d_eh if ch.startswith("gg_") else (d_4p if ch.startswith("psipsi_") else 0j)
            diag[ch] = complex(d1 + d3, 0.0) + dc
        t21 = 0.0 if variant.fix_ggpsi else G * sqs / b
        off = (complex(2.0 * G / b ** 2), complex(8.0 * G / (sqs * b ** 3)), complex(t21))
    elif mode in ("regge", "exact_pole_sum"):
        dg = delta_gauss(b, s, m2, mu, num.n_u)
        q_cut = min(math.sqrt(0.5 * s), math.sqrt(42.0 / max(a_r_min_def(alpha, m2), 1e-300)))
        q, wq = q_rule(q_cut, b, num.n_node, num.phase, num.min_panels)
        q2 = q * q
        xi = q2 / s
        if mode == "exact_pole_sum":
            v = 1.0 + vsmear_minus_one_exact(alpha, xi, num.n_phi)
        else:
            v = v_smear_regge(alpha, q2 / m2, num.n_u)
        u, w = smear_rule(num.n_u)
        a_r = a_r_of(alpha, m2, u)
        ex = np.exp(-np.outer(a_r, q2))
        vref = w @ ex + 1j * ((w * a_i_of(m2, u)) @ (ex * q2[None, :]))
        j0 = sps.j0(b * q)
        d_eh = delta_contact(b, s, m_uv, C_EH)
        d_4p = delta_contact(b, s, m_uv, C_4PSI)
        for ch in CHANNELS:
            ig = (variant.kernel(ch, xi) * v - vref) / q2
            rem = gs * complex(np.dot(wq, q * j0 * ig))
            dc = d_eh if ch.startswith("gg_") else (d_4p if ch.startswith("psipsi_") else 0j)
            diag[ch] = dg + rem + dc + d3
        qp, xp, sg = variant.d21_spec(sqs)
        d21 = sg * complex(np.dot(wq, q ** qp * sps.j1(b * q) * (1.0 - xi) ** xp * v))
        d42 = G * complex(np.dot(wq, q * sps.jv(2, b * q) * (1.0 - xi) ** 2 * v))
        d41 = (G / sqs) * complex(np.dot(wq, q2 * sps.jv(3, b * q) * (1.0 - xi) ** 1.5 * v))
        off = (d42, d41, d21)
    else:
        raise ValueError(mode)

    mat = np.array([[diag["hh_pm"], off[0], off[1]],
                    [off[0], diag["gg_pm"], off[2]],
                    [off[1], off[2], diag["psipsi_pm"]]], dtype=complex)
    return {"alpha": alpha, "mode": mode, "delta_1pm": d1, "delta_3pm": d3, "channels": diag, "matrix_3x3": mat}


def s_metrics(mat: np.ndarray) -> dict[str, float]:
    hr = 0.5 * (mat.real + mat.real.T)
    hi = 0.5 * (mat.imag + mat.imag.T)
    s_eik = sla.expm(2j * (hr + 1j * hi))
    sds = s_eik.conj().T @ s_eik
    sds = 0.5 * (sds + sds.conj().T)
    born = np.eye(mat.shape[0]) + 2j * (hr + 1j * hi)
    bds = born.conj().T @ born
    bds = 0.5 * (bds + bds.conj().T)
    return {"min_im_eig": float(np.linalg.eigvalsh(hi)[0]), "max_sds": float(np.linalg.eigvalsh(sds)[-1]),
            "max_born": float(np.linalg.eigvalsh(bds)[-1])}


def point_metrics(sqs: float, b: float, m_uv: float, variant: Variant, num: Numerics = BASE,
                  step_rule: str = "w46") -> dict[str, Any]:
    """W46 per-point metrics: max S^dagger S, min Im eigenvalue, min delay, max Born, over 12 channels + 3x3."""
    ev = evaluate(sqs, b, m_uv, variant, num)
    eps = 1e-4 * sqs
    fm = ev["mode"] if ev["mode"] != "tail" else None
    ep = evaluate(sqs + eps, b, m_uv, variant, num, force_mode=fm)
    em = evaluate(sqs - eps, b, m_uv, variant, num, force_mode=fm)
    m3 = s_metrics(ev["matrix_3x3"])
    d3 = (ep["matrix_3x3"].real - em["matrix_3x3"].real) / (2.0 * eps)
    d3 = 0.5 * (d3 + d3.T)
    out = {"mode": ev["mode"], "max_sds": m3["max_sds"], "min_im": m3["min_im_eig"],
           "min_delay": float(np.linalg.eigvalsh(d3)[0]), "max_born": m3["max_born"],
           "min_im_3x3": m3["min_im_eig"], "min_delay_3x3": float(np.linalg.eigvalsh(d3)[0]),
           "channels": {}}
    for ch in CHANNELS:
        dc = ev["channels"][ch]
        dl = (ep["channels"][ch].real - em["channels"][ch].real) / (2.0 * eps)
        out["channels"][ch] = {"re": dc.real, "im": dc.imag, "delay": dl}
        out["max_sds"] = max(out["max_sds"], math.exp(-4.0 * dc.imag))
        out["min_im"] = min(out["min_im"], dc.imag)
        out["min_delay"] = min(out["min_delay"], dl)
        out["max_born"] = max(out["max_born"], abs(1.0 + 2.0j * dc) ** 2)
    out["matrix_3x3"] = ev["matrix_3x3"]
    return out


def r_s(sqs: float) -> float:
    return 2.0 * G * sqs
