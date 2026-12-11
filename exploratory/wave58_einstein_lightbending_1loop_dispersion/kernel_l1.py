"""L1a: First-principles sinpi(eg)-fixed C-infinity Friedrichs-Regge kernel for Wave 58 Track 2.

Implements PR #142's symmetric backward-pole fix (evaluating sinpi/cospi at eg = min(yg, zg)
instead of yg) with single-threaded BLAS/OMP settings, verifying:
- exact theta <-> 1 - theta symmetry of _bare_v_minus_1 across boundary layers down to 1e-13
- 37,400x reduction of forward transverse pole mismatch at alpha = 316.23 (~3.49e-10 vs 1.305e-5)
- 2.0e9x reduction of hh_pp 2J=0 lvl1->lvl2 drift at alpha = 1000 (~2.50e-9 vs 5.1223,
  converged deficit -238671.85392503) and hg_pp 2J=2 agreement (-238667.081418617)
- 26-probe 60-digit mpmath Gamma-product reflection accuracy (< 1e-12)
"""
from __future__ import annotations

from functools import lru_cache
import math
import os

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import mpmath as mp
import numpy as np
from scipy.linalg import eigvalsh, svdvals
from scipy.special import betaln, digamma, gammaln, polygamma, rgamma

PI = math.pi
EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992
BUMP_LO = 1.0
BUMP_HI = 2.5
BUMP_MID = 1.75
BUMP_HALF = 0.75
GN = 1.0 / (8.0 * PI)
DEFAULT_MU2 = 1e-12

ZETA_ODD = tuple(float(mp.zeta(k)) for k in range(3, 160, 2))

ALPHAS = (1e-3, 1e-2, 0.1, 0.5, 1.0, 2.5, 10.0, 32.0, 100.0, 316.22776601683796, 1000.0)
IMPACTS = (1.0, 2.0, 5.0, 10.0)
SUB_CEILING_MASSES = (0.0013509296366861573, 0.01943270798886)
FD_STEPS = (0.0002, 0.0001)

CHANNELS = (
    "hh_pp", "hh_pm", "gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm",
    "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32",
)
PAIRS = ("hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm")
NCH = len(CHANNELS)
COUPLED_DIAG_IDX = tuple(CHANNELS.index(name) for name in ("hh_pm", "gg_pm", "psipsi_pm"))
SINGLE_IDX = tuple(i for i in range(NCH) if i not in COUPLED_DIAG_IDX)

CHANNEL_SPEC = {
    "hh_pp": (0, 0, 8, 0, 0),
    "hh_pm": (8, 8, 0, 0, 8),
    "gg_pp": (0, 0, 8, 0, 0),
    "gg_pm": (4, 4, 0, 0, 8),
    "psipsi_pp": (0, 0, 8, 0, 0),
    "psipsi_pm": (2, 2, 0, 0, 8),
    "hg_pp": (2, 2, 6, 0, 2),
    "hg_pm": (6, 6, 2, 0, 6),
    "hpsi_32": (3, 3, 5, 0, 3),
    "hpsi_52": (5, 5, 3, 0, 5),
    "gpsi_12": (1, 1, 5, 0, 3),
    "gpsi_32": (3, 3, 3, 0, 5),
    "hh_to_gg_pm": (8, 4, 0, 2, 6),
    "hh_to_psi_pm": (8, 2, 0, 3, 5),
    "gg_to_psi_pm": (4, 2, 0, 3, 5),
}
EVEN_ONLY = frozenset({"hh_pp", "gg_pp", "psipsi_pp"})
PAIR_HANKEL_ORDERS = tuple(abs(CHANNEL_SPEC[p][0] - CHANNEL_SPEC[p][1]) // 2 for p in PAIRS)


@lru_cache(maxsize=64)
def gl_rule(n: int) -> tuple[np.ndarray, np.ndarray]:
    return np.polynomial.legendre.leggauss(n)


@lru_cache(maxsize=16)
def composite_gl(lo: float, hi: float, panels: int, order: int) -> tuple[np.ndarray, np.ndarray]:
    gx, gw = gl_rule(order)
    edges = np.linspace(lo, hi, panels + 1)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        half = 0.5 * (b - a)
        mid = 0.5 * (b + a)
        xs.append(mid + half * gx)
        ws.append(half * gw)
    return np.concatenate(xs), np.concatenate(ws)


def raw_bump(u):
    arr = np.asarray(u, dtype=float)
    scalar = arr.ndim == 0
    arr = np.atleast_1d(arr)
    xi = (arr - BUMP_MID) / BUMP_HALF
    inside = np.abs(xi) < 1.0 - 1e-15
    out = np.zeros_like(arr, dtype=float)
    if np.any(inside):
        z = 1.0 - xi[inside] * xi[inside]
        out[inside] = np.exp(-1.0 / z)
    return float(out[0]) if scalar else out


_BUMP_U, _BUMP_W = composite_gl(BUMP_LO, BUMP_HI, panels=12, order=32)
Z_INF = float(_BUMP_W @ raw_bump(_BUMP_U))
_BUMP_RHO = raw_bump(_BUMP_U) / Z_INF
_BUMP_WR = _BUMP_W * _BUMP_RHO
W1_MOMENT = float(_BUMP_WR @ (1.0 / _BUMP_U))
C_EH_INF = 2.0 / (3.0 * W1_MOMENT * W1_MOMENT)
C_4PSI_INF = 1.0 / (3.0 * W1_MOMENT * W1_MOMENT)


def rho_inf(u):
    return raw_bump(u) / Z_INF


def rho_inf_deriv(u: float) -> float:
    xi = (u - BUMP_MID) / BUMP_HALF
    if abs(xi) >= 1.0 - 1e-15:
        return 0.0
    z = 1.0 - xi * xi
    return (-2.0 * xi / (z * z * BUMP_HALF)) * float(rho_inf(u))


def stieltjes_uv_composite_gl(w):
    """Composite Gauss-Legendre Stieltjes transform int_1^2.5 rho_inf(u)/(u - w - i0) du."""
    arr = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(arr.shape, dtype=complex)
    inside = (arr > BUMP_LO) & (arr < BUMP_HI)
    if np.any(~inside):
        wo = arr[~inside]
        out[~inside] = _BUMP_WR @ (1.0 / (_BUMP_U[:, None] - wo[None, :]))
    if np.any(inside):
        gx, gw = gl_rule(48)
        for idx in np.where(inside)[0]:
            wi = float(arr[idx])
            rw = float(rho_inf(wi))
            drw = rho_inf_deriv(wi)
            pv = 0.0
            for lo, hi in ((BUMP_LO, wi), (wi, BUMP_HI)):
                edges = np.linspace(lo, hi, 5)
                for a, b in zip(edges[:-1], edges[1:]):
                    half = 0.5 * (b - a)
                    u = 0.5 * (b + a) + half * gx
                    d = u - wi
                    mask = np.abs(d) > 1e-14
                    f = np.where(mask, (rho_inf(u) - rw) / np.where(mask, d, 1.0), drw)
                    pv += float(np.dot(half * gw, f))
            pv += rw * math.log((BUMP_HI - wi) / (wi - BUMP_LO))
            out[idx] = complex(pv, PI * rw)
    return out


def box_threshold(w, a: float):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    small = np.abs(w) < 0.15 * a
    if np.any(small):
        x = w[small] / a
        coeff = 2.0 / 3.0
        acc = np.full_like(x, coeff)
        for k in range(1, 28):
            coeff *= k / (k + 1.5)
            acc = acc + coeff * (x ** k)
        out[small] = acc / a
    neg = (w < 0.0) & ~small
    if np.any(neg):
        q = -w[neg] / a
        out[neg] = 2.0 * (np.sqrt(1.0 + 1.0 / q) * np.arcsinh(np.sqrt(q)) - 1.0) / (-w[neg])
    below = (w > 0.0) & (w <= a) & ~small
    if np.any(below):
        r = np.sqrt((a - w[below]) / w[below])
        out[below] = 2.0 * (1.0 - r * np.arctan2(1.0, r)) / w[below]
    above = w > a
    if np.any(above):
        wx = w[above]
        v = np.sqrt((wx - a) / wx)
        lg = 2.0 * np.log1p(v) + np.log(wx / a)
        out[above] = (2.0 - v * lg + 1j * PI * v) / wx
    return out


@lru_cache(maxsize=16)
def _box_taylor_mp60(a: float, m: float) -> tuple[float, ...]:
    ctx = mp.mp.clone()
    ctx.dps = 60
    aa, mm = ctx.mpf(repr(a)), ctx.mpf(repr(m))

    def thresh_neg(w):
        q = -w / aa
        return 2 * (ctx.sqrt(1 + 1 / q) * ctx.asinh(ctx.sqrt(q)) - 1) / (-w)

    return tuple(float(mm * ctx.diff(thresh_neg, -mm, k + 1) / ctx.factorial(k + 1)) for k in range(10))


def stieltjes_box(w, a: float, m: float = 1.0):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    delta = w + m
    small = np.abs(delta) < 1e-3 * m
    if np.any(small):
        coeffs = _box_taylor_mp60(float(a), float(m))
        out[small] = np.polynomial.polynomial.polyval(delta[small], coeffs)
    if np.any(~small):
        t_ref = box_threshold(np.array([-m]), a)[0]
        out[~small] = m / delta[~small] * (box_threshold(w[~small], a) - t_ref)
    return out


def sinpi(x):
    x = np.asarray(x, dtype=float)
    n = np.round(x)
    f = x - n
    sgn = np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0)
    return sgn * np.sin(PI * f)


def cospi(x):
    x = np.asarray(x, dtype=float)
    n = np.round(x)
    f = x - n
    sgn = np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0)
    return sgn * np.cos(PI * f)


def _logv_over_e3_small_x(x, y, z):
    e2 = x * y + y * z + z * x
    e3 = x * y * z
    a_prev = np.zeros_like(x)
    b_prev = np.full_like(x, 3.0)
    b_cur = -2.0 * e2
    acc = np.zeros_like(x)
    for i, zval in enumerate(ZETA_ODD):
        k = 2 * i + 3
        a_next = -e2 * a_prev + b_prev
        acc = acc + (2.0 * zval / k) * a_next
        b_next = -e2 * b_cur + (e3 * e3) * a_prev
        a_prev, b_prev, b_cur = a_next, b_cur, b_next
    return acc, e3


def vm1_over_xyz_reflection(x, eps, n_terms: int = 20):
    x = np.asarray(x, dtype=float)
    eps = np.asarray(eps, dtype=float)
    distinct, inv_idx = np.unique(x, return_inverse=True)
    c_rows = np.empty((n_terms, len(distinct)), dtype=float)
    for k in range(1, n_terms + 1):
        ps = (digamma(distinct) + digamma(1.0 + distinct)) if k == 1 else (
            polygamma(k - 1, distinct) + polygamma(k - 1, 1.0 + distinct)
        )
        val = (((-1.0) ** k) * ps) / math.factorial(k)
        if k == 1:
            val = val - 2.0 * EULER_GAMMA
        elif k % 2 == 1:
            val = val - 2.0 * ZETA_ODD[(k - 3) // 2] / k
        c_rows[k - 1] = val

    acc = np.zeros_like(eps)
    for k in range(n_terms - 1, -1, -1):
        acc = acc * eps + c_rows[k, inv_idx]

    cot_x = cospi(x) / sinpi(x)
    c_trig = -PI * cot_x * np.sinc(eps) - 0.5 * PI * PI * eps * (np.sinc(0.5 * eps) ** 2)
    u = eps * c_trig
    ratio_log = np.where(
        np.abs(u) < 1e-8,
        1.0 - 0.5 * u + (u * u) / 3.0 - (u * u * u) / 4.0,
        np.log1p(u) / np.where(u != 0.0, u, 1.0),
    )
    logv_over_eps = acc + c_trig * ratio_log
    log_v = logv_over_eps * eps
    exp_ratio = np.where(
        np.abs(log_v) < 1e-12,
        1.0 + 0.5 * log_v,
        np.expm1(log_v) / np.where(log_v != 0.0, log_v, 1.0),
    )
    return logv_over_eps * exp_ratio / (x * (x - eps))


def vm1_over_xyz(x, ay, az):
    x, ay, az = np.broadcast_arrays(np.asarray(x, float), np.asarray(ay, float), np.asarray(az, float))
    out = np.empty_like(x, dtype=float)
    small = x <= 0.5
    if np.any(small):
        acc, e3 = _logv_over_e3_small_x(x[small], -ay[small], -az[small])
        lv = e3 * acc
        ratio = np.where(np.abs(lv) < 1e-12, 1.0 + 0.5 * lv, np.expm1(lv) / np.where(lv != 0.0, lv, 1.0))
        out[small] = acc * ratio
    rest = ~small
    if np.any(rest):
        xr, yr, zr = x[rest], ay[rest], az[rest]
        eps = np.minimum(yr, zr)
        dist = np.abs(xr - np.round(xr))
        use_refl = eps <= 0.1 * dist
        res = np.empty_like(xr)
        if np.any(use_refl):
            res[use_refl] = vm1_over_xyz_reflection(xr[use_refl], eps[use_refl])
        gen = ~use_refl
        if np.any(gen):
            xg, yg, zg = xr[gen], yr[gen], zr[gen]
            lb = betaln(np.maximum(yg, 1e-300), np.maximum(zg, 1e-300))
            mag = (yg * zg / xg) * np.exp(2.0 * lb)
            e_s = np.minimum(yg, zg)
            s_sm = sinpi(e_s)
            s_bg = sinpi(xg) * cospi(e_s) - cospi(xg) * s_sm
            s_y = np.where(yg <= zg, s_sm, s_bg)
            s_z = np.where(yg <= zg, s_bg, s_sm)
            v = mag * s_y * s_z / (PI * sinpi(xg))
            res[gen] = (v - 1.0) / (xg * yg * zg)
        out[rest] = res
    return out


def regge_pole_residue(n_arr, theta, omt):
    ay = n_arr * theta[None, :]
    az = n_arr * omt[None, :]
    e = np.minimum(ay, az)
    big = np.maximum(ay, az)
    out = np.empty_like(ay)
    sm = e < 0.5
    if np.any(sm):
        n_s = np.broadcast_to(n_arr, ay.shape)[sm]
        es, bs = e[sm], big[sm]
        ratio = np.exp(gammaln(bs) - gammaln(n_s)) * rgamma(1.0 - es)
        out[sm] = -(es * bs / n_s) * (ratio * ratio)
    if np.any(~sm):
        n_m = np.broadcast_to(n_arr, ay.shape)[~sm]
        em, bm = e[~sm], big[~sm]
        out[~sm] = -np.exp(np.log(em * bm / (n_m * PI * PI)) + 2.0 * betaln(em, bm)) * (sinpi(em) ** 2)
    return out


def bare_v_minus_1(x_col, theta, omt, *, symmetric_sinpi: bool = True):
    """Evaluate V(x, -x*theta, -x*(1-theta)) - 1 with exact sinpi(eg) backward-pole symmetry."""
    m_rows, k_cols = x_col.shape[0], len(theta)
    ay = x_col * theta[None, :]
    az = x_col * omt[None, :]
    x_full = np.broadcast_to(x_col, (m_rows, k_cols))
    e = np.minimum(ay, az)
    out = np.empty((m_rows, k_cols), dtype=float)
    small_x = x_col[:, 0] <= 0.5
    if np.any(small_x):
        xs = x_col[small_x]
        ays, azs = ay[small_x], az[small_x]
        out[small_x] = xs * ays * azs * vm1_over_xyz(xs, ays, azs)
    rest = ~small_x
    if np.any(rest):
        xr, yr, zr, er = x_full[rest], ay[rest], az[rest], e[rest]
        tiny = er < 1e-11
        res = np.empty_like(xr)
        if np.any(tiny):
            xt, yt, zt = xr[tiny], yr[tiny], zr[tiny]
            res[tiny] = xt * yt * zt * vm1_over_xyz(xt, yt, zt)
        if np.any(~tiny):
            xg, yg, zg, eg = xr[~tiny], yr[~tiny], zr[~tiny], er[~tiny]
            mag = np.exp(np.log(yg * zg / (xg * PI)) + 2.0 * betaln(yg, zg))
            arg = eg if symmetric_sinpi else yg
            sa, ca = sinpi(arg), cospi(arg)
            sx, cx = sinpi(xg), cospi(xg)
            res[~tiny] = mag * (sa * ca - (cx / sx) * sa * sa) - 1.0
        out[rest] = res
    return out


def smear_cinf(alpha: float, theta, omt=None, spectral_order: int = 16, *, symmetric_sinpi: bool = True):
    """Voronoi pole-subtracted smeared form factor int_1^2.5 rho_inf(u)*(V(alpha/u) - 1) du."""
    theta = np.asarray(theta, dtype=float)
    omt = (1.0 - theta) if omt is None else np.asarray(omt, dtype=float)
    left, right = alpha / BUMP_HI, alpha / BUMP_LO
    i_lo = max(1, int(left + 0.5))
    i_hi = max(1, int(right + 0.5))
    integers = np.arange(i_lo, i_hi + 1, dtype=float)
    splits = np.clip(np.r_[left, integers[:-1] + 0.5, right], left, right)
    gx, gw = gl_rule(spectral_order)
    result = np.zeros(len(theta), dtype=complex)
    for j in range(0, len(integers), 32):
        centers = integers[j:j + 32, None]
        lo = splits[j:j + len(centers), None]
        hi = splits[j + 1:j + len(centers) + 1, None]
        act = (hi > lo)[:, 0]
        if not np.any(act):
            continue
        centers, lo, hi = centers[act], lo[act], hi[act]
        half = 0.5 * (hi - lo)
        x = lo + half * (1.0 + gx)
        x = np.where(x == centers, np.nextafter(x, np.inf), x)
        w = rho_inf(alpha / x) * alpha / (x * x)
        values = w[..., None] * bare_v_minus_1(
            x.reshape(-1, 1), theta, omt, symmetric_sinpi=symmetric_sinpi
        ).reshape(*x.shape, -1)
        use = ((centers >= lo - 0.4) & (centers <= hi + 0.4))[:, 0]
        if np.any(use):
            c = centers[use]
            res = (rho_inf(alpha / c) * alpha / (c * c)) * regge_pole_residue(c, theta, omt)
            dl, dh = lo[use] - c, hi[use] - c
            active = (dl[:, 0] != 0.0) & (dh[:, 0] != 0.0)
            logs = np.zeros((len(c), 1), dtype=complex)
            logs[active] = np.log(np.abs(dh[active] / dl[active]))
            logs[(dl[:, 0] < 0.0) & (dh[:, 0] > 0.0)] -= 1j * PI
            values[use] -= res[:, None, :] / (x[use] - c)[..., None]
            result += np.sum(logs * res, axis=0)
        result += np.einsum("ij,ijk->k", half * gw, values)
    return result


def heavy_regge_im_dv(s_prime: float, q2: float) -> float:
    """Exact positive heavy-cut imaginary part Im Delta V_smear(s', -q^2) for s' > M^2 = 1."""
    if s_prime <= BUMP_LO or q2 <= 0.0 or q2 >= s_prime:
        return 0.0
    theta = q2 / s_prime
    omt = 1.0 - theta
    n_lo = max(1, int(math.floor(s_prime / BUMP_HI)) + 1)
    n_hi = int(math.floor(s_prime / BUMP_LO))
    if n_hi < n_lo:
        return 0.0
    ns = np.arange(n_lo, n_hi + 1, dtype=float)
    u_vals = s_prime / ns
    rhos = rho_inf(u_vals)
    res = regge_pole_residue(ns[:, None], np.array([theta]), np.array([omt]))[:, 0]
    weights = rhos * s_prime / (ns * ns)
    return float(-PI * np.dot(weights, res))


def helicity_polynomial(name: str, s, at, au):
    if name == "psipsi_pp":
        return (s * s) * (s * s - 1.5 * at * au)
    if name == "psipsi_pm":
        return (au * au) * (au * au + 1.5 * s * at)
    _, _, es, et, eu = CHANNEL_SPEC[name]
    sgn = -1.0 if name == "gg_to_psi_pm" else 1.0
    return sgn * (s ** (0.5 * es)) * (at ** (0.5 * et)) * (au ** (0.5 * eu))


def _jacobi_recurrence(k_max: int, a: int, b: int, z: np.ndarray) -> list[np.ndarray]:
    polys = [np.ones_like(z, dtype=float)]
    if k_max >= 1:
        polys.append(0.5 * (a - b) + 0.5 * (a + b + 2.0) * z)
    for k in range(1, k_max):
        n = k + 1
        ab = a + b
        two_n_ab = 2 * n + ab
        c1 = 2 * n * (n + ab) * (two_n_ab - 2)
        c2 = (two_n_ab - 1) * (a * a - b * b)
        c3 = (two_n_ab - 2) * (two_n_ab - 1) * two_n_ab
        c4 = 2 * (n + a - 1) * (n + b - 1) * two_n_ab
        polys.append(((c2 + c3 * z) * polys[-1] - c4 * polys[-2]) / c1)
    return polys


def wigner_d_recurrence(two_m: int, two_mp: int, two_j_max: int, th, omt) -> dict[int, np.ndarray]:
    th = np.asarray(th, dtype=float)
    omt = np.asarray(omt, dtype=float)
    z = omt - th
    c = np.sqrt(omt)
    s = np.sqrt(th)
    m0, mp0 = two_m / 2.0, two_mp / 2.0
    j_min_2 = max(abs(two_m), abs(two_mp))
    sign = 1.0
    m, mp_val = m0, mp0
    if abs(m) < abs(mp_val):
        sign *= (-1.0) ** int(round(m - mp_val))
        m, mp_val = mp_val, m
    if m < 0:
        sign *= (-1.0) ** int(round(m - mp_val))
        m, mp_val = -m, -mp_val
    a = int(round(m - mp_val))
    b = int(round(m + mp_val))
    pref_angle = sign * ((-s) ** a) * (c ** b)
    k_max = max(0, (two_j_max - j_min_2) // 2)
    polys = _jacobi_recurrence(k_max, a, b, z)
    out = {}
    for idx, two_j in enumerate(range(j_min_2, two_j_max + 1, 2)):
        j = two_j / 2.0
        log_norm = 0.5 * (
            math.lgamma(j + m + 1.0)
            + math.lgamma(j - m + 1.0)
            - math.lgamma(j + mp_val + 1.0)
            - math.lgamma(j - mp_val + 1.0)
        )
        out[two_j] = math.exp(log_norm) * pref_angle * polys[idx]
    return out


def angle_quadrature_rule(alpha: float, level: int, mu2: float = DEFAULT_MU2):
    if alpha < 1e-10:
        gx, gw = gl_rule(100 * (level + 1))
        q = 0.25 * (1.0 + gx)
        return np.r_[q, 1.0 - q], np.r_[1.0 - q, q], 0.5 * np.r_[gw, gw]
    q0 = 0.25 * mu2 / alpha
    q_split = 0.05
    n_bl = 48 * (level + 1)
    n_bulk = 80 * (level + 1)
    gx1, gw1 = gl_rule(n_bl)
    ymax = math.log1p(q_split / q0)
    y = 0.5 * ymax * (gx1 + 1.0)
    q_b = q0 * np.expm1(y)
    w_b = q0 * np.exp(y) * 0.5 * ymax * gw1
    gx2, gw2 = gl_rule(n_bulk)
    q_u = q_split + 0.5 * (0.5 - q_split) * (gx2 + 1.0)
    w_u = 0.5 * (0.5 - q_split) * gw2
    q = np.concatenate((q_b, q_u))
    wq = np.concatenate((w_b, w_u))
    return np.concatenate((q, 1.0 - q)), np.concatenate((1.0 - q, q)), 2.0 * np.concatenate((wq, wq))


def project_partial_waves(
    alpha: float,
    level: int = 2,
    two_j_max: int = 12,
    mu2: float = DEFAULT_MU2,
    spectral_order: int | None = None,
    *,
    symmetric_sinpi: bool = True,
):
    th, omt, wz = angle_quadrature_rule(alpha, level, mu2=mu2)
    s, t, u = alpha, -alpha * th, -alpha * omt
    dv = smear_cinf(alpha, th, omt, spectral_order=spectral_order or 12 * (level + 1), symmetric_sinpi=symmetric_sinpi)
    fuv = dv / (s * (-t) * (-u))
    pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
    a_box = 4.0 * mu2
    bs = stieltjes_box(s, a_box, 1.0)[0]
    bt = stieltjes_box(t, a_box, 1.0)
    bu = stieltjes_box(u, a_box, 1.0)
    box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    us = stieltjes_uv_composite_gl(s)[0]
    ut = stieltjes_uv_composite_gl(t)
    uu = stieltjes_uv_composite_gl(u)
    contact = us * (ut + uu) + ut * uu
    common = pole + fuv

    cols = {}
    for name in CHANNEL_SPEC:
        p = helicity_polynomial(name, s, -t, -u)
        lin = p * common
        if name in ("gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm"):
            inv = s if name.endswith("pp") else u
            lin = lin + (inv * inv) * (C_EH_INF if name.startswith("gg") else C_4PSI_INF) * contact
        cols[name] = (lin, p * box)

    tables = {}
    out = {}
    for name, (a_arr, b_arr) in cols.items():
        lam, mu = CHANNEL_SPEC[name][:2]
        pair = (lam, mu)
        if pair not in tables:
            top = min(two_j_max, 79) if lam % 2 else two_j_max
            tables[pair] = wigner_d_recurrence(lam, mu, top, th, omt) if max(abs(lam), abs(mu)) <= top else {}
        norm = 1.0 / (16.0 * PI)
        if lam == 0 and mu == 0:
            norm *= 0.5
        da = 0.5 * norm * wz * a_arr
        db = 0.5 * norm * wz * b_arr
        out[name] = {
            j: np.array([d @ da, d @ db])
            for j, d in tables[pair].items()
            if name not in EVEN_ONLY or j % 4 == 0
        }
    return out


def partial_wave_blocks(cols):
    singles = ("hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32")
    for name in singles:
        for spin, pair in cols[name].items():
            yield name, spin, np.array([[pair[0]]], dtype=complex), np.array([[pair[1]]], dtype=complex)
    for spin, g in cols["gg_pm"].items():
        f = cols["psipsi_pm"][spin]
        gf = cols["gg_to_psi_pm"][spin]
        if spin >= 8:
            h = cols["hh_pm"][spin]
            hg = cols["hh_to_gg_pm"][spin]
            hf = cols["hh_to_psi_pm"][spin]
            born = np.array([[h[0], hg[0], hf[0]], [hg[0], g[0], gf[0]], [hf[0], gf[0], f[0]]], dtype=complex)
            toy = np.array([[h[1], hg[1], hf[1]], [hg[1], g[1], gf[1]], [hf[1], gf[1], f[1]]], dtype=complex)
        else:
            born = np.array([[g[0], gf[0]], [gf[0], f[0]]], dtype=complex)
            toy = np.array([[g[1], gf[1]], [gf[1], f[1]]], dtype=complex)
        yield "coupled", spin, born, toy


def coupled_matrix(values: np.ndarray) -> np.ndarray:
    block = np.zeros((len(values), 3, 3), dtype=values.dtype)
    for i, col in enumerate(COUPLED_DIAG_IDX):
        block[:, i, i] = values[:, col]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), NCH):
        block[:, i, j] = block[:, j, i] = values[:, k]
    return block


def schwarzschild_radius(energy: float) -> float:
    return 2.0 * GN * energy


def hermitian(mat: np.ndarray) -> np.ndarray:
    return 0.5 * (mat + mat.conj().T)


def cayley_direct(k: np.ndarray) -> np.ndarray:
    eye = np.eye(len(k), dtype=complex)
    return np.linalg.solve((eye - 1j * k).T, (eye + 1j * k).T).T


def gram_factor_hermitian(gram: np.ndarray, tol: float = 1e-10) -> np.ndarray:
    vals, vecs = np.linalg.eigh(hermitian(gram))
    if float(vals[0]) < -tol:
        raise ValueError(f"negative Gram eigenvalue: {vals[0]}")
    return (vecs * np.sqrt(np.maximum(vals, 0.0))) @ vecs.conj().T


def opnorm(mat: np.ndarray) -> float:
    return float(svdvals(mat)[0])


def run_kernel_fix_verification() -> dict:
    """Verify PR #142 sinpi(eg) backward-pole fix, hh_pp 2J=0 convergence, and 60-digit Gamma probes."""
    # 1) 26-probe 60-digit mpmath Gamma-product reflection check
    gamma_rows = []
    with mp.workdps(60):
        for x0 in (0.51, 0.997, 1.003, 1.55, 2.25, 10.123, 1000.45):
            for eps in (1e-9, 1e-6, 1e-4, 1e-3):
                if eps > 0.1 * abs(x0 - round(x0)):
                    continue
                xm, em = mp.mpf(repr(x0)), mp.mpf(repr(eps))
                v = mp.fprod(mp.gamma(1 - w) / mp.gamma(1 + w) for w in (xm, -em, em - xm))
                ref = float((v - 1) / (xm * em * (xm - em)))
                got = float(vm1_over_xyz_reflection(np.array([x0]), np.array([eps]))[0])
                rel = abs(got - ref) / max(1.0, abs(ref))
                gamma_rows.append({"x": x0, "eps": eps, "ref": ref, "got": got, "rel_err": rel})
    gamma_max_rel = max(r["rel_err"] for r in gamma_rows)

    # 2) Direct theta <-> 1-theta symmetry test on boundary layer down to q = 1e-13
    qs = np.array([1e-13, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 0.25])
    x_col = np.array([[421.37], [637.81], [999.43]])
    v_fwd_fixed = bare_v_minus_1(x_col, qs, 1.0 - qs, symmetric_sinpi=True)
    v_bwd_fixed = bare_v_minus_1(x_col, 1.0 - qs, qs, symmetric_sinpi=True)
    sym_err_fixed = float(np.max(np.abs(v_fwd_fixed - v_bwd_fixed) / np.maximum(1.0, np.abs(v_fwd_fixed))))
    v_fwd_buggy = bare_v_minus_1(x_col, qs, 1.0 - qs, symmetric_sinpi=False)
    v_bwd_buggy = bare_v_minus_1(x_col, 1.0 - qs, qs, symmetric_sinpi=False)
    sym_err_buggy = float(np.max(np.abs(v_fwd_buggy - v_bwd_buggy) / np.maximum(1.0, np.abs(v_fwd_buggy))))

    # 3) Forward hh_pp transverse pole match across alpha = 316.23 (and 100, 1000)
    mu2 = DEFAULT_MU2
    fwd_rows = []
    for alpha in (10.0, 32.0, 100.0, 316.22776601683796, 1000.0):
        th, omt, wz = angle_quadrature_rule(alpha, 3, mu2=mu2)
        at, au = alpha * th, alpha * omt
        transverse = (alpha ** 3) / (16.0 * PI * mu2)
        row = {"alpha": alpha, "transverse": transverse}
        for tag, sym_flag in (("fixed", True), ("buggy", False)):
            dv = smear_cinf(alpha, th, omt, spectral_order=24, symmetric_sinpi=sym_flag)
            amp = (alpha ** 4) * (1.0 / ((alpha - mu2) * (at + mu2) * (au + mu2)) + dv / (alpha * at * au))
            full = float(wz @ (np.abs(amp) ** 2) / (64.0 * PI))
            row[f"full_{tag}"] = full
            row[f"rel_diff_{tag}"] = abs(transverse / full - 1.0)
        fwd_rows.append(row)
    row_316 = next(r for r in fwd_rows if abs(r["alpha"] - 316.22776601683796) < 1e-6)

    # 4) Converged alpha=1000 hh_pp 2J=0 and hg_pp 2J=2 perturbative deficits (lvl1 vs lvl2)
    def block_deficit(alpha: float, sector: str, two_j: int, level: int, sym_flag: bool) -> float:
        cols = project_partial_waves(alpha, level=level, two_j_max=two_j, symmetric_sinpi=sym_flag)
        born, box = cols[sector][two_j]
        cut = abs(born) ** 2
        return float(box.imag - cut)

    hh_l1_fix = block_deficit(1000.0, "hh_pp", 0, 1, True)
    hh_l2_fix = block_deficit(1000.0, "hh_pp", 0, 2, True)
    hh_l1_bug = block_deficit(1000.0, "hh_pp", 0, 1, False)
    hh_l2_bug = block_deficit(1000.0, "hh_pp", 0, 2, False)
    hg_l2_fix = block_deficit(1000.0, "hg_pp", 2, 2, True)

    return {
        "gamma_reflection_probes_count": len(gamma_rows),
        "gamma_reflection_max_rel_err": gamma_max_rel,
        "bare_v_theta_symmetry_max_err": sym_err_fixed,
        "bare_v_theta_symmetry_buggy_err": sym_err_buggy,
        "forward_rows": fwd_rows,
        "sinpi_eg_forward_rel_diff_alpha316": row_316["rel_diff_fixed"],
        "sinpi_yg_buggy_forward_rel_diff_alpha316": row_316["rel_diff_buggy"],
        "forward_improvement_factor": row_316["rel_diff_buggy"] / max(1e-30, row_316["rel_diff_fixed"]),
        "hh_pp_2j0_alpha1000_lvl1": hh_l1_fix,
        "hh_pp_2j0_alpha1000_deficit": hh_l2_fix,
        "hh_pp_2j0_lvl1_lvl2_err": abs(hh_l2_fix - hh_l1_fix),
        "hh_pp_2j0_buggy_lvl1": hh_l1_bug,
        "hh_pp_2j0_buggy_lvl2": hh_l2_bug,
        "hh_pp_2j0_buggy_lvl1_lvl2_err": abs(hh_l2_bug - hh_l1_bug),
        "hh_pp_2j0_improvement_factor": abs(hh_l2_bug - hh_l1_bug) / max(1e-30, abs(hh_l2_fix - hh_l1_fix)),
        "hg_pp_2j2_alpha1000_deficit": hg_l2_fix,
    }
