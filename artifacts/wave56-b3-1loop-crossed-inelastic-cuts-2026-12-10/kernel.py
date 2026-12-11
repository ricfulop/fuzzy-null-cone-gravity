"""Independent implementation of the Wave 49 C-infinity smeared UV, box, eikonal, and partial-wave kernels.

Built directly from the mathematical equations without importing PR #108 calculation modules:
- Clenshaw-Curtis spectral quadrature for Z_inf, w_1, and the Hilbert/Stieltjes transform S_uv_inf
- Reflection-identity positive-argument polygamma evaluation for small-angle (V - 1)/(x y z)
- Direct mpmath Taylor derivative evaluation for S_box near w = -1
- Jacobi-polynomial Wigner d^J_{m,m'} evaluator instead of 3-term recurrence
"""
from functools import lru_cache
import math

import mpmath as mp
import numpy as np
from scipy.special import betaln, digamma, eval_jacobi, gammaln, polygamma, rgamma

PI = math.pi
EULER_GAMMA = 0.57721566490153286060651209008240243104215933593992
BUMP_LO = 1.0
BUMP_HI = 2.5
BUMP_MID = 1.75
BUMP_HALF = 0.75
GN = 1.0 / (8.0 * PI)
DEFAULT_MU2 = 1e-12
MP_GEV = 2.43536e18

ZETA_ODD = tuple(float(mp.zeta(k)) for k in range(3, 160, 2))

CHANNELS = (
    "hh_pp", "hh_pm", "gg_pp", "gg_pm", "psipsi_pp", "psipsi_pm",
    "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32",
)
PAIRS = ("hh_to_gg_pm", "hh_to_psi_pm", "gg_to_psi_pm")
COUPLED_DIAG_IDX = tuple(CHANNELS.index(name) for name in ("hh_pm", "gg_pm", "psipsi_pm"))
SINGLE_IDX = tuple(i for i in range(len(CHANNELS)) if i not in COUPLED_DIAG_IDX)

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
EVEN_ONLY = frozenset({"hh_pp", "gg_pp", "psipsi_pp", "scalar"})
PAIR_HANKEL_ORDERS = tuple(abs(CHANNEL_SPEC[p][0] - CHANNEL_SPEC[p][1]) // 2 for p in PAIRS)
ALL_MASSES = (0.0013509296366861573, 0.01943270798886, 0.1, 0.45, math.sqrt(0.4))
FD_STEPS = (0.0002, 0.0001)


@lru_cache(maxsize=32)
def clenshaw_curtis(n):
    """Exact Clenshaw-Curtis nodes and weights on [-1, 1] via discrete cosine weights (n even >= 2)."""
    if n < 2 or n % 2 != 0:
        raise ValueError("Clenshaw-Curtis order must be an even integer >= 2")
    theta = PI * np.arange(n + 1, dtype=float) / n
    x = np.cos(theta)
    w = np.zeros(n + 1, dtype=float)
    ii = np.arange(1, n, dtype=float)
    v = np.ones(n - 1, dtype=float)
    for k in range(1, n // 2):
        v -= 2.0 * np.cos(2.0 * k * theta[1:-1]) / (4.0 * k * k - 1.0)
    v -= np.cos(n * theta[1:-1]) / (n * n - 1.0)
    w[0] = w[-1] = 1.0 / (n * n - 1.0)
    w[1:-1] = 2.0 * v / n
    # Return ascending order
    return x[::-1].copy(), w[::-1].copy()


@lru_cache(maxsize=32)
def gauss_legendre(n):
    return np.polynomial.legendre.leggauss(n)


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


_CC_X, _CC_W = clenshaw_curtis(160)
_CC_U = BUMP_MID + BUMP_HALF * _CC_X
_CC_WU = BUMP_HALF * _CC_W
Z_INF = float(_CC_WU @ raw_bump(_CC_U))
_CC_RHO = raw_bump(_CC_U) / Z_INF
_CC_WR = _CC_WU * _CC_RHO
# Exclude exact support endpoints u=1.0, u=2.5 where rho_inf=0 identically
_CC_U_INT = _CC_U[1:-1]
_CC_WR_INT = _CC_WR[1:-1]
W1_MOMENT = float(_CC_WR_INT @ (1.0 / _CC_U_INT))
C_EH_INF = 2.0 / (3.0 * W1_MOMENT * W1_MOMENT)
C_4PSI_INF = 1.0 / (3.0 * W1_MOMENT * W1_MOMENT)


def rho_inf(u):
    return raw_bump(u) / Z_INF


def rho_inf_deriv(u):
    xi = (u - BUMP_MID) / BUMP_HALF
    if abs(xi) >= 1.0 - 1e-15:
        return 0.0
    z = 1.0 - xi * xi
    return (-2.0 * xi / (z * z * BUMP_HALF)) * float(rho_inf(u))


def stieltjes_uv_inf(w):
    """Independent Clenshaw-Curtis Stieltjes transform int_1^2.5 rho_inf(u)/(u - w - i0) du."""
    arr = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(arr.shape, dtype=complex)
    inside = (arr > BUMP_LO) & (arr < BUMP_HI)
    if np.any(~inside):
        wo = arr[~inside]
        diff = _CC_U_INT[:, None] - wo[None, :]
        out[~inside] = _CC_WR_INT @ (1.0 / diff)
    if np.any(inside):
        for idx in np.where(inside)[0]:
            wi = float(arr[idx])
            rw = float(rho_inf(wi))
            drw = rho_inf_deriv(wi)
            h1, m1 = 0.5 * (wi - BUMP_LO), 0.5 * (wi + BUMP_LO)
            u1 = m1 + h1 * _CC_X
            h2, m2 = 0.5 * (BUMP_HI - wi), 0.5 * (BUMP_HI + wi)
            u2 = m2 + h2 * _CC_X
            d1 = u1 - wi
            d2 = u2 - wi
            f1 = np.where(np.abs(d1) > 1e-14, (rho_inf(u1) - rw) / np.where(np.abs(d1) > 1e-14, d1, 1.0), drw)
            f2 = np.where(np.abs(d2) > 1e-14, (rho_inf(u2) - rw) / np.where(np.abs(d2) > 1e-14, d2, 1.0), drw)
            pv = (
                float(np.dot(h1 * _CC_W, f1))
                + float(np.dot(h2 * _CC_W, f2))
                + rw * math.log((BUMP_HI - wi) / (wi - BUMP_LO))
            )
            out[idx] = complex(pv, PI * rw)
    return out


def box_threshold(w, a):
    """Exact two-body threshold integral int_a^inf sqrt(1 - a/u) / (u (u - w - i0)) du."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    small = np.abs(w) < 0.15 * a
    if np.any(small):
        x = w[small] / a
        coeff = 2.0 / 3.0
        acc = np.full_like(x, coeff)
        for k in range(1, 26):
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
def _box_taylor_at_minus_m(a, m):
    """Directly differentiate threshold(w, a) at w = -m in 50-digit mpmath for |w + m| < 1e-3 m."""
    ctx = mp.mp.clone()
    ctx.dps = 50
    aa, mm = ctx.mpf(str(a)), ctx.mpf(str(m))

    def thresh_neg(w):
        q = -w / aa
        return 2 * (ctx.sqrt(1 + 1 / q) * ctx.asinh(ctx.sqrt(q)) - 1) / (-w)

    coeffs = []
    for k in range(8):
        deriv = ctx.diff(thresh_neg, -mm, k + 1)
        coeffs.append(float(mm * deriv / ctx.factorial(k + 1)))
    return tuple(coeffs)


def stieltjes_box(w, a, m=1.0):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    delta = w + m
    small = np.abs(delta) < 1e-3 * m
    if np.any(small):
        coeffs = _box_taylor_at_minus_m(float(a), float(m))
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
    """Power-sum expansion of log V(x,y,z)/(xyz) for |x| <= 0.5."""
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


def _vm1_over_xyz_reflection(x, eps):
    """Independent reflection-identity evaluation of (V(x,-eps,-(x-eps))-1)/(x*eps*(x-eps)).

    Uses Euler reflection on Gamma(1-x)/Gamma(1-x+eps) to avoid negative-argument polygamma
    and Hurwitz-zeta differences completely.
    """
    distinct, inv_idx = np.unique(x, return_inverse=True)
    # Positive-argument polygamma sum: logGamma(x-eps)-logGamma(x)+logGamma(1+x-eps)-logGamma(1+x)
    # = sum_{k>=1} ((-eps)^k / k!) * (psi^{(k-1)}(x) + psi^{(k-1)}(1+x))
    n_terms = 18
    coefficients = np.zeros((n_terms + 1, len(distinct)), dtype=float)
    for k in range(1, n_terms + 1):
        if k == 1:
            ps = digamma(distinct) + digamma(1.0 + distinct)
        else:
            ps = polygamma(k - 1, distinct) + polygamma(k - 1, 1.0 + distinct)
        val = (((-1.0) ** k) * ps) / math.factorial(k)
        if k == 1:
            val = val - 2.0 * EULER_GAMMA
        elif k % 2 == 1:
            val = val - 2.0 * ZETA_ODD[(k - 3) // 2] / k
        coefficients[k] = val

    # Evaluate log Gamma ratio / eps, skipping the zero constant row.
    acc = np.zeros_like(eps)
    for row in coefficients[:0:-1]:
        acc = acc * eps + row[inv_idx]

    # Add trig factor: log(cos(pi eps) - cot(pi x) sin(pi eps)) / eps
    # Write u = -cot(pi x) sin(pi eps) - 2 sin^2(pi eps / 2) = eps * c_trig
    cot_x = cospi(x) / sinpi(x)
    # np.sinc(t) = sin(pi t) / (pi t)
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
    x = np.asarray(x, dtype=float)
    ay = np.asarray(ay, dtype=float)
    az = np.asarray(az, dtype=float)
    x, ay, az = np.broadcast_arrays(x, ay, az)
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
            res[use_refl] = _vm1_over_xyz_reflection(xr[use_refl], eps[use_refl])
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


def _regge_pole_residue(n_arr, theta, omt):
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


def _bare_v_minus_1(x_col, theta, omt):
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
            xg, yg, zg = xr[~tiny], yr[~tiny], zr[~tiny]
            mag = np.exp(np.log(yg * zg / (xg * PI)) + 2.0 * betaln(yg, zg))
            sa, ca = sinpi(yg), cospi(yg)
            sx, cx = sinpi(xg), cospi(xg)
            res[~tiny] = mag * (sa * ca - (cx / sx) * sa * sa) - 1.0
        out[rest] = res
    return out


def smear_cinf(alpha, theta, omt=None, spectral_order=16):
    """Voronoi pole-subtracted smeared form factor int_1^2.5 rho_inf(u)*(V(alpha/u) - 1) du."""
    theta = np.asarray(theta, dtype=float)
    omt = (1.0 - theta) if omt is None else np.asarray(omt, dtype=float)
    left, right = alpha / BUMP_HI, alpha / BUMP_LO
    i_lo = max(1, int(left + 0.5))
    i_hi = max(1, int(right + 0.5))
    integers = np.arange(i_lo, i_hi + 1, dtype=float)
    splits = np.clip(np.r_[left, integers[:-1] + 0.5, right], left, right)
    gx, gw = gauss_legendre(spectral_order)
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
        values = w[..., None] * _bare_v_minus_1(x.reshape(-1, 1), theta, omt).reshape(*x.shape, -1)
        use = ((centers >= lo - 0.4) & (centers <= hi + 0.4))[:, 0]
        if np.any(use):
            c = centers[use]
            res = (rho_inf(alpha / c) * alpha / (c * c)) * _regge_pole_residue(c, theta, omt)
            dl, dh = lo[use] - c, hi[use] - c
            active = (dl[:, 0] != 0.0) & (dh[:, 0] != 0.0)
            logs = np.zeros((len(c), 1), dtype=complex)
            logs[active] = np.log(np.abs(dh[active] / dl[active]))
            logs[(dl[:, 0] < 0.0) & (dh[:, 0] > 0.0)] -= 1j * PI
            values[use] -= res[:, None, :] / (x[use] - c)[..., None]
            result += np.sum(logs * res, axis=0)
        result += np.einsum("ij,ijk->k", half * gw, values)
    return result


def v_regge_single_u(x, tau):
    tau = np.asarray(tau, dtype=float)
    if x > 200.0:
        inv_x = 1.0 / x
        t2 = tau * tau
        lg = (
            -2.0 * tau * math.log(x)
            + t2 * inv_x
            + (tau * (2.0 * t2 + 1.0) / 6.0) * (inv_x * inv_x)
            + (t2 * (t2 + 1.0) / 6.0) * (inv_x * inv_x * inv_x)
        )
    else:
        valid = (x - tau) > 1e-9
        lg = np.full_like(tau, -1e300, dtype=float)
        if np.any(valid):
            tv = tau[valid]
            lg[valid] = gammaln(x - tv) + gammaln(x + 1.0 - tv) - math.lgamma(x) - math.lgamma(x + 1.0)
    active = lg > -700.0
    out = np.zeros(tau.shape, dtype=complex)
    if np.any(active):
        ta, lga = tau[active], lg[active]
        mod = ta <= 140.0
        vals = np.zeros_like(ta, dtype=complex)
        if np.any(mod):
            tm, lgm = ta[mod], lga[mod]
            rg = rgamma(1.0 - tm)
            vals[mod] = (
                np.cos(PI * tm) * np.exp(gammaln(1.0 + tm) + lgm) * rg
                + 1j * PI * tm * (rg * rg) * np.exp(lgm)
            )
        if np.any(~mod):
            tl, lgl = ta[~mod], lga[~mod]
            lar = gammaln(tl) - math.log(PI)
            sp = np.sin(PI * tl)
            rl = gammaln(1.0 + tl) + lar + lgl
            il = math.log(PI) + np.log(tl) + 2.0 * lar + lgl
            vals[~mod] = (
                np.where(rl > -700.0, np.cos(PI * tl) * sp * np.exp(np.clip(rl, -700.0, 0.0)), 0.0)
                + 1j * np.where(il > -700.0, sp * sp * np.exp(np.clip(il, -700.0, 0.0)), 0.0)
            )
        out[active] = vals
    return out


def smear_regge_cinf(alpha, theta):
    theta = np.asarray(theta, dtype=float)
    q2 = alpha * theta
    acc = np.zeros(len(theta), dtype=complex)
    for u_val, wt in zip(_CC_U, _CC_WR):
        acc += wt * (v_regge_single_u(alpha / u_val, q2 / u_val) - 1.0)
    return acc


def helicity_polynomial(name, s, at, au):
    if name == "psipsi_pp":
        return (s * s) * (s * s - 1.5 * at * au)
    if name == "psipsi_pm":
        return (au * au) * (au * au + 1.5 * s * at)
    _, _, es, et, eu = CHANNEL_SPEC[name]
    sgn = -1.0 if name == "gg_to_psi_pm" else 1.0
    return sgn * (s ** (0.5 * es)) * (at ** (0.5 * et)) * (au ** (0.5 * eu))


def wigner_d_jacobi(two_m, two_mp, two_j_max, th, omt):
    """Independent Wigner d^J_{m,m'}(cos beta) evaluator using Jacobi polynomials.

    Uses cos(beta) = omt - th, cos(beta/2) = sqrt(omt), sin(beta/2) = sqrt(th),
    with Condon-Shortley sign matching standard Wigner d-matrix conventions:
      d^J_{m,m'}(beta) = (-1)^{m-m'} sqrt((J+m)!(J-m)!/((J+m')!(J-m')!))
                         * (sin(beta/2))^{m-m'} (cos(beta/2))^{m+m'} P_{J-m}^{(m-m', m+m')}(cos beta)
    for m >= |m'|, extended by d^J_{m,m'} = (-1)^{m-m'} d^J_{m',m} and d^J_{-m,-m'} = (-1)^{m-m'} d^J_{m,m'}.
    """
    th = np.asarray(th, dtype=float)
    omt = np.asarray(omt, dtype=float)
    z = omt - th
    c = np.sqrt(omt)
    s = np.sqrt(th)
    m0 = two_m / 2.0
    mp0 = two_mp / 2.0
    j_min_2 = max(abs(two_m), abs(two_mp))
    # Reduce to canonical (m >= |mp|)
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
    out = {}
    for two_j in range(j_min_2, two_j_max + 1, 2):
        j = two_j / 2.0
        k = int(round(j - m))
        log_norm = 0.5 * (
            math.lgamma(j + m + 1.0)
            + math.lgamma(j - m + 1.0)
            - math.lgamma(j + mp_val + 1.0)
            - math.lgamma(j - mp_val + 1.0)
        )
        out[two_j] = math.exp(log_norm) * pref_angle * eval_jacobi(k, a, b, z)
    return out


def angle_quadrature_rule(alpha, level, mu2=DEFAULT_MU2):
    if alpha < 1e-10:
        gx, gw = gauss_legendre(100 * (level + 1))
        q = 0.25 * (1.0 + gx)
        return np.r_[q, 1.0 - q], np.r_[1.0 - q, q], 0.5 * np.r_[gw, gw]
    q0 = 0.25 * mu2 / alpha
    q_split = 0.05
    n_bl = 48 * (level + 1)
    n_bulk = 80 * (level + 1)
    gx1, gw1 = gauss_legendre(n_bl)
    ymax = math.log1p(q_split / q0)
    y = 0.5 * ymax * (gx1 + 1.0)
    q_b = q0 * np.expm1(y)
    w_b = q0 * np.exp(y) * 0.5 * ymax * gw1
    gx2, gw2 = gauss_legendre(n_bulk)
    q_u = q_split + 0.5 * (0.5 - q_split) * (gx2 + 1.0)
    w_u = 0.5 * (0.5 - q_split) * gw2
    q = np.concatenate((q_b, q_u))
    wq = np.concatenate((w_b, w_u))
    return np.concatenate((q, 1.0 - q)), np.concatenate((1.0 - q, q)), 2.0 * np.concatenate((wq, wq))


def project_partial_waves(alpha, level=1, two_j_max=12, include_scalar=False, mu2=DEFAULT_MU2, spectral_order=None):
    """Independent partial-wave projection using Jacobi Wigner d-matrices and Clenshaw-Curtis S_uv_inf."""
    th, omt, wz = angle_quadrature_rule(alpha, level, mu2=mu2)
    s, t, u = alpha, -alpha * th, -alpha * omt
    dv = smear_cinf(alpha, th, omt, spectral_order=spectral_order or 12 * (level + 1))
    fuv = dv / (s * (-t) * (-u))
    pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
    a_box = 4.0 * mu2
    bs = stieltjes_box(s, a_box, 1.0)[0]
    bt = stieltjes_box(t, a_box, 1.0)
    bu = stieltjes_box(u, a_box, 1.0)
    box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    us = stieltjes_uv_inf(s)[0]
    ut = stieltjes_uv_inf(t)
    uu = stieltjes_uv_inf(u)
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
    if include_scalar:
        p = (s * t) ** 2 + (s * u) ** 2 + (t * u) ** 2
        cols["scalar"] = (p * common, p * box)

    tables = {}
    out = {}
    for name, (a_arr, b_arr) in cols.items():
        lam, mu = CHANNEL_SPEC[name][:2] if name in CHANNEL_SPEC else (0, 0)
        pair = (lam, mu)
        if pair not in tables:
            top = min(two_j_max, 79) if lam % 2 else two_j_max
            tables[pair] = wigner_d_jacobi(lam, mu, top, th, omt) if max(abs(lam), abs(mu)) <= top else {}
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


def coupled_matrix(values):
    block = np.zeros((len(values), 3, 3), dtype=values.dtype)
    for i, col in enumerate(COUPLED_DIAG_IDX):
        block[:, i, i] = values[:, col]
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2)), len(CHANNELS)):
        block[:, i, j] = block[:, j, i] = values[:, k]
    return block


def schwarzschild_radius(energy):
    return 2.0 * GN * energy
