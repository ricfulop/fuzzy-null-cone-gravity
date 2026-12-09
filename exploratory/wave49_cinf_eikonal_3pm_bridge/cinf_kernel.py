"""C-infinity Friedrichs-bump spectral density, dispersion, and smeared UV kernels."""
from decimal import Decimal, localcontext
from functools import lru_cache
import math

import numpy as np
from scipy.special import betaln, gammaln, rgamma

from compat import ensure_kernels_compat

ensure_kernels_compat()
import w46_amp as UV  # noqa: E402
import model as W  # noqa: E402

A_LO = 1.0
B_HI = 2.5
MID = 0.5 * (A_LO + B_HI)
HALF = 0.5 * (B_HI - A_LO)

_GX96, _GW96 = UV.gl(96)
_U96 = MID + HALF * _GX96
_W96 = HALF * _GW96


def raw_bump(u):
    """Unnormalized C-infinity Friedrichs bump exp(-1/(1 - xi^2)) on (1.0, 2.5)."""
    arr = np.asarray(u, dtype=float)
    scalar = arr.ndim == 0
    arr = np.atleast_1d(arr)
    xi = (arr - MID) / HALF
    inside = np.abs(xi) < 1.0 - 1e-15
    out = np.zeros_like(arr, dtype=float)
    if np.any(inside):
        z = 1.0 - xi[inside] * xi[inside]
        out[inside] = np.exp(-1.0 / z)
    return float(out[0]) if scalar else out


Z_INF = float(_W96 @ raw_bump(_U96))
_R96 = raw_bump(_U96) / Z_INF
_WR96 = _W96 * _R96
W1_MOMENT = float(_WR96 @ (1.0 / _U96))
C_EH_INF = 2.0 / (3.0 * W1_MOMENT * W1_MOMENT)
C_4PSI_INF = 1.0 / (3.0 * W1_MOMENT * W1_MOMENT)


def rho_inf(u):
    """Normalized C-infinity spectral density on [1.0, 2.5], vanishing to all orders at edges."""
    return raw_bump(u) / Z_INF


def _decimal_gl(n):
    """Compute n-point Gauss-Legendre nodes & weights on [-1, 1] in current Decimal context."""
    nodes, weights = [], []
    half_n = (n + 1) // 2
    for i in range(half_n):
        x = Decimal(str(math.cos(math.pi * (i + 0.75) / (n + 0.5))))
        for _ in range(12):
            p0, p1 = Decimal(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x -= step
            if abs(step) < Decimal("1e-70"):
                break
        w = Decimal(2) / ((Decimal(1) - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(w)
        if i != n - 1 - i:
            nodes.append(x)
            weights.append(w)
    return nodes, weights


@lru_cache(maxsize=1)
def decimal_moments_and_couplings():
    """Compute Z_inf, moments w_k, zeta(3), zeta(5), and R^4 couplings to >60 decimal digits."""
    panels = [
        Decimal(s)
        for s in ("-0.997", "-0.99", "-0.975", "-0.94", "-0.87", "-0.75", "-0.5", "0", "0.5", "0.75", "0.87", "0.94", "0.975", "0.99", "0.997")
    ]

    def _graded_gl(n_gl):
        with localcontext() as ctx:
            ctx.prec = 78
            gx, gw = _decimal_gl(n_gl)
            mid, half = Decimal("1.75"), Decimal("0.75")
            z_acc = Decimal(0)
            m_acc = {k: Decimal(0) for k in (1, 2, 3, 5, 6)}
            for a_p, b_p in zip(panels[:-1], panels[1:]):
                h = (b_p - a_p) / 2
                c = (b_p + a_p) / 2
                for x, w in zip(gx, gw):
                    xi = c + h * x
                    u = mid + half * xi
                    val = (-Decimal(1) / (Decimal(1) - xi * xi)).exp()
                    wt = half * h * w * val
                    z_acc += wt
                    inv_u = Decimal(1) / u
                    inv_u2 = inv_u * inv_u
                    inv_u3 = inv_u2 * inv_u
                    m_acc[1] += wt * inv_u
                    m_acc[2] += wt * inv_u2
                    m_acc[3] += wt * inv_u3
                    m_acc[5] += wt * (inv_u3 * inv_u2)
                    m_acc[6] += wt * (inv_u3 * inv_u3)
            return z_acc, {k: m_acc[k] / z_acc for k in m_acc}

    z24, m24 = _graded_gl(24)
    z36, m36 = _graded_gl(36)
    with localcontext() as ctx:
        ctx.prec = 78
        quad_diff = max(abs(z36 - z24) / z36, *(abs(m36[k] - m24[k]) / m36[k] for k in m36))
        zeta3 = (Decimal(5) / 2) * sum(
            Decimal((-1) ** (k - 1)) / Decimal((k ** 3) * math.comb(2 * k, k))
            for k in range(1, 130)
        )
        n_b = 100
        d = [Decimal(0)] * (n_b + 1)
        acc = Decimal(0)
        for i in range(n_b + 1):
            term = Decimal(math.factorial(n_b + i - 1) * (4 ** i)) / Decimal(
                math.factorial(n_b - i) * math.factorial(2 * i)
            )
            acc += term
            d[i] = Decimal(n_b) * acc
        eta5 = sum(
            Decimal((-1) ** k) * (d[k] - d[n_b]) / Decimal((k + 1) ** 5)
            for k in range(n_b)
        ) / (-d[n_b])
        zeta5 = eta5 / (Decimal(1) - Decimal(1) / Decimal(16))
        g0 = Decimal(2) * zeta3 * m36[3]
        g2 = Decimal(2) * zeta5 * m36[5]
        g3 = Decimal(2) * zeta3 * zeta3 * m36[6]
        return {
            "Z_inf": z36,
            "moments": m36,
            "trapz_rel_diff_256_512": float(quad_diff),
            "zeta3": zeta3,
            "zeta5": zeta5,
            "g0_R4": g0,
            "g2_D4R4": g2,
            "g3_D6R4": g3,
        }


def S_uv_inf(w, n_gl=96):
    """Smooth C-infinity contact Stieltjes kernel int_1^2.5 rho_inf(u)/(u - w - i0) du."""
    arr = np.atleast_1d(np.asarray(w, dtype=float))
    if n_gl == 96:
        gx, gw, u_n, wr_n = _GX96, _GW96, _U96, _WR96
    else:
        gx, gw = UV.gl(n_gl)
        u_n = MID + HALF * gx
        wr_n = HALF * gw * rho_inf(u_n)
    out = np.empty(arr.shape, dtype=complex)
    inside = (arr > A_LO) & (arr < B_HI)
    if np.any(~inside):
        wo = arr[~inside]
        out[~inside] = wr_n @ (1.0 / (u_n[:, None] - wo[None, :]))
    if np.any(inside):
        for idx in np.where(inside)[0]:
            wi = float(arr[idx])
            rw = float(rho_inf(wi))
            h1, m1 = 0.5 * (wi - A_LO), 0.5 * (wi + A_LO)
            u1 = m1 + h1 * gx
            h2, m2 = 0.5 * (B_HI - wi), 0.5 * (B_HI + wi)
            u2 = m2 + h2 * gx
            pv = (
                float(np.dot(h1 * gw, (rho_inf(u1) - rw) / (u1 - wi)))
                + float(np.dot(h2 * gw, (rho_inf(u2) - rw) / (u2 - wi)))
                + rw * math.log((B_HI - wi) / (wi - A_LO))
            )
            out[idx] = complex(pv, math.pi * rw)
    return out


def hilbert_rho_inf(y):
    """Principal-value Hilbert transform PV int_1^2.5 rho_inf(u)/(u - y) du."""
    return float(S_uv_inf(np.array([float(y)]))[0].real)


def _regge_pole_coeff(n_arr, theta, omt):
    """Exact residue in x = alpha/u of (V - 1) at integer x = n, safe at tiny theta or 1-theta."""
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
        out[~sm] = -np.exp(np.log(em * bm / (n_m * math.pi * math.pi)) + 2.0 * betaln(em, bm)) * (
            UV.sinpi(em) ** 2
        )
    return out


def _bare_regge_minus_one(x_col, theta, omt):
    """Evaluate V(x, -x*theta, -x*omt) - 1 vectorized, switching cleanly near x<=0.5 or tiny angle."""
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
        out[small_x] = xs * ays * azs * UV.vm1_over_xyz(xs, ays, azs)
    rest = ~small_x
    if np.any(rest):
        xr, yr, zr, er = x_full[rest], ay[rest], az[rest], e[rest]
        tiny = er < 1e-11
        res = np.empty_like(xr)
        if np.any(tiny):
            xt, yt, zt = xr[tiny], yr[tiny], zr[tiny]
            res[tiny] = xt * yt * zt * UV.vm1_over_xyz(xt, yt, zt)
        if np.any(~tiny):
            xg, yg, zg = xr[~tiny], yr[~tiny], zr[~tiny]
            mag = np.exp(np.log(yg * zg / (xg * math.pi)) + 2.0 * betaln(yg, zg))
            sa, ca = UV.sinpi(yg), UV.cospi(yg)
            sx, cx = UV.sinpi(xg), UV.cospi(xg)
            res[~tiny] = mag * (sa * ca - (cx / sx) * sa * sa) - 1.0
        out[rest] = res
    return out


def smear_cinf(alpha, theta, omt=None, n=16):
    """Integrate rho_inf(u)*(V(alpha/u) - 1) over u in [1.0, 2.5] with Voronoi pole subtraction."""
    theta = np.asarray(theta, dtype=float)
    omt = (1.0 - theta) if omt is None else np.asarray(omt, dtype=float)
    left, right = alpha / B_HI, alpha / A_LO
    i_lo = max(1, int(left + 0.5))
    i_hi = max(1, int(right + 0.5))
    integers = np.arange(i_lo, i_hi + 1, dtype=float)
    splits = np.clip(np.r_[left, integers[:-1] + 0.5, right], left, right)
    gx, gw = UV.gl(n)
    result = np.zeros(len(theta), dtype=complex)
    for j in range(0, len(integers), 32):
        centers = integers[j : j + 32, None]
        lo = splits[j : j + len(centers), None]
        hi = splits[j + 1 : j + len(centers) + 1, None]
        act = (hi > lo)[:, 0]
        if not np.any(act):
            continue
        centers, lo, hi = centers[act], lo[act], hi[act]
        half = 0.5 * (hi - lo)
        x = lo + half * (1.0 + gx)
        x = np.where(x == centers, np.nextafter(x, np.inf), x)
        w = rho_inf(alpha / x) * alpha / (x * x)
        values = w[..., None] * _bare_regge_minus_one(x.reshape(-1, 1), theta, omt).reshape(*x.shape, -1)
        use = ((centers >= lo - 0.4) & (centers <= hi + 0.4))[:, 0]
        if np.any(use):
            c = centers[use]
            res = (rho_inf(alpha / c) * alpha / (c * c)) * _regge_pole_coeff(c, theta, omt)
            dl, dh = lo[use] - c, hi[use] - c
            active = (dl[:, 0] != 0) & (dh[:, 0] != 0)
            logs = np.zeros((len(c), 1), dtype=complex)
            logs[active] = np.log(np.abs(dh[active] / dl[active]))
            logs[(dl[:, 0] < 0) & (dh[:, 0] > 0)] -= 1j * math.pi
            values[use] -= res[:, None, :] / (x[use] - c)[..., None]
            result += np.sum(logs * res, axis=0)
        result += np.einsum("ij,ijk->k", half * gw, values)
    return result


def v_regge_single_u(x, tau):
    """Smooth high-energy ACV Regge form factor V_Regge(x, -tau) at fixed u."""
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
                np.cos(math.pi * tm) * np.exp(gammaln(1.0 + tm) + lgm) * rg
                + 1j * math.pi * tm * (rg * rg) * np.exp(lgm)
            )
        if np.any(~mod):
            tl, lgl = ta[~mod], lga[~mod]
            lar = gammaln(tl) - math.log(math.pi)
            sp = np.sin(math.pi * tl)
            rl = gammaln(1.0 + tl) + lar + lgl
            il = math.log(math.pi) + np.log(tl) + 2.0 * lar + lgl
            vals[~mod] = (
                np.where(rl > -700.0, np.cos(math.pi * tl) * sp * np.exp(np.clip(rl, -700.0, 0.0)), 0.0)
                + 1j * np.where(il > -700.0, sp * sp * np.exp(np.clip(il, -700.0, 0.0)), 0.0)
            )
        out[active] = vals
    return out


def smear_regge_cinf(alpha, theta, n_gl=96):
    """C-infinity smeared ACV Regge form factor int rho_inf(u)*(V_Regge(alpha/u) - 1) du."""
    theta = np.asarray(theta, dtype=float)
    q2 = alpha * theta
    if n_gl == 96:
        u_nodes, w_nodes = _U96, _WR96
    else:
        gx, gw = UV.gl(n_gl)
        u_nodes = MID + HALF * gx
        w_nodes = HALF * gw * rho_inf(u_nodes)
    acc = np.zeros(len(theta), dtype=complex)
    for u_val, wt in zip(u_nodes, w_nodes):
        acc += wt * (v_regge_single_u(alpha / u_val, q2 / u_val) - 1.0)
    return acc


def waves_cinf(alpha, level=1, limit=120, include_scalar=False):
    """Project reduced partial waves of all 6-family channels for the C-infinity UV kernel."""
    th, omt, w = W.angle_rule(alpha, level)
    s, t, u = alpha, -alpha * th, -alpha * omt
    dv = smear_cinf(alpha, th, omt, n=12 * (level + 1))
    fuv = dv / (s * (-t) * (-u))
    pole = 1.0 / ((s - W.MU2) * (t - W.MU2) * (u - W.MU2))
    a_box = 4.0 * W.MU2
    bs = W.S_box(s, a_box, 1.0)[0]
    bt, bu = W.S_box(t, a_box, 1.0), W.S_box(u, a_box, 1.0)
    box = 0.5 * (bs * (bt + bu) + bt * bu) * (1.0 + dv)
    us = S_uv_inf(s)[0]
    ut, uu = S_uv_inf(t), S_uv_inf(u)
    contact = us * (ut + uu) + ut * uu
    common = pole + fuv

    cols = {}
    for name in W.CHANNELS:
        p = W.polynomial(name, s, -t, -u)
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
        lam, mu = W.CHANNELS[name][:2] if name in W.CHANNELS else (0, 0)
        pair = (lam, mu)
        if pair not in tables:
            top = min(limit, 79) if lam % 2 else limit
            tables[pair] = UV.wigner_d_table(lam, mu, top, th, omt) if max(abs(lam), abs(mu)) <= top else {}
        norm = 1.0 / (16.0 * math.pi)
        if lam == mu == 0:
            norm /= 2.0
        da, db = norm * w * a_arr / 2.0, norm * w * b_arr / 2.0
        out[name] = {
            j: np.array([d @ da, d @ db])
            for j, d in tables[pair].items()
            if name not in W.EVEN or j % 4 == 0
        }
    return out


def linear_blocks(cols):
    """Yield (block_name, two_j, linear_matrix) for all 12 channels and the coupled block."""
    for name in ("hh_pp", "gg_pp", "psipsi_pp", "hg_pp", "hg_pm", "hpsi_32", "hpsi_52", "gpsi_12", "gpsi_32"):
        for spin, pair in cols[name].items():
            yield name, spin, pair[0] * np.ones((1, 1), dtype=complex)
    for spin, g in cols["gg_pm"].items():
        f, gf = cols["psipsi_pm"][spin], cols["gg_to_psi_pm"][spin]
        if spin >= 8:
            h, hg, hf = cols["hh_pm"][spin], cols["hh_to_gg_pm"][spin], cols["hh_to_psi_pm"][spin]
            mat = np.array([[h[0], hg[0], hf[0]], [hg[0], g[0], gf[0]], [hf[0], gf[0], f[0]]], dtype=complex)
        else:
            mat = np.array([[g[0], gf[0]], [gf[0], f[0]]], dtype=complex)
        yield "coupled", spin, mat
