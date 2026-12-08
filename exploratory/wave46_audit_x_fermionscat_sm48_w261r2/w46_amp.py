"""Independent amplitude library for the W46-XFERMIONSCAT audit.

Rebuilds the W45-FERMIONSCAT 5-channel amplitude model from its published definitions with this
lane's own numerics. Nothing is imported from the audited lane.

Conventions (M_P = 1): s = alpha * m2, t = -s * theta, u = -s * (1 - theta), theta = (1 - z) / 2,
m2 = (M / M_P)^2, mu^2 = (m_IR / M)^2 * m2 with m_IR / M = 1e-6, box threshold a = 4 mu^2.
Partial waves T_J = N * (1/2) * int_{-1}^{1} d^J_{lam,mu}(z) M dz with N = 1/(32 pi) for identical
and 1/(16 pi) for distinguishable two-particle states; unitarity Im T - T^dag T >= 0.
"""
from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
import numpy as np
import scipy.special as sps

M_P_GEV = 2435360000000000000
LAMBDA_SMG_GEV = 3290000000000000
M_IR_OVER_M = 1e-6
PI = math.pi
N_ID = 1.0 / (32.0 * PI)
N_DIST = 1.0 / (16.0 * PI)
N_MIX = 1.0 / (16.0 * PI * math.sqrt(2.0))
EULER = 0.57721566490153286060651209008240243104215933593992

SUPPORT = {"b": (1.0, 2.0), "c": (0.85, 2.5)}

MECH = {
    "mech_b_sm48_pole_free": {"kind": "b", "c_box": 0.5, "c_eh": 75.0 / 8.0, "c_4psi": 75.0 / 16.0,
                              "eta_f": 0.0, "beta0": 0.0, "g3": 0.0, "c_R2F2": 0.0, "m3_mult": 4.0,
                              "pole_free": True},
    "mech_c_sm48_hybrid": {"kind": "c", "c_box": 0.5, "c_eh": 75.0 / 8.0, "c_4psi": 75.0 / 16.0,
                           "eta_f": 0.2, "beta0": 0.4, "g3": 0.05, "c_R2F2": 0.015, "m3_mult": 4.0,
                           "pole_free": False},
}


def m2_of(M_GeV: float) -> float:
    r = M_GeV / M_P_GEV
    return r * r


# ---------------------------------------------------------------------------
# Weights
# ---------------------------------------------------------------------------
@lru_cache(maxsize=1)
def mech_c_norms() -> tuple[float, float]:
    with mp.workdps(50):
        a, b = mp.mpf(0.85), mp.mpf(2.5)
        env = lambda u: (u - a) ** 2 * (b - u) ** 2  # noqa: E731
        peak = mp.quad(lambda u: env(u) / ((u - 1) ** 2 + mp.mpf(0.04)), [a, 1, b])
        bg = mp.quad(env, [a, b])
        return float(peak), float(bg)


def weight(u, kind: str):
    u = np.asarray(u, dtype=float)
    if kind == "b":
        return 30.0 * (u - 1.0) ** 2 * (2.0 - u) ** 2
    npk, nbg = mech_c_norms()
    env = (u - 0.85) ** 2 * (2.5 - u) ** 2
    return 0.7 * env / (((u - 1.0) ** 2 + 0.04) * npk) + 0.3 * env / nbg


def weight_mp(u, kind: str):
    if kind == "b":
        return 30 * (u - 1) ** 2 * (2 - u) ** 2
    npk, nbg = mech_c_norms_mp()
    a, b = mp.mpf(0.85), mp.mpf(2.5)
    env = (u - a) ** 2 * (b - u) ** 2
    return mp.mpf(0.7) * env / (((u - 1) ** 2 + mp.mpf(0.04)) * npk) + mp.mpf(0.3) * env / nbg


@lru_cache(maxsize=4)
def _norms_mp(dps: int):
    with mp.workdps(dps):
        a, b = mp.mpf(0.85), mp.mpf(2.5)
        env = lambda u: (u - a) ** 2 * (b - u) ** 2  # noqa: E731
        return (mp.quad(lambda u: env(u) / ((u - 1) ** 2 + mp.mpf(0.04)), [a, 1, b]), mp.quad(env, [a, b]))


def mech_c_norms_mp():
    return _norms_mp(int(mp.mp.dps))


# ---------------------------------------------------------------------------
# Stieltjes kernels: I(w; a) = int_0^1 sqrt(1 - xi) / (a - w xi) d xi  (w + i0 on the cut)
# ---------------------------------------------------------------------------
def I_thr(w, a: float):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    q = np.where(w < a, (-w / a) / (1.0 - w / a), 0.0)
    ser = np.abs(q) < 0.25
    if np.any(ser):
        qq = q[ser]
        acc = np.zeros_like(qq)
        term = np.ones_like(qq)
        for k in range(1, 60):
            term = term * qq
            acc = acc + term / (2 * k + 1)
        uu = -w[ser] / a
        out[ser] = np.where(np.abs(uu) > 0, (2.0 / (a * np.where(uu == 0, 1.0, uu))) * acc, 2.0 / (3.0 * a))
    neg = (~ser) & (w < 0)
    if np.any(neg):
        uu = -w[neg] / a
        out[neg] = (2.0 / (a * uu)) * (np.sqrt(1.0 + 1.0 / uu) * np.arcsinh(np.sqrt(uu)) - 1.0)
    mid = (~ser) & (w >= 0) & (w <= a)
    if np.any(mid):
        uu = w[mid] / a
        r = np.sqrt(np.maximum(1.0 / uu - 1.0, 0.0))
        val = np.where(r > 0, 1.0 - r * np.arctan2(1.0, r), 1.0)
        out[mid] = (2.0 / (a * uu)) * val
    hi = w > a
    if np.any(hi):
        wh = w[hi]
        v = np.sqrt(1.0 - a / wh)
        re = (2.0 - v * np.log((1.0 + v) ** 2 * wh / a)) / wh
        out[hi] = re + 1j * PI * v / wh
    return out


def S_uv(w, m2: float):
    """S_UV(w; m2) = int_0^1 sqrt(1-xi) xi / (m2 - w xi) d xi = (m2/w)(I(w; m2) - 2/(3 m2))."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    out = np.empty(w.shape, dtype=complex)
    small = np.abs(w) < 0.2 * m2
    if np.any(small):
        x = w[small] / m2
        acc = np.zeros_like(x)
        for k in range(40):
            coef = math.exp(math.lgamma(k + 2) + math.lgamma(1.5) - math.lgamma(k + 3.5))
            acc = acc + coef * x ** k
        out[small] = acc / m2
    big = ~small
    if np.any(big):
        wb = w[big]
        out[big] = (m2 / wb) * (I_thr(wb, m2) - 2.0 / (3.0 * m2))
    return out


def S_box(w, a: float, mb2: float):
    """S_box(w) = mb2 / (w + mb2) * [I(w; a) - I(-mb2; a)]."""
    w = np.atleast_1d(np.asarray(w, dtype=float))
    i_mb = I_thr(np.array([-mb2]), a)[0].real
    out = np.empty(w.shape, dtype=complex)
    near = np.abs(w + mb2) < 1e-6 * mb2
    far = ~near
    if np.any(far):
        out[far] = (mb2 / (w[far] + mb2)) * (I_thr(w[far], a) - i_mb)
    if np.any(near):
        h = 1e-3 * mb2
        xs = -mb2 + h * np.array([-2.0, -1.0, 1.0, 2.0])
        f = I_thr(xs, a).real
        d1 = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h)
        d2 = (-f[0] + 16 * f[1] - 30 * i_mb + 16 * f[2] - f[3]) / (12 * h * h)
        out[near] = mb2 * (d1 + 0.5 * (w[near] + mb2) * d2)
    return out


# ---------------------------------------------------------------------------
# Virasoro-Shapiro factor V(x, y, z) = G(1-x)G(1-y)G(1-z) / (G(1+x)G(1+y)G(1+z)), x + y + z = 0
# ---------------------------------------------------------------------------
ZETA_ODD = [float(mp.zeta(k)) for k in range(3, 160, 2)]


def sinpi(x):
    x = np.asarray(x, dtype=float)
    n = np.round(x)
    f = x - n
    sgn = np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0)
    return sgn * np.sin(PI * f)


def _logv_over_e3_series(x, y, z):
    """log V / (x y z) via power sums p_k (Newton identities with e1 = 0)."""
    e2 = x * y + y * z + z * x
    e3 = x * y * z
    a_prev = np.zeros_like(x)
    b_prev = np.full_like(x, 3.0)
    b_cur = -2.0 * e2
    acc = np.zeros_like(x)
    for i, zeta in enumerate(ZETA_ODD):
        k = 2 * i + 3
        a_next = -e2 * a_prev + b_prev
        acc = acc + (2.0 * zeta / k) * a_next
        b_next = -e2 * b_cur + e3 * e3 * a_prev
        a_prev, b_prev, b_cur = a_next, b_cur, b_next
    return acc, e3


ZETA_INT = [0.0, 0.0] + [float(mp.zeta(k)) for k in range(2, 40)]
N_EPS_TERMS = 18


def _polygamma_any(n: int, y: float) -> float:
    """psi^(n)(y) for real non-integer y (negative allowed) by upward recurrence."""
    if y > 0:
        return float(sps.digamma(y)) if n == 0 else float(sps.polygamma(n, y))
    m = int(math.floor(-y)) + 1
    base = float(sps.digamma(y + m)) if n == 0 else float(sps.polygamma(n, y + m))
    sgn_fact = ((-1.0) ** n) * math.factorial(n)
    tot = math.fsum((y + j) ** (-(n + 1)) for j in range(m))
    return base - sgn_fact * tot


@lru_cache(maxsize=200000)
def small_eps_coeffs(x: float) -> tuple[float, ...]:
    """c_k with log V(x, -eps, -(x - eps)) = sum_{k>=1} c_k eps^k, x > 1/2 non-integer."""
    c = [0.0] * (N_EPS_TERMS + 1)
    for k in range(1, N_EPS_TERMS + 1):
        n = k - 1
        fk = math.factorial(k)
        p_plus = float(sps.digamma(1.0 + x)) if n == 0 else float(sps.polygamma(n, 1.0 + x))
        p_minus = _polygamma_any(n, 1.0 - x)
        val = (((-1.0) ** k) * p_plus - p_minus) / fk
        if k == 1:
            val += -2.0 * EULER
        elif k % 2 == 1:
            val += -2.0 * ZETA_INT[k] / k
        c[k] = val
    return tuple(c)


def cospi(x):
    x = np.asarray(x, dtype=float)
    n = np.round(x)
    f = x - n
    sgn = np.where(np.mod(n, 2.0) == 0.0, 1.0, -1.0)
    return sgn * np.cos(PI * f)


def sin_pair(x, ay, az):
    """sin(pi ay), sin(pi az) with the larger of ay, az = x - (smaller) taken from exact x arithmetic."""
    e = np.minimum(ay, az)
    s_small = sinpi(e)
    s_big = sinpi(x) * cospi(e) - cospi(x) * s_small
    s_ay = np.where(ay <= az, s_small, s_big)
    s_az = np.where(ay <= az, s_big, s_small)
    return s_ay, s_az


def V_general(x, ay, az):
    """V for x > 0 with y = -ay, z = -az (ay, az >= 0, ay + az = x), via the Beta function."""
    lb = sps.betaln(np.maximum(ay, 1e-300), np.maximum(az, 1e-300))
    mag = (ay * az / x) * np.exp(2.0 * lb)
    s_ay, s_az = sin_pair(x, ay, az)
    return mag * s_ay * s_az / (PI * sinpi(x))


def vm1_over_xyz(x, ay, az):
    """(V - 1) / (x y z) with y = -ay, z = -az; x y z = x * ay * az."""
    x = np.asarray(x, dtype=float)
    ay = np.asarray(ay, dtype=float)
    az = np.asarray(az, dtype=float)
    out = np.empty(np.broadcast(x, ay, az).shape, dtype=float)
    x, ay, az = np.broadcast_arrays(x, ay, az)
    small = x <= 0.5
    if np.any(small):
        acc, e3 = _logv_over_e3_series(x[small], -ay[small], -az[small])
        L = e3 * acc
        ratio = np.where(np.abs(L) < 1e-12, 1.0 + 0.5 * L, np.expm1(L) / np.where(L == 0, 1.0, L))
        out[small] = acc * ratio
    rest = ~small
    if np.any(rest):
        xr, yr, zr = x[rest], ay[rest], az[rest]
        eps = np.minimum(yr, zr)
        dist = np.abs(xr - np.round(xr))
        # forward / backward Taylor series of log V in eps, inside 1/10 of its convergence radius
        use_exp = eps <= 0.1 * dist
        res = np.empty_like(xr)
        if np.any(use_exp):
            xe, ee = xr[use_exp], eps[use_exp]
            vals = np.empty_like(xe)
            for xv in np.unique(xe):
                sel = xe == xv
                c = small_eps_coeffs(float(xv))
                e = ee[sel]
                acc = np.zeros_like(e)
                for k in range(len(c) - 1, 0, -1):
                    acc = acc * e + c[k]
                L = acc * e
                ratio = np.where(np.abs(L) < 1e-12, 1.0 + 0.5 * L, np.expm1(L) / np.where(L == 0, 1.0, L))
                vals[sel] = acc * ratio / (xv * (xv - e))
            res[use_exp] = vals
        gen = ~use_exp
        if np.any(gen):
            xg, yg, zg = xr[gen], yr[gen], zr[gen]
            V = V_general(xg, yg, zg)
            res[gen] = (V - 1.0) / (xg * yg * zg)
        out[rest] = res
    return out


def V_and_V_over_1pz(x, ay, az):
    """Return V and V / (1 + z) with z = -az (for the heterotic pm delta)."""
    x, ay, az = np.broadcast_arrays(np.asarray(x, float), np.asarray(ay, float), np.asarray(az, float))
    V = np.empty(x.shape)
    Vz = np.empty(x.shape)
    small = x <= 0.5
    if np.any(small):
        acc, e3 = _logv_over_e3_series(x[small], -ay[small], -az[small])
        V[small] = np.exp(e3 * acc)
        Vz[small] = V[small] / (1.0 - az[small])
    rest = ~small
    if np.any(rest):
        xr, yr, zr = x[rest], ay[rest], az[rest]
        lb = sps.betaln(np.maximum(yr, 1e-300), np.maximum(zr, 1e-300))
        mag = (yr * zr / xr) * np.exp(2.0 * lb)
        s_ay, s_az = sin_pair(xr, yr, zr)
        base = mag * s_ay / (PI * sinpi(xr))
        V[rest] = base * s_az
        d = 1.0 - zr
        near = np.abs(d) < 1e-3
        q = np.empty_like(zr)
        q[~near] = s_az[~near] / d[~near]
        q[near] = PI * np.sinc(d[near])
        Vz[rest] = base * q
    return V, Vz


def V_mp(x, y, z):
    return mp.gamma(1 - x) * mp.gamma(1 - y) * mp.gamma(1 - z) * mp.rgamma(1 + x) * mp.rgamma(1 + y) * mp.rgamma(1 + z)


# ---------------------------------------------------------------------------
# Level-n residue data (theta arrays; theta and 1 - theta passed separately)
# ---------------------------------------------------------------------------
def log_prod_sq(n: int, th, stop: int | None = None):
    """sum_{k=1}^{stop} 2 log|k - n theta| and a zero mask."""
    stop = n - 1 if stop is None else stop
    acc = np.zeros_like(th)
    zero = np.zeros(th.shape, dtype=bool)
    for k in range(1, stop + 1):
        d = np.abs(k - n * th)
        zero |= d == 0.0
        acc = acc + 2.0 * np.log(np.where(d == 0.0, 1.0, d))
    return acc, zero


def uv_residues(n: int, alpha: float, th, omt, kind: str, c_beta: float):
    """u'-residues at u' = alpha/n of the three smeared integrands (f_uv, delta_pp, delta_pm)."""
    p = alpha / n
    wn = float(weight(p, kind))
    lp, zero = log_prod_sq(n, th)
    lf = math.lgamma(n) + math.lgamma(n + 1)
    prod = np.where(zero, 0.0, np.exp(lp - lf))  # prod^2 / ((n-1)! n!)
    r_uv = wn * prod / alpha ** 2
    if c_beta == 0.0:
        return r_uv, None, None
    Cn = n * n * th * omt * prod
    r_pp = -c_beta * wn * Cn / (alpha ** 2 * (1.0 + n))
    if n == 1:
        r_pm = np.full_like(th, c_beta * wn / alpha ** 2)
    else:
        lp2, zero2 = log_prod_sq(n, th, stop=n - 2)
        prod2 = np.where(zero2, 0.0, np.exp(lp2 - lf))
        r_pm = -c_beta * wn * n * n * th * ((n - 1.0) - n * th) * prod2 / alpha ** 2
    return r_uv, r_pp, r_pm


# ---------------------------------------------------------------------------
# Smeared UV integrals by local pole subtraction on panels
# ---------------------------------------------------------------------------
_GL_CACHE: dict[int, tuple[np.ndarray, np.ndarray]] = {}


def gl(n: int):
    if n not in _GL_CACHE:
        _GL_CACHE[n] = np.polynomial.legendre.leggauss(n)
    return _GL_CACHE[n]


def smeared_uv(alpha: float, th, omt, kind: str, beta0: float = 0.0, n_node: int = 16, max_width: float = 0.1):
    """Return dict with complex arrays f_uv (dimensionless, M = 1), v_smear, and for beta0 != 0 d_pp, d_pm."""
    th = np.asarray(th, dtype=float)
    omt = np.asarray(omt, dtype=float)
    a, b = SUPPORT[kind]
    c_beta = 4.0 * beta0 * beta0
    want_het = c_beta != 0.0
    stu = alpha ** 3 * th * omt
    nmin = max(1, int(math.floor(alpha / (b + max_width))))
    nmax = int(math.floor(alpha / max(a - max_width, 1e-9))) + 1
    inside, outside = [], []
    for n in range(nmin, nmax + 1):
        p = alpha / n
        if a < p < b:
            inside.append(n)
        elif (a - max_width) < p <= a or b <= p < (b + max_width):
            if p != a and p != b:
                outside.append(n)
    res = {n: uv_residues(n, alpha, th, omt, kind, c_beta) for n in inside + outside}
    pole_at = {alpha / n: n for n in inside}
    brk = sorted({a, b} | set(pole_at))
    fine = [brk[0]]
    for lo, hi in zip(brk[:-1], brk[1:]):
        m = max(1, int(math.ceil((hi - lo) / max_width)))
        for j in range(1, m + 1):
            fine.append(lo + (hi - lo) * j / m)
    fine[-1] = b
    for p in pole_at:  # make pole breakpoints exact
        k = int(np.argmin([abs(f - p) for f in fine]))
        fine[k] = p
    gx, gw = gl(n_node)
    acc = {"uv": np.zeros_like(th), "pp": np.zeros_like(th), "pm": np.zeros_like(th)}
    nseg = len(fine) - 1
    for i in range(nseg):
        lo, hi = fine[i], fine[i + 1]
        if hi <= lo:
            continue
        h = 0.5 * (hi - lo)
        us = lo + h * (gx + 1.0)
        ws = h * gw
        subs = []
        if lo in pole_at:
            subs.append((pole_at[lo], lo))
        if hi in pole_at:
            subs.append((pole_at[hi], hi))
        if i == 0:
            subs += [(n, alpha / n) for n in outside if alpha / n <= a]
        if i == nseg - 1:
            subs += [(n, alpha / n) for n in outside if alpha / n >= b]
        for uj, wj in zip(us, ws):
            x = alpha / uj
            ay = x * th
            az = x * omt
            wv = float(weight(uj, kind))
            f_uv = wv * vm1_over_xyz(np.full_like(th, x), ay, az) / uj ** 3
            if want_het:
                V, Vz = V_and_V_over_1pz(np.full_like(th, x), ay, az)
                f_pp = wv * (-c_beta) / (alpha * uj ** 2 * (1.0 + x)) * V
                u_a = -alpha * omt
                f_pm = wv * (-c_beta) / (u_a * uj ** 2) * Vz
            for n, p in subs:
                r_uv, r_pp, r_pm = res[n]
                f_uv = f_uv - r_uv / (uj - p)
                if want_het:
                    f_pp = f_pp - r_pp / (uj - p)
                    f_pm = f_pm - r_pm / (uj - p)
            acc["uv"] += wj * f_uv
            if want_het:
                acc["pp"] += wj * f_pp
                acc["pm"] += wj * f_pm
    # analytic principal-value pieces
    im = {"uv": np.zeros_like(th), "pp": np.zeros_like(th), "pm": np.zeros_like(th)}
    for n in inside:
        p = alpha / n
        k = fine.index(p)
        L, R = fine[k - 1], fine[k + 1]
        lg = math.log((R - p) / (p - L))
        r_uv, r_pp, r_pm = res[n]
        acc["uv"] += r_uv * lg
        im["uv"] += PI * r_uv
        if want_het:
            acc["pp"] += r_pp * lg
            acc["pm"] += r_pm * lg
            im["pp"] += PI * r_pp
            im["pm"] += PI * r_pm
    for n in outside:
        p = alpha / n
        if p <= a:
            lg = math.log((fine[1] - p) / (fine[0] - p))
        else:
            lg = math.log((fine[-1] - p) / (fine[-2] - p))
        r_uv, r_pp, r_pm = res[n]
        acc["uv"] += r_uv * lg
        if want_het:
            acc["pp"] += r_pp * lg
            acc["pm"] += r_pm * lg
    # f_uv integrand used w (V-1)/(x y z) / u^3 = w (V-1)/(stu)
    f_uv = acc["uv"] + 1j * im["uv"]
    outd = {"f_uv": f_uv, "v_smear": 1.0 + stu * f_uv}
    if want_het:
        outd["d_pp"] = acc["pp"] + 1j * im["pp"]
        outd["d_pm"] = acc["pm"] + 1j * im["pm"]
    return outd


# ---------------------------------------------------------------------------
# Wigner small-d (standard convention), float, by J-recurrence; doubled quantum numbers
# ---------------------------------------------------------------------------
def wigner_d_table(two_m: int, two_mp: int, two_j_max: int, th, omt):
    """Return {two_j: d^J_{m,m'}(z)} for two_j from max(|2m|,|2m'|) to two_j_max (step 2)."""
    th = np.asarray(th, float)
    omt = np.asarray(omt, float)
    z = omt - th
    c = np.sqrt(omt)  # cos(beta/2)
    sn = np.sqrt(th)  # sin(beta/2)
    m, mp_ = two_m / 2.0, two_mp / 2.0
    j0x2 = max(abs(two_m), abs(two_mp))
    j0 = j0x2 / 2.0
    # seed d^{j0}
    if abs(two_m) >= abs(two_mp):
        mm, mpp, sign = m, mp_, 1.0
        if two_m < 0:  # d_{-m,-m'} = (-1)^{m-m'} d_{m m'}
            mm, mpp = -m, -mp_
            sign = (-1.0) ** int(round(m - mp_))
        comb = math.exp(0.5 * (math.lgamma(2 * j0 + 1) - math.lgamma(j0 + mpp + 1) - math.lgamma(j0 - mpp + 1)))
        seed = sign * comb * c ** (j0 + mpp) * (-sn) ** (j0 - mpp)
    else:
        # d_{m m'} = (-1)^{m-m'} d_{m' m}
        mm, mpp = mp_, m
        sign = (-1.0) ** int(round(m - mp_))
        if two_mp < 0:
            sign *= (-1.0) ** int(round(mm - mpp))
            mm, mpp = -mm, -mpp
        comb = math.exp(0.5 * (math.lgamma(2 * j0 + 1) - math.lgamma(j0 + mpp + 1) - math.lgamma(j0 - mpp + 1)))
        seed = sign * comb * c ** (j0 + mpp) * (-sn) ** (j0 - mpp)
    out = {j0x2: seed}
    prev = np.zeros_like(z)
    cur = seed
    J = j0
    while int(round(2 * (J + 1))) <= two_j_max:
        a1 = math.sqrt(((J + 1) ** 2 - m * m) * ((J + 1) ** 2 - mp_ * mp_))
        if J == 0:
            nxt = z * cur  # d^1_{00} = z (only for m = m' = 0)
        else:
            b1 = (2 * J + 1) * (J * (J + 1) * z - m * mp_)
            c1 = (J + 1) * math.sqrt(max((J * J - m * m) * (J * J - mp_ * mp_), 0.0))
            nxt = (b1 * cur - c1 * prev) / (J * a1)
        prev, cur = cur, nxt
        J += 1
        out[int(round(2 * J))] = cur
    return out


# ---------------------------------------------------------------------------
# z quadrature: two halves with an expm1 boundary layer at each end
# ---------------------------------------------------------------------------
def z_grid(q0: float, q_split: float, n_bl: int, n_bulk: int):
    """Nodes and weights in z on [-1, 1]; returns (th, omt, wz)."""
    gx, gw = gl(n_bl)
    ymax = math.log1p(q_split / q0)
    y = 0.5 * ymax * (gx + 1.0)
    q_b = q0 * np.expm1(y)
    w_b = q0 * np.exp(y) * 0.5 * ymax * gw
    gx2, gw2 = gl(n_bulk)
    q_u = q_split + 0.5 * (0.5 - q_split) * (gx2 + 1.0)
    w_u = 0.5 * (0.5 - q_split) * gw2
    q = np.concatenate((q_b, q_u))
    wq = np.concatenate((w_b, w_u))
    # forward half: theta = q; backward half: 1 - theta = q; dz = 2 dq
    th = np.concatenate((q, 1.0 - q))
    omt = np.concatenate((1.0 - q, q))
    wz = 2.0 * np.concatenate((wq, wq))
    return th, omt, wz


# ---------------------------------------------------------------------------
# Channel prefactors (exponents of s, |t|, |u|) and amplitude assembly
# ---------------------------------------------------------------------------
PREFACTORS_LANE = {
    "hh_pp": (4, 0, 0), "hh_pm": (0, 0, 4), "gg_pp": (4, 0, 0), "gg_pm": (0, 0, 4),
    "psipsi_pp": (4, 0, 0), "psipsi_pm": (0, 0, 4), "hg_pp": (3, 0, 1), "hg_pm": (1, 0, 3),
    "hpsi_32": (2.5, 0, 1.5), "hpsi_52": (1.5, 0, 2.5), "gpsi_12": (1.5, 0, 2.5), "gpsi_32": (0.5, 0, 3.5),
    "hh_to_gg_pm": (0, 1, 3), "hh_to_psi_pm": (0, 1.5, 2.5), "gg_to_psi_pm": (0, 0.5, 3.5),
}
REPAIR = {"gpsi_12": (2.5, 0, 1.5), "gpsi_32": (1.5, 0, 2.5), "gg_to_psi_pm": (0, 1.5, 2.5)}


def prefactor_table(variant: str):
    tab = dict(PREFACTORS_LANE)
    if variant == "repaired":
        tab.update(REPAIR)
    return tab


def amplitudes(alpha: float, th, omt, m2: float, cfg: dict, *, variant: str = "lane", ir_shift: bool = True,
               mu2: float | None = None, n_node: int = 16, uvd: dict | None = None):
    """All W45 channels at s = alpha m2 on the (th, omt) nodes, M_P = 1 units."""
    th = np.asarray(th, float)
    omt = np.asarray(omt, float)
    s = alpha * m2
    t = -s * th
    u = -s * omt
    if mu2 is None:
        mu2 = (M_IR_OVER_M ** 2) * m2
    a_box = 4.0 * mu2
    if uvd is None:
        uvd = smeared_uv(alpha, th, omt, cfg["kind"], cfg["beta0"], n_node=n_node)
    f_uv = uvd["f_uv"] / m2 ** 3
    v_sm = uvd["v_smear"]
    if ir_shift:
        f_pole = 1.0 / ((s - mu2) * (t - mu2) * (u - mu2))
    else:
        f_pole = 1.0 / (s * t * u)
    sb_s = S_box(np.array([s]), a_box, m2)[0]
    sb_t = S_box(t, a_box, m2)
    sb_u = S_box(u, a_box, m2)
    f_box = cfg["c_box"] * (sb_s * sb_t + sb_s * sb_u + sb_t * sb_u)
    f_grav = f_pole + f_uv + f_box * v_sm
    su_s = S_uv(np.array([s]), m2)[0]
    su_t = S_uv(t, m2)
    su_u = S_uv(u, m2)
    ds = su_s * su_t + su_s * su_u + su_t * su_u
    f_eh = cfg["c_eh"] * m2 * ds
    f_4psi = cfg["c_4psi"] * m2 * ds
    sym = -(s * t + t * u + u * s)
    if cfg["beta0"] != 0.0:
        f_hpp = f_grav + uvd["d_pp"] / m2 ** 3
        f_hpm = f_grav + uvd["d_pm"] / m2 ** 3
    else:
        f_hpp = f_grav
        f_hpm = f_grav
    at, au = s * th, s * omt
    pre = prefactor_table(variant)

    def P(name):
        ea, eb, ec = pre[name]
        return (s ** ea) * (at ** eb) * (au ** ec)

    out = {
        "f_grav": f_grav, "f_uv": f_uv, "f_box": f_box, "v_smear": v_sm, "f_eh": f_eh,
        "hh_pp": P("hh_pp") * f_grav, "hh_pm": P("hh_pm") * f_grav,
        "gg_pp": P("gg_pp") * f_grav + s ** 2 * f_eh, "gg_pm": P("gg_pm") * f_grav + u ** 2 * f_eh,
        "gg_flip": cfg["eta_f"] * sym * f_eh,
        "psipsi_pp": P("psipsi_pp") * f_grav + s ** 2 * f_4psi, "psipsi_pm": P("psipsi_pm") * f_grav + u ** 2 * f_4psi,
        "hg_pp": P("hg_pp") * f_hpp, "hg_pm": P("hg_pm") * f_hpm,
        "hpsi_32": P("hpsi_32") * f_grav, "hpsi_52": P("hpsi_52") * f_grav,
        "gpsi_12": P("gpsi_12") * f_grav, "gpsi_32": P("gpsi_32") * f_grav,
        "hh_to_gg_pm": P("hh_to_gg_pm") * f_grav, "hh_to_psi_pm": P("hh_to_psi_pm") * f_grav,
        "gg_to_psi_pm": P("gg_to_psi_pm") * f_grav,
    }
    if cfg["c_R2F2"] != 0.0:
        su0 = 4.0 / (15.0 * m2)
        out["hh_to_gg_pp"] = np.full(th.shape, (cfg["c_R2F2"] / m2 ** 3) * s ** 4 * (su_s / su0) ** 3, dtype=complex)
    else:
        out["hh_to_gg_pp"] = np.zeros(th.shape, dtype=complex)
    if cfg["g3"] != 0.0:
        m3 = cfg["m3_mult"] * m2
        ds0 = 3.0 * (4.0 / (15.0 * m3)) ** 2
        s3s = S_uv(np.array([s]), m3)[0]
        s3t = S_uv(t, m3)
        s3u = S_uv(u, m3)
        ds3 = (s3s * s3t + s3s * s3u + s3t * s3u) / ds0
        out["hh_pp_to_pm"] = (cfg["g3"] / m2 ** 2) * (t * t * u * u / s) * ds3
    else:
        out["hh_pp_to_pm"] = np.zeros(th.shape, dtype=complex)
    return out


# ---------------------------------------------------------------------------
# Exact rational helpers for level-wise projections
# ---------------------------------------------------------------------------
def frac_jacobi_coeffs(nj: int, a: int, b: int) -> list[Fraction]:
    """Coefficients (in theta, z = 1 - 2 theta) of the Jacobi polynomial P_nj^{(a,b)}(z).

    P_n^{(a,b)}(z) = sum_k C(n+a, n-k) C(n+b, k) ((z-1)/2)^k ((z+1)/2)^(n-k), with (z-1)/2 = -theta,
    (z+1)/2 = 1 - theta.
    """
    from math import comb
    coeffs = [Fraction(0)] * (nj + 1)
    for k in range(nj + 1):
        c = Fraction(comb(nj + a, nj - k) * comb(nj + b, k))
        # (-theta)^k (1 - theta)^(n-k)
        for i in range(nj - k + 1):
            coeffs[k + i] += c * ((-1) ** k) * comb(nj - k, i) * ((-1) ** i)
    return coeffs
