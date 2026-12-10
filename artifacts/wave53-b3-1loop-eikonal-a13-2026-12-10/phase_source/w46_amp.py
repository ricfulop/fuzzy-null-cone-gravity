"""Read-only numerical primitives extracted from the pinned W47 dependency."""

from __future__ import annotations


import math


from fractions import Fraction


from functools import lru_cache


try:
    import mpmath as mp
except ImportError:
    mp = None


import numpy as np


import scipy.special as sps


PI = math.pi


EULER = 0.57721566490153286060651209008240243104215933593992
ZETA_ODD = [float(mp.zeta(k) if mp is not None else sps.zeta(k, 1)) for k in range(3, 160, 2)]
ZETA_INT = [0.0, 0.0] + [float(mp.zeta(k) if mp is not None else sps.zeta(k, 1)) for k in range(2, 40)]
N_EPS_TERMS = 18

SUPPORT = {"b": (1.0, 2.0), "c": (0.85, 2.5)}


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


def small_eps_coeffs_array(x):
    """Evaluate the pinned Taylor coefficients without an O(x) recurrence.

    With y=1-x<0, m=floor(-y)+1 and f=-(y+m-1), the negative-argument
    recurrence is p_n(y+m) + n! sum_{j=0}^{m-1} (f+j)^(-n-1).
    A digamma difference gives the harmonic case. A Hurwitz-zeta
    difference gives higher inverse powers. Both statements follow by
    subtracting the two shifted series and therefore preserve the kernel.
    """
    x = np.asarray(x, dtype=float)
    y = 1-x
    negative = y < 0
    left = y[negative]
    shift = np.floor(-left)+1
    f = -(left+(shift-1))
    right_arg = y.copy()
    right_arg[negative] = left+shift
    rows = [np.zeros_like(x)]
    for k in range(1,N_EPS_TERMS+1):
        n = k-1
        factorial = math.factorial(n)
        if k == 1:
            p_plus = sps.digamma(1+x)
            p_minus = sps.digamma(right_arg)
            p_minus[negative] += sps.digamma(f+shift)-sps.digamma(f)
        else:
            p_plus = sps.polygamma(n,1+x)
            p_minus = sps.polygamma(n,right_arg)
            p_minus[negative] += factorial*(sps.zeta(k,f)-sps.zeta(k,f+shift))
        row = ((-1)**k*p_plus-p_minus)/math.factorial(k)
        if k == 1:
            row -= 2*EULER
        elif k % 2:
            row -= 2*ZETA_INT[k]/k
        rows.append(row)
    return np.array(rows)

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
            distinct, index = np.unique(xe,return_inverse=True)
            coefficients = small_eps_coeffs_array(distinct)
            acc = np.zeros_like(ee)
            for row in coefficients[::-1]:
                acc = acc*ee + row[index]
            log_v = acc*ee
            ratio = np.where(np.abs(log_v) < 1e-12, 1 + log_v/2,
                             np.expm1(log_v)/np.where(log_v == 0,1,log_v))
            res[use_exp] = acc*ratio/(xe*(xe-ee))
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
