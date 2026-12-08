"""High-precision (mpmath) reference library for the W46-XFERMIONSCAT audit.

Independent of the audited lane. All functions work at the caller's mp.mp.dps.
Conventions as in w46_amp: M_P = 1, s = alpha m2, t = -s theta, u = -s (1 - theta).
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

import mpmath as mp

# The W45 model writes the supports as float literals; its weights therefore vanish at the binary doubles
# nearest 1, 2, 0.85 and 2.5 (only 0.85 is inexact). The reference uses the same binary endpoints.
SUPPORT = {"b": (1.0, 2.0), "c": (0.85, 2.5)}
M_P_GEV = 2435360000000000000
LAMBDA_SMG_GEV = 3290000000000000


def m2_exact(M_GeV: int = LAMBDA_SMG_GEV) -> Fraction:
    return Fraction(M_GeV, M_P_GEV) ** 2


def mpf_q(q: Fraction):
    return mp.mpf(q.numerator) / q.denominator


def support(kind: str):
    a, b = SUPPORT[kind]
    return mp.mpf(a), mp.mpf(b)  # exact conversion of the binary doubles


@lru_cache(maxsize=8)
def _norms(kind: str, dps: int):
    with mp.workdps(dps + 10):
        a, b = support(kind)
        env = lambda u: (u - a) ** 2 * (b - u) ** 2  # noqa: E731
        peak = mp.quad(lambda u: env(u) / ((u - 1) ** 2 + mp.mpf("0.04")), [a, 1, b])
        bg = mp.quad(env, [a, b])
    return +peak, +bg


def weight(u, kind: str):
    """Analytic continuation of the normalised smearing weight (polynomial / rational in u)."""
    if kind == "b":
        return 30 * (u - 1) ** 2 * (2 - u) ** 2
    npk, nbg = _norms(kind, int(mp.mp.dps))
    a, b = support(kind)
    env = (u - a) ** 2 * (b - u) ** 2
    return mp.mpf("0.7") * env / (((u - 1) ** 2 + mp.mpf("0.04")) * npk) + mp.mpf("0.3") * env / nbg


def V(x, y, z):
    """Virasoro-Shapiro factor Gamma(1-x)Gamma(1-y)Gamma(1-z) / (Gamma(1+x)Gamma(1+y)Gamma(1+z))."""
    return mp.gamma(1 - x) * mp.gamma(1 - y) * mp.gamma(1 - z) * mp.rgamma(1 + x) * mp.rgamma(1 + y) * mp.rgamma(1 + z)


def V_over_1mz(x, ay, az):
    """V(x, -ay, -az) / (1 - az) written without the removable pole at az = 1."""
    return mp.gamma(1 - x) * mp.gamma(1 + ay) * mp.gamma(1 + az) * mp.rgamma(1 + x) * mp.rgamma(1 - ay) * mp.rgamma(2 - az)


def prod_sq(n: int, th, stop: int | None = None):
    stop = n - 1 if stop is None else stop
    acc = mp.mpf(1)
    for k in range(1, stop + 1):
        acc *= (k - n * th) ** 2
    return acc


def residues(n: int, alpha, th, kind: str, c_beta=0):
    """u'-residues at u' = alpha/n of the f_uv, delta_pp and delta_pm integrands."""
    p = alpha / n
    wn = weight(p, kind)
    fac = mp.factorial(n - 1) * mp.factorial(n)
    r_uv = wn * prod_sq(n, th) / (fac * alpha ** 2)
    if c_beta == 0:
        return r_uv, mp.mpf(0), mp.mpf(0)
    r_pp = -c_beta * wn * n * n * th * (1 - th) * prod_sq(n, th) / (fac * alpha ** 2 * (n + 1))
    if n == 1:
        r_pm = c_beta * wn / alpha ** 2
    else:
        r_pm = -c_beta * wn * n * n * th * ((n - 1) - n * th) * prod_sq(n, th, n - 2) / (fac * alpha ** 2)
    return r_uv, r_pp, r_pm


def smeared(alpha, th, kind: str, beta0=0, pad="0.25", maxdegree: int = 8):
    """Dimensionless f_uv_d, delta_pp_d, delta_pm_d (complex), by global pole subtraction + GL panels.

    Poles alpha/n strictly inside the support give PV logs and i pi r; poles within `pad` outside the
    support are subtracted and added back as regular logarithms. Returns values and the quadrature
    error estimate reported by mpmath.
    """
    alpha = mp.mpf(alpha)
    th = mp.mpf(th)
    a, b = support(kind)
    pad = mp.mpf(pad)
    c_beta = 4 * mp.mpf(beta0) ** 2
    het = c_beta != 0
    inside, outside = [], []
    n = 1
    while alpha / n > a - pad:
        p = alpha / n
        if a < p < b:
            inside.append(n)
        elif (a - pad < p < a) or (b < p < b + pad):
            outside.append(n)
        n += 1
    res = {k: residues(k, alpha, th, kind, c_beta) for k in inside + outside}
    stu = alpha ** 3 * th * (1 - th)
    u_a = -alpha * (1 - th)

    def integrands(u):
        x = alpha / u
        ay, az = x * th, x * (1 - th)
        wv = weight(u, kind)
        Vv = V(x, -ay, -az)
        g_uv = wv * (Vv - 1) / stu
        if het:
            g_pp = wv * (-c_beta) / (alpha * u ** 2 * (1 + x)) * Vv
            g_pm = wv * (-c_beta) / (u_a * u ** 2) * V_over_1mz(x, ay, az)
        else:
            g_pp = g_pm = mp.mpf(0)
        for k in inside + outside:
            p = alpha / k
            r_uv, r_pp, r_pm = res[k]
            d = u - p
            g_uv -= r_uv / d
            if het:
                g_pp -= r_pp / d
                g_pm -= r_pm / d
        return g_uv, g_pp, g_pm

    pts = sorted({a, b} | {alpha / k for k in inside})
    out = {}
    errs = {}
    for idx, key in enumerate(("uv", "pp", "pm")):
        if key != "uv" and not het:
            continue
        val, err = mp.quad(lambda u, i=idx: integrands(u)[i], pts, method="gauss-legendre",
                           error=True, maxdegree=maxdegree)
        im = mp.mpf(0)
        for k in inside + outside:
            p = alpha / k
            r = res[k][idx]
            val += r * mp.log(abs((b - p) / (a - p)))
            if k in inside:
                im += mp.pi * r
        out[key] = mp.mpc(val, im)
        errs[key] = err
    return out, errs


# ---------------------------------------------------------------------------
# Stieltjes kernels
# ---------------------------------------------------------------------------
def I_thr(w, a):
    """I(w; a) = int_a^inf sqrt(1 - a/x) / (x (x - w)) dx, with w + i0 above the cut w > a."""
    w = mp.mpf(w)
    a = mp.mpf(a)
    if w == 0:
        return mp.mpc(2 / (3 * a), 0)
    if w < 0:
        u = -w / a
        return mp.mpc((2 / (a * u)) * (mp.sqrt(1 + 1 / u) * mp.asinh(mp.sqrt(u)) - 1), 0)
    if w <= a:
        u = w / a
        if u == 1:
            return mp.mpc(2 / a, 0)
        r = mp.sqrt(1 / u - 1)
        return mp.mpc((2 / (a * u)) * (1 - r * mp.atan(1 / r)), 0)
    v = mp.sqrt(1 - a / w)
    return mp.mpc((2 - v * mp.log((1 + v) ** 2 * w / a)) / w, mp.pi * v / w)


def S_box(w, a, mb2):
    w = mp.mpf(w)
    return (mb2 / (w + mb2)) * (I_thr(w, a) - I_thr(-mb2, a))


def S_uv(w, m2):
    w = mp.mpf(w)
    if w == 0:
        return mp.mpc(4 / (15 * m2), 0)
    return (m2 / w) * (I_thr(w, m2) - 2 / (3 * m2))


# ---------------------------------------------------------------------------
# Chebyshev interpolation on theta in [0, 1]
# ---------------------------------------------------------------------------
class Cheb:
    """Barycentric interpolation through Chebyshev points of the first kind on [0, 1]."""

    def __init__(self, fn, n: int):
        self.n = n
        self.x = [(1 - mp.cos(mp.pi * (k + mp.mpf(1) / 2) / n)) / 2 for k in range(n)]
        self.w = [(-1) ** k * mp.sin(mp.pi * (k + mp.mpf(1) / 2) / n) for k in range(n)]
        self.f = [fn(xk) for xk in self.x]

    def __call__(self, t):
        num = 0
        den = 0
        for xk, wk, fk in zip(self.x, self.w, self.f):
            d = t - xk
            if d == 0:
                return fk
            c = wk / d
            num += c * fk
            den += c
        return num / den


def jacobi_0b_table(nmax: int, b: int, z):
    """[P_n^{(0,b)}(z) for n = 0..nmax] by the three-term recurrence."""
    out = [mp.mpf(1)]
    if nmax == 0:
        return out
    out.append(1 + (b + 2) * (z - 1) / 2)
    for n in range(2, nmax + 1):
        c2 = 2 * n + b
        a1 = 2 * n * (n + b) * (c2 - 2)
        a2 = (c2 - 1) * (c2 * (c2 - 2) * z - b * b)
        a3 = 2 * (n - 1) * (n + b - 1) * c2
        out.append((a2 * out[-1] - a3 * out[-2]) / a1)
    return out


def gl_nodes(n: int):
    """Gauss-Legendre nodes and weights on [-1, 1] at the current precision (Newton on P_n)."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps - 2):
                break
        p0, p1 = mp.mpf(1), x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


# ---------------------------------------------------------------------------
# Complex-s (first-sheet) evaluation, dimensionless units m2 = 1
# ---------------------------------------------------------------------------
def I_thr_c(w, a):
    """First-sheet I(w; a) for complex w off the cut [a, inf): (2 - v log((v + 1)/(v - 1))) / w, v = sqrt(1 - a/w).

    v log((v+1)/(v-1)) is even in v, so the sqrt branch is immaterial; v - 1 is formed as -(a/w)/(1 + v)."""
    w = mp.mpc(w)
    a = mp.mpf(a)
    if w == 0:
        return mp.mpc(2 / (3 * a))
    v = mp.sqrt(1 - a / w)
    vm1 = -(a / w) / (1 + v)
    return (2 - v * mp.log((v + 1) / vm1)) / w


def S_box_hat_c(w, a, mb2=1):
    return (I_thr_c(w, a) - I_thr_c(-mb2, a)) * mb2 / (w + mb2)


def f_grav_hat_c(alpha, tau, kind: str, c_box, m2, eps, shifted: bool = False):
    """m2^3 * f_grav(s = alpha m2, t = tau m2) on the first sheet for complex alpha (Im alpha != 0)."""
    alpha = mp.mpc(alpha)
    tau = mp.mpf(tau)
    ups = -alpha - tau
    a, b = support(kind)
    stu = alpha * tau * ups
    pts = {a, mp.mpf(1), b}
    n = 1
    while mp.re(alpha) / n > a:
        p = mp.re(alpha) / n
        if p < b:
            pts.add(p)  # nearest approach of the complex pole alpha / n to the real u' axis
        n += 1
    smear = mp.quad(lambda up: weight(up, kind) * V(alpha / up, tau / up, ups / up), sorted(pts))
    F = (smear - 1) / stu  # int w = 1, so int w (V - 1) / stu = (int w V - 1) / stu
    v = smear
    if shifted:
        pole = 1 / ((alpha - eps) * (tau - eps) * (ups - eps))
    else:
        pole = 1 / stu
    ab = 4 * mp.mpf(eps)
    Ss, St, Su = S_box_hat_c(alpha, ab), S_box_hat_c(tau, ab), S_box_hat_c(ups, ab)
    box = mp.mpf(c_box) * (Ss * St + Ss * Su + St * Su)
    return pole + F + mp.mpf(m2) * box * v
