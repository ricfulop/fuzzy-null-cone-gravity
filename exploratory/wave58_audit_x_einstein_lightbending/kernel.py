"""Independent reflected gamma kernel and two low-spin projections."""
from functools import lru_cache
import math

import mpmath as mp
import numpy as np
from scipy.special import betaln, gammaln, rgamma


PI = math.pi
MU = 1e-12


@lru_cache
def rule(n):
    return np.polynomial.legendre.leggauss(n)


def grid(edges, n):
    ab = np.array(edges)
    half = np.diff(ab)[:, None] / 2
    center = (ab[:-1, None] + ab[1:, None]) / 2
    x, w = rule(n)
    return center + half * x, half * w


def bump(x):
    y = (x - 1) * (2.5 - x) / 0.75**2
    return np.exp(-1 / np.where(y > 0, y, np.finfo(float).tiny))


def bump_norm():
    return float(mp.quad(lambda u: mp.exp(-mp.mpf("0.5625") / ((u - 1) * (mp.mpf("2.5") - u))),
                         [1, 1.75, 2.5]))


NORM = bump_norm()


def density(u):
    return bump(np.asarray(u)) / NORM


def trig(x):
    integer = np.rint(x)
    sign = 1 - 2 * (integer % 2)
    phase = PI * (x - integer)
    return sign * np.sin(phase), sign * np.cos(phase)


def reflected(x, a, b, symmetric=True):
    # Gamma reflection of the regular factor, sorted before multiplication.
    e, f = np.minimum(a, b), np.maximum(a, b)
    y = e if symmetric else a
    sy, cy = trig(y)
    sx, cx = trig(x)
    return e * f / (PI * x) * np.exp(2 * betaln(e, f)) * sy * (cy - sy * cx / sx) - 1


def pole(n, e):
    # Exact at any physical angle, from the residue of Gamma(1-x).
    small = e < 0.5
    safe = np.where(small, e, 0.25)
    ratio = np.exp(gammaln(n - safe) - gammaln(n)) * rgamma(1 - safe)
    reflected_ratio = np.exp(betaln(e, n - e)) * trig(e)[0] / PI
    return -(e * (1 - e / n)) * np.where(small, ratio, reflected_ratio)**2


def averaged(alpha, a, b, order):
    left, right = alpha / 2.5, alpha
    n = np.arange(math.floor(left + 0.5), math.floor(right + 0.5) + 1)
    edges = np.r_[left, n[:-1] + 0.5, right]
    weights = lambda x: alpha / x**2 * density(alpha / x)
    total = np.zeros(len(a), complex)
    # Split at the poles and integrate the regular part on both sides.
    for start in range(0, len(n), 32):
        stop = min(len(n), start + 32)
        low, high = edges[start:stop], edges[start + 1:stop + 1]
        center = n[start:stop]
        on_cut = (center > low) & (center < high)
        split = np.where(on_cut, center, (low + high) / 2)
        g, w = rule(order)
        r = weights(center)[:, None] * pole(center[:, None], center[:, None] * np.minimum(a, b))
        r = np.where(on_cut[:, None], r, 0.0)
        low_delta, high_delta = low - center, high - center
        jump = np.zeros(len(center), complex)
        jump[on_cut] = np.log(-high_delta[on_cut] / low_delta[on_cut]) - 1j * PI
        total += jump @ r
        for lo, hi in ((low, split), (split, high)):
            dx = (hi - lo)[:, None] / 2
            x = lo[:, None] + dx * (g + 1)
            xx = x[:, :, None]
            values = weights(x)[:, :, None] * reflected(xx, xx * a, xx * b)
            values -= r[:, None, :] / (x[:, :, None] - center[:, None, None])
            total += np.einsum("ij,ijk->k", dx * w, values)
    return total


def angular(alpha, order):
    # A logarithmic chart resolves both regulated forward and backward poles.
    scale = MU / alpha
    ends = [0, math.log1p(0.5 / scale)]
    y, dy = grid(np.linspace(*ends, 13), order)
    a = (scale * np.expm1(y)).ravel()
    b = 1 - a
    w = (scale * np.exp(y) * dy).ravel()
    return np.r_[a, b], np.r_[b, a], np.r_[w, w]


def threshold(w):
    a = 4 * MU
    w = np.asarray(w, dtype=float)
    val = np.empty_like(w, dtype=complex)
    small = abs(w) < a / 8
    t = w[small] / a
    # Beta moments of the threshold density.
    val[small] = np.polynomial.polynomial.polyval(
        t, [float(mp.beta(k + 1, mp.mpf("1.5"))) / a for k in range(18)]
    )
    negative = (w < 0) & ~small
    q = -w[negative] / a
    val[negative] = (np.hypot(1, 1 / np.sqrt(q)) * np.arcsinh(np.sqrt(q)) - 1) * 2 / (-w[negative])
    gap = (w > 0) & (w <= a) & ~small
    r = np.sqrt(a / w[gap] - 1)
    val[gap] = (1 - r * np.arctan2(1, r)) * 2 / w[gap]
    cut = w > a
    z = w[cut]
    v = np.sqrt(1 - a / z)
    val[cut] = (2 - v * (np.log(z / a) + 2 * np.log1p(v) - 1j * PI)) / z
    return val


def box(w):
    w = np.asarray(w)
    d = w + 1
    close = abs(d) < 1e-3
    # Analytic derivative of the dispersion integral near the removable pole.
    def primitive(z):
        ratio = -z / mp.mpf("4e-12")
        return -2 * (mp.sqrt(1 + 1 / ratio) * mp.asinh(mp.sqrt(ratio)) - 1) / z
    vals = np.empty(np.shape(w), complex)
    with mp.workdps(40):
        if np.any(close):
            coeffs = mp.taylor(primitive, -1, 6)[1:]
            vals[close] = np.polynomial.polynomial.polyval(d[close], list(map(float, coeffs)))
    vals[~close] = (threshold(w[~close]) - threshold(-1.0)) / d[~close]
    return vals


def amplitudes(alpha, angle_order, spectral_order):
    a, b, w = angular(alpha, angle_order)
    delta = averaged(alpha, a, b, spectral_order)
    tree = (1 / ((alpha - MU) * (alpha * a + MU) * (alpha * b + MU))
            + delta / (alpha**3 * a * b))
    return a, b, w, delta, tree


def check():
    th = np.array([1e-13, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 0.25])
    x = np.array([421.37, 637.81, 999.43])[:, None]
    a, b = x * th, x * (1 - th)
    error = np.max(np.abs(reflected(x, a, b) - reflected(x, b, a)))
    buggy = np.max(np.abs(reflected(x, a, b, False) - reflected(x, b, a, False))
                   / np.maximum(1.0, np.abs(reflected(x, a, b, False))))
    gamma_error = 0.
    with mp.workdps(60):
        for m, n in ((0.731, 0.021), (4.08, 0.001), (897.63, 0.00001), (921.49, 1e-10)):
            u, v = mp.mpf(m), mp.mpf(n)
            direct = mp.fprod(mp.gamma(1 - z) / mp.gamma(1 + z) for z in (u, -v, v - u))
            gamma_error = max(gamma_error, abs(float(direct - 1) - reflected(m, n, m - n)))
    alpha = math.sqrt(1e5)
    _, _, w, _, tree = amplitudes(alpha, 18, 20)
    optical = w @ np.abs(alpha**4 * tree)**2 / (32 * PI)
    forward = abs(alpha**3 / (16 * PI * MU) / optical - 1)
    alpha = 1000.
    a, b, w, delta, tree = amplitudes(alpha, 18, 24)
    bs, bt, bu = box(alpha), box(-alpha * a), box(-alpha * b)
    loop = (1 + delta) * (bs * (bt + bu) + bt * bu) / 2
    def deficit(poly, norm):
        coefficient = w * poly * norm
        born = coefficient @ tree
        modeled_cut = (coefficient @ loop).imag
        return float(modeled_cut - abs(born)**2)
    return {"symmetry": float(error), "buggy_symmetry": float(buggy),
            "gamma_error": float(gamma_error), "forward_error": float(forward),
            "hh_deficit": deficit(alpha**4, 1 / (32 * PI)),
            "hg_deficit": deficit(alpha**4 * b**2, 1 / (16 * PI))}
