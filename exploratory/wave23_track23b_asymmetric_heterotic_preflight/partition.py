"""Two torus evaluations: exact oscillator coefficients and direct theta sums."""
from collections import Counter, defaultdict
from functools import cache
from math import comb, exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

from fermions import LEFT_MASK, RIGHT_MASK

Y_MIN = sqrt(3) / 2
NORMALIZATION = -1 / (2 * (2 * pi)**4)


def spin_groups(model):
    """Group spin structures by their even theta-characteristic counts."""
    groups = Counter()
    for a, va in enumerate(model.sectors):
        for b, vb in enumerate(model.sectors):
            if va & vb:
                continue  # an odd theta factor makes the unrefined trace zero
            left = ((va & LEFT_MASK).bit_count(), (vb & LEFT_MASK).bit_count())
            right = ((va & RIGHT_MASK).bit_count(), (vb & RIGHT_MASK).bit_count())
            groups[left, right] += model.phase(a, b)
    return {k: v for k, v in groups.items() if v}


def series_factor(poly, coeff, step):
    out = [0] * len(poly)
    for k, ck in enumerate(coeff):
        shift = k * step
        for i, x in enumerate(poly[:len(poly)-shift]):
            out[i+shift] += x * ck
    return out


@cache
def oscillators(nreal, ramond, inserted, extent):
    """Integer oscillator trace in t=q^(1/2), excluding R degeneracy."""
    ns = nreal - ramond
    poly = [1] + [0] * extent
    for step in range(1, extent + 1):
        if step % 2:
            plus = ns - inserted
            minus = inserted
            if plus:
                poly = series_factor(poly, [comb(plus, k) for k in range(min(plus, extent // step)+1)], step)
            if minus:
                poly = series_factor(poly, [(-1)**k * comb(minus, k) for k in range(min(minus, extent // step)+1)], step)
        else:
            if ramond:
                poly = series_factor(poly, [comb(ramond, k) for k in range(min(ramond, extent // step)+1)], step)
            poly = series_factor(poly, list(range(1, extent // step + 2)), step)  # two transverse bosons
    return poly


def coefficients(model, cut):
    """Keys are (16 m, 16 n); values count bosons minus fermions."""
    out = defaultdict(int)
    for ((rl, bl), (rr, br)), sign in spin_groups(model).items():
        lo_l, lo_r = rl - 8, rr - 16
        ll = oscillators(20, rl, bl, (16*cut-lo_l)//8)
        lr = oscillators(44, rr, br, (16*cut-lo_r)//8)
        assert (rl + rr) % 2 == 0
        factor = sign * (1 << ((rl + rr)//2))
        for i, cl in enumerate(ll):
            for j, cr in enumerate(lr):
                out[lo_l + 8*i, lo_r + 8*j] += factor * cl * cr
    return {k: n // model.size for k, n in out.items() if n and assert_integral(n, model.size)}


def assert_integral(n, denominator):
    if n % denominator:
        raise ValueError("Nonintegral trace")
    return True


def coefficient_integral(coefs):
    """Integrate the Fourier phases in x before the y integration."""
    if any((m - n) % 16 for m, n in coefs):
        raise ValueError("Noninteger worldsheet spin")
    diagonal = {m/16: a for (m, n), a in coefs.items() if m == n and m > 0}
    if any(m == n and m < 0 for m, n in coefs):
        raise ValueError("Physical tachyon in the torus trace")
    c00 = coefs.get((0, 0), 0)
    nonzero = {k: v for k, v in coefs.items() if k[0] != k[1]}
    summands = np.array([(m+n)/16 for m, n in nonzero])
    spins = np.array([(m-n)//16 for m, n in nonzero])
    amplitude = np.array(list(nonzero.values()), dtype=float) / (pi * spins)
    levels = np.array(list(diagonal))
    levels_amplitude = np.array(list(diagonal.values()), dtype=float)

    def on_shell(y):
        return (c00 + np.sum(levels_amplitude * np.exp(-4*pi*y*levels))) / y**3

    def bottom(y):
        xmin = sqrt(max(0., 1-y*y))
        return ((1-2*xmin) * on_shell(y)
                - np.sum(amplitude * np.sin(2*pi*spins*xmin) * np.exp(-2*pi*y*summands)) / y**3)

    curved, err0 = quad(bottom, Y_MIN, 1, epsabs=2e-10, epsrel=0, limit=150)
    cusp, err1 = quad(lambda y: on_shell(y) - c00/y**3, 1, np.inf, epsabs=2e-11, epsrel=0, limit=150)
    offshell, err2 = quad(lambda y: bottom(y)-(1-2*sqrt(max(0., 1-y*y)))*on_shell(y),
                          Y_MIN, 1, epsabs=2e-10, epsrel=0, limit=150)
    return {"raw": curved + cusp + c00/2, "curved": curved, "cusp": cusp + c00/2,
            "off_shell": offshell, "quadrature_error_estimate": err0 + err1 + err2}


def stripped_theta(q, z):
    """Theta constants with leading R factor 2 q^(1/8) stripped."""
    t3 = 1 + sum(2*z**(n*n) for n in range(1, 11))
    t4 = 1 + sum(2*(-1)**n*z**(n*n) for n in range(1, 11))
    t2 = 1 + sum(q**(n*(n+1)//2) for n in range(1, 11))
    eta = np.prod([1 - q**n for n in range(1, 25)], axis=0)
    return t3, t4, t2, eta


def theta_evaluator(model):
    """Use theta sums and eta products directly, before cutoff in level."""
    groups = spin_groups(model)

    def evaluate(x, y):
        tau = x + 1j*y
        log_q = 2j*pi*tau
        q = np.exp(log_q)
        t3, t4, t2, eta = stripped_theta(q, np.exp(log_q/2))
        left_terms = {l for l, _ in groups}
        right_terms = {r for _, r in groups}

        def theta_product(pattern, size, intercept):
            r, b = pattern
            return (2.**(r/2) * np.exp((r/16 + intercept)*log_q) * t2**(r/2)
                    * t4**(b/2) * t3**((size-r-b)/2) / eta**(size/2+2))

        left = {l: theta_product(l, 20, -.5) for l in left_terms}
        right = {r: theta_product(r, 44, -1.).conj() for r in right_terms}
        return sum((s / model.size) * left[l] * right[r] for (l, r), s in groups.items())

    return evaluate


def theta_curved(model, order):
    evaluate = theta_evaluator(model)
    u, w = roots_legendre(order)
    x = ((1+u)/4)[:, None]
    ylo = np.sqrt(1-x*x)
    y = ylo + (1-ylo)*(1+u)/2
    return float(np.sum((w[:, None]/2) * w/2 * (1-ylo) * evaluate(x, y).real / y**3))


def positive_chiral(n, r, intercept, y):
    """Upper envelope of unprojected oscillator sum on the positive axis."""
    q = exp(-2*pi*y)
    ns_sum = sqrt(q)/(1-q)
    r_sum = q/(1-q)
    bose_log = q/(1-q)**2
    return 2**(r/2)*exp(-2*pi*y*(intercept+r/16) + (n-r)*ns_sum + r*r_sum + 2*bose_log)


def tail_bound(model, cut, y0=.36):
    r"""Absolute tail bound on the curved cell and Fourier-averaged cusp.

    For either energy > cut, bound its weighted trace by the unprojected
    positive trace at y0 times exp[-2π(Y_MIN-y0) cut]. The other energy is
    bounded at Y_MIN. For the curved cell factor out any negative energy
    using its intercept and 1-Y_MIN. In the cusp only diagonal m=n>=0
    contributes, since integer-spin Fourier modes integrate at finite y.
    """
    counts = Counter(((a & LEFT_MASK).bit_count(), (a & RIGHT_MASK).bit_count()) for a in model.sectors)
    envelope = 0.
    negative = exp(2*pi*(1-Y_MIN))
    for (rl, rr), n in counts.items():
        envelope += n * (positive_chiral(20, rl, -.5, y0) * positive_chiral(44, rr, -1, Y_MIN)
                         + positive_chiral(20, rl, -.5, Y_MIN) * positive_chiral(44, rr, -1, y0))
    return (2/3)*negative*envelope * exp(-2*pi*(Y_MIN-y0)*cut)


def scan(model):
    rows = []
    for cut in (4, 8, 12, 16, 20):
        coefs = coefficients(model, cut)
        rows.append({"cut": cut, **coefficient_integral(coefs), "absolute_tail_bound": tail_bound(model, cut)})
    return coefs, rows
