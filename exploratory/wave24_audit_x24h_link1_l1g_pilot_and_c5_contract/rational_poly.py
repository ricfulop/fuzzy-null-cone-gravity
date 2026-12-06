"""Exact univariate rational-function residues (own code, Fractions only).

A rational function is numerator / prod (x - r)^m with polynomial numerator
given as a coefficient list (lowest degree first).  Residues come from exact
Taylor division around each pole; the residue at infinity from the
Laurent coefficient of 1/x.
"""

from fractions import Fraction as F
from math import comb


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(n)]


def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def pscale(a, c):
    return [c * x for x in a]


def ppow(a, n):
    out = [F(1)]
    for _ in range(n):
        out = pmul(out, a)
    return out


def peval(a, x):
    total = F(0)
    for c in reversed(a):
        total = total * x + c
    return total


def shift(a, r):
    """Coefficients of a(r + e) in powers of e."""
    out = [F(0)] * len(a)
    for k, c in enumerate(a):
        for j in range(k + 1):
            out[j] += c * comb(k, j) * r ** (k - j)
    return out


def series_div(num, den, order):
    """First `order` Taylor coefficients of num/den (den[0] != 0)."""
    if den[0] == 0:
        raise ZeroDivisionError('series denominator vanishes at the expansion point')
    out = []
    num = list(num) + [F(0)] * order
    for k in range(order):
        c = num[k] - sum(out[j] * (den[k - j] if k - j < len(den) else F(0)) for j in range(k))
        out.append(c / den[0])
    return out


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def residues(num, poles):
    """Residues of num(x)/prod(x-r)^m at each pole, poles = {r: m}."""
    result = {}
    for r, m in poles.items():
        rest = [F(1)]
        for r2, m2 in poles.items():
            if r2 != r:
                rest = pmul(rest, ppow([-F(r2), F(1)], m2))
        coeffs = series_div(shift(num, F(r)), shift(rest, F(r)), m)
        result[r] = coeffs[m - 1]
    return result


def residue_at_infinity(num, poles):
    """-(coefficient of 1/x) in the large-x expansion of num/prod(x-r)^m."""
    num = trim(num)
    den = [F(1)]
    for r, m in poles.items():
        den = pmul(den, ppow([-F(r), F(1)], m))
    dn, dd = len(num) - 1, len(den) - 1
    # num/den = y^(dd-dn) N(y)/D(y), y = 1/x, with reversed coefficient lists;
    # the x^-1 coefficient is the y^(1+dn-dd) coefficient of N/D.
    index = 1 + dn - dd
    if index < 0:
        return F(0)
    coeffs = series_div(list(reversed(num)), list(reversed(den)), index + 1)
    return -coeffs[index]


def taylor(poly_in_z, power):
    return poly_in_z[power] if power < len(poly_in_z) else F(0)
