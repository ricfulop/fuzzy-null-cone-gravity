"""Auditor's own exact Wigner 3j(000) and 6j symbols (Racah formulas, integer arithmetic).

Written for Audit X19E without reading or importing 19E's racah.py, sympy.physics.wigner
or Paper II's fuzzy_scaling_resolution.py. Every symbol is returned as an exact pair
(sign, square) with square a Fraction, so that value = sign * sqrt(square).
Arguments of sixj_sq are doubled angular momenta (2j), so half-integers are allowed.
"""

from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt


@lru_cache(maxsize=None)
def _fact(n):
    if n < 0:
        raise ValueError("negative factorial")
    return factorial(n)


def _triangle_ok(a2, b2, c2):
    """Doubled arguments: |a-b| <= c <= a+b and a+b+c integer."""
    if (a2 + b2 + c2) % 2:
        return False
    return abs(a2 - b2) <= c2 <= a2 + b2


def _delta_sq(a2, b2, c2):
    """Square of the Racah triangle coefficient Delta(abc), doubled arguments."""
    x = (a2 + b2 - c2) // 2
    y = (a2 - b2 + c2) // 2
    z = (-a2 + b2 + c2) // 2
    w = (a2 + b2 + c2) // 2 + 1
    return Fraction(_fact(x) * _fact(y) * _fact(z), _fact(w))


@lru_cache(maxsize=None)
def sixj_sq(a2, b2, c2, d2, e2, f2):
    """{a b c; d e f} as (sign, square) with doubled integer arguments.

    Racah: Delta(abc)Delta(aef)Delta(dbf)Delta(dec) times
    sum_t (-1)^t (t+1)! / [(t-a-b-c)!(t-a-e-f)!(t-d-b-f)!(t-d-e-c)!
                          (a+b+d+e-t)!(a+c+d+f-t)!(b+c+e+f-t)!].
    """
    for tri in ((a2, b2, c2), (a2, e2, f2), (d2, b2, f2), (d2, e2, c2)):
        if not _triangle_ok(*tri):
            return 0, Fraction(0)
    pre = (_delta_sq(a2, b2, c2) * _delta_sq(a2, e2, f2)
           * _delta_sq(d2, b2, f2) * _delta_sq(d2, e2, c2))
    s1 = (a2 + b2 + c2) // 2
    s2 = (a2 + e2 + f2) // 2
    s3 = (d2 + b2 + f2) // 2
    s4 = (d2 + e2 + c2) // 2
    u1 = (a2 + b2 + d2 + e2) // 2
    u2 = (a2 + c2 + d2 + f2) // 2
    u3 = (b2 + c2 + e2 + f2) // 2
    total = 0
    for t in range(max(s1, s2, s3, s4), min(u1, u2, u3) + 1):
        num = (-1) ** t * _fact(t + 1)
        den = (_fact(t - s1) * _fact(t - s2) * _fact(t - s3) * _fact(t - s4)
               * _fact(u1 - t) * _fact(u2 - t) * _fact(u3 - t))
        total += Fraction(num, den)
    if total == 0:
        return 0, Fraction(0)
    sign = 1 if total > 0 else -1
    return sign, pre * total * total


@lru_cache(maxsize=None)
def threej000_sq(j1, j2, j3):
    """(j1 j2 j3; 0 0 0) for integer j as (sign, square). Zero unless J even."""
    big = j1 + j2 + j3
    if big % 2 or not (abs(j1 - j2) <= j3 <= j1 + j2):
        return 0, Fraction(0)
    g = big // 2
    square = Fraction(_fact(big - 2 * j1) * _fact(big - 2 * j2) * _fact(big - 2 * j3),
                      _fact(big + 1))
    ratio = Fraction(_fact(g), _fact(g - j1) * _fact(g - j2) * _fact(g - j3))
    sign = -1 if g % 2 else 1
    return sign, square * ratio * ratio


def exact_sqrt_float(square):
    """Correctly rounded float of sqrt(Fraction) via integer square roots."""
    if square == 0:
        return 0.0
    shift = 200
    num = square.numerator << (2 * shift)
    root = Fraction(isqrt(num // square.denominator), 1 << shift)
    return float(root)


def signed_value(pair):
    sign, square = pair
    return sign * exact_sqrt_float(square)
