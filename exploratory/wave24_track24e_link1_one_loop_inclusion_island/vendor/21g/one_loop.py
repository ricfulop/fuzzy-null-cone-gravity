"""Validated continuum q/arc integrals for the projected 16C/T6 moment."""
from functools import lru_cache
from math import comb
from pathlib import Path
import sys

from flint import acb, arb, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent / "vendor/16c"))
from ircore import DEGREE, born_equal, born_opposite, wave_coefficients


def ball(q):
    return arb(fmpq(q.numerator, q.denominator))


@lru_cache
def waves(name, equal):
    out = []
    for n, c in enumerate(wave_coefficients(name, equal)):
        born = born_equal(n) if equal else born_opposite(n)
        if c * born:
            out.append((ball(c * born), tuple(comb(n, k) * comb(n + (0 if equal else 8), k)
                                                  for k in range(n + 1))))
    return out


def h_channel(name, x, other, equal):
    def jacobi(coeffs):
        n = len(coeffs) - 1
        return sum(c * (other / x) ** k * (1 + other / x) ** (n - k)
                   for k, c in enumerate(coeffs))
    return x ** DEGREE[name] * sum(c * jacobi(coefs) for c, coefs in waves(name, equal))


def amplitude(name, s, q, analytic):
    """Raw loops per lambda; see n8_identity.py for the hard part."""
    t = -q
    u = q - s
    pi = arb.pi()
    i = acb(0, 1)
    ls = (-i * s).log(analytic=analytic) - i * pi / 2
    lt = q.log(analytic=analytic)
    lu = (i * u).log(analytic=analytic) + i * pi / 2
    shift = 2 * (arb(1) / 100).log()

    if name == "source":
        soft = 2 * (u * (lt-shift) * (ls-shift) + t * (ls-shift) * (lu-shift)
                    + s * (lt-shift) * (lu-shift)) / (s * t * u)
        return soft / (2 * pi)

    ls, lt, lu = ls-shift, lt-shift, lu-shift
    square_sum = s*s + t*t + u*u
    contact = {"g0": 1, "g2": square_sum, "g3": s*t*u, "g4": square_sum**2}[name]
    fin = (s*ls*h_channel(name, s, t, True) + t*lt*h_channel(name, t, s, False)
           + u*lu*h_channel(name, u, s, False))
    return -(contact*(s*ls**2 + t*lt**2 + u*lu**2)/2 + fin) / pi


def integrate(name, a, b, tol):
    """Nested complex Arb quadrature with real projection at the end."""
    qa, length = ball(a), ball(b-a)
    i = acb(0, 1)
    pi = arb.pi()

    def outer(y, outer_analytic):
        q = qa + length * y
        total = acb(0)
        for phase in (1, i):
            def inner(v, inner_analytic):
                rot = phase * (1+i*v)/(1-i*v)
                radius = (1-q/2)*rot
                s = q/2 + radius
                return (2*radius/(pi*(1+v*v)) / s *
                        amplitude(name, s, q, inner_analytic or outer_analytic))
            total += acb.integral(inner, 0, 1, abs_tol=tol, rel_tol=tol,
                                  eval_limit=1200, depth_limit=22)
        return 30*y*y*(1-y)**2*total

    return acb.integral(outer, 0, 1, abs_tol=tol, rel_tol=tol,
                        eval_limit=3000, depth_limit=25).real
