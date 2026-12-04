"""Linearized massless two-graviton cut in the endpoint phase convention."""

from functools import lru_cache
from math import pi

import numpy as np
from scipy.special import eval_jacobi, eval_legendre
import sympy as sp

from dispersion import soft_dressing
from spectral import beta_int, harmonic

NAMES = ("g0", "g2", "g3", "g4")
DEGREES = (0, 2, 3, 4)


def basis(name, s, t):
    u = -s-t
    k = s*s+t*t+u*u
    return dict(g0=1, g2=k, g3=s*t*u, g4=k*k)[name]


@lru_cache(maxsize=None)
def coefficients(name, equal):
    """Expand the exact contact polynomial in Legendre or Jacobi waves."""
    y = sp.Symbol("y")
    polynomial = basis(name, 1, y-1)
    degree = DEGREES[NAMES.index(name)]
    result = []
    for n in range(degree+1):
        angular = sp.legendre(n, 2*y-1) if equal else sp.jacobi(n, 0, 8, 2*y-1)
        weight = 1 if equal else y**8
        moment = sp.Poly(polynomial*angular*weight, y).integrate()
        coefficient = (2*n+(1 if equal else 9))*(moment.eval(1) - moment.eval(0))
        result.append(coefficient)
    return tuple(result)


def endpoint_polynomial(name, x, opposite, equal):
    """Apply the finite Einstein Born eigenvalue to each contact wave."""
    z = 1+2*opposite/x
    degree = DEGREES[NAMES.index(name)]
    value = np.zeros_like(z)
    for n, cn in enumerate(coefficients(name, equal)):
        if not cn:
            continue
        if equal:
            angular = eval_legendre(n, z)
            finite = -2*harmonic(n)
        else:
            angular = eval_jacobi(n, 0, 8, z)
            finite = -harmonic(n)-harmonic(n+8)+(-1)**n*float(beta_int(8, n+1))
        value += float(cn)*finite*angular
    return x**degree*value


def matched(name, s, t, lam, resolution):
    """Crossed logarithmic reconstruction, modulo cut-free matching terms.

    The first channel invariant joins the equal-helicity legs. The other two
    channels have the same Jacobi polynomial with this first invariant as
    the t-like argument. The scale is shared across every channel.
    """
    u = -s-t
    ls, lt, lu = [np.log(-x/resolution**2) for x in (s, t, u)]
    p = basis(name, s, t)
    finite = (
        s*ls*endpoint_polynomial(name, s, t, True)
        + t*lt*endpoint_polynomial(name, t, s, False)
        + u*lu*endpoint_polynomial(name, u, s, False)
    )
    return -(lam/pi)*(p*(s*ls**2+t*lt**2+u*lu**2)/2+finite)


def local_running(name, s, t):
    """Analytic direction induced by a scale change of the finite remainder."""
    u = -s-t
    return (s*endpoint_polynomial(name,s,t,True)
            +t*endpoint_polynomial(name,t,s,False)
            +u*endpoint_polynomial(name,u,s,False))


def dressing(name, s, t, lam, resolution, mode):
    if mode == "soft":
        return basis(name, s, t)*soft_dressing(s, t, lam, resolution)
    if mode == "cut_matched":
        return matched(name, s, t, lam, resolution)
    raise ValueError(mode)


def partial_wave_map(lam):
    """Tree EFT a_J at s=1 in the ordered 16π convention, J=0,2,4."""
    return np.array([[lam*float(c[j])/(2*(2*j+1)) if j < len(c) else 0.
                      for c in (coefficients(name, True) for name in NAMES)]
                     for j in (0, 2, 4)])
