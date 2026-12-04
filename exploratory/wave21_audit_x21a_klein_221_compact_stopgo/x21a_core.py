"""Shared exact geometry for Audit X21A (independent of Track 21A's code).

Conventions (stated once, used everywhere):
  * S = P1_u x P1_v embedded in P3 by the Segre map
        X00 = u0 v0, X01 = u0 v1, X10 = u1 v0, X11 = u1 v1,  w = X00 X11 - X01 X10.
  * A divisor class (a, b) means O_S(a, b): degree a in u and degree b in v.
    The intersection form is (a, b).(c, d) = a d + b c.
  * A Z2 base action is (eu, ev) with U = diag(1, eu) on (u0, u1) and
    V = diag(1, ev) on (v0, v1).  The natural character of the monomial
    u0^(a-i) u1^i v0^(b-j) v1^j is eu^i ev^j.  Even total degree bundles have a
    canonical linearization; odd ones use this fixed lift.
  * Tate model:  A1 = b5, A2 = w b4, A3 = w^2 b3, A4 = w^3 b2, A6 = w^5 b0.
"""

import random
from itertools import product

from sympy import Poly, Rational, ZZ, QQ, expand, symbols

u0, u1, v0, v1 = symbols("u0 u1 v0 v1")
s, w = symbols("s w")
GENS = (u0, u1, v0, v1)

C1 = (2, 2)            # c1(S)
NS = (2, 2)            # normal bundle O(2)|_S
ETA = (14, 14)         # eta = 6 c1 - t, t = -c1(N_S)
FY = (-1, 1)           # generator of ker(i_*), oriented as in 21A
NAMES = ("a1", "a2", "a3", "a4", "a5", "a6", "a7", "a8", "c")


def add(*xs):
    return tuple(sum(t) for t in zip(*xs))


def sc(k, x):
    return tuple(k * t for t in x)


def dot(x, y):
    return x[0] * y[1] + x[1] * y[0]


def bundle_classes(chi1, chi2):
    """Eq. (3.11) and (3.13) of 1512.09148."""
    return {
        "a1": add(chi1, sc(-2, C1)), "a2": add(chi1, sc(-1, C1)), "a3": chi1,
        "a4": add(chi2, sc(-2, C1)), "a5": add(chi2, sc(-1, C1)), "a6": chi2,
        "a7": add(ETA, sc(-1, C1), sc(-1, chi1), sc(-1, chi2)),
        "a8": add(ETA, sc(-1, chi1), sc(-1, chi2)),
        "c": add(sc(2, chi1), sc(-1, ETA)),
    }


def curve_classes(chi1, chi2):
    """Table 3 of 1512.09148, recomputed from the defining equations."""
    B = bundle_classes(chi1, chi2)
    return {
        "10_1": B["a1"], "10_3": B["a4"], "10_5": B["a7"],
        "5_1": add(B["a6"], B["a7"]),
        "5_13": sc(2, B["a1"]),
        "5_15": B["a1"],
        "5_35": add(B["a6"], sc(2, B["a7"])),
        "5_3": B["a5"],
    }


def cover_data(a1, a4, a5, a6, a7, a8, c):
    """2+2+1 cover with the traceless ansatz (3.12); returns b_k, curves, a2, a3."""
    A = expand(a6 * a7 + a5 * a8)
    a2 = expand(-c * A)
    a3 = expand(c * a6 * a8)
    C = expand((a1 + a2 * s + a3 * s**2) * (a4 + a5 * s + a6 * s**2) * (a7 + a8 * s))
    P = Poly(C, s)
    b = {k: expand(P.coeff_monomial(s**(5 - k))) for k in range(6)}
    D = expand(a6 * a7**2 + a8 * (a5 * a7 + a4 * a8))
    curves = {
        "10_1": a1, "10_3": a4, "10_5": a7,
        "5_1": A,
        "5_13": expand(a1**2 - a1 * (a5 * a7 + 2 * a4 * a8) * c + a4 * D * c**2),
        "5_15": expand(a1 - a5 * a7 * c),
        "5_35": D,
        "5_3": a5,
    }
    return b, curves, a2, a3


def P5(b):
    return expand(b[3]**2 * b[4] - b[2] * b[3] * b[5] + b[0] * b[5]**2)


def monomials(a, b):
    return [(i, j) for i in range(a + 1) for j in range(b + 1)]


def mono(i, j, a, b):
    return u0**(a - i) * u1**i * v0**(b - j) * v1**j


def natural_char(i, j, eu, ev):
    return (eu**i) * (ev**j)


def eigen_dim(a, b, eu, ev, chi):
    return sum(1 for i, j in monomials(a, b) if natural_char(i, j, eu, ev) == chi)


def random_eigen_section(a, b, eu, ev, chi, rng, lo=-6, hi=6):
    terms = []
    for i, j in monomials(a, b):
        if natural_char(i, j, eu, ev) == chi:
            coeff = 0
            while coeff == 0:
                coeff = rng.randint(lo, hi)
            terms.append(coeff * mono(i, j, a, b))
    if not terms:
        return None
    return expand(sum(terms))


def act(poly, eu, ev):
    """Pull back a bihomogeneous polynomial by (u1, v1) -> (eu u1, ev v1)."""
    return expand(poly.subs({u1: eu * u1, v1: ev * v1}, simultaneous=True))


def character(poly, eu, ev):
    """Return +1 or -1 if poly is an eigenvector, else 0."""
    image = act(poly, eu, ev)
    if expand(image - poly) == 0:
        return 1
    if expand(image + poly) == 0:
        return -1
    return 0


def tate_fgdelta(B0, B2, B3, B4, B5, W):
    """Weierstrass f, g and Delta of the Tate model with leading sections B_k."""
    A1, A2, A3, A4, A6 = B5, W * B4, W**2 * B3, W**3 * B2, W**5 * B0
    beta2 = A1**2 + 4 * A2
    beta4 = A1 * A3 + 2 * A4
    beta6 = A3**2 + 4 * A6
    beta8 = (beta2 * beta6 - beta4**2) / 4
    f = -beta2**2 / 48 + beta4 / 2
    g = beta2**3 / 864 - beta2 * beta4 / 24 + beta6 / 4
    delta = -beta2**2 * beta8 - 8 * beta4**3 - 27 * beta6**2 + 9 * beta2 * beta4 * beta6
    return expand(f), expand(g), expand(delta)


def rng_for(seed):
    return random.Random(seed)


# Lift types of a holomorphic Z2 on (P3, S) preserving F_Y.  Each entry gives the
# base action, the fibre scaling lambda, and the natural characters (mu1, mu2, mu3)
# of the three cover factors with a7 = v0 (so mu3 = +1).  rho = lambda * p(w) is the
# induced scaling of the spectral coordinate s.  See probe4_cr2.py for the derivation.
LIFT_TYPES = {
    "A": {"eu": -1, "ev": 1, "lam": 1},
    "B": {"eu": -1, "ev": 1, "lam": -1},
    "C": {"eu": -1, "ev": -1, "lam": -1},
    "D": {"eu": -1, "ev": -1, "lam": 1},
}


def lift_characters(eu, ev, lam):
    """Natural characters of (a1..a8, c) for a diagonal lift with a4 = const, a7 = v0."""
    pw = eu * ev
    rho = lam * pw
    mu2, mu3 = 1, 1
    mu1 = lam * mu2 * mu3
    chars = {
        "a1": mu1, "a2": mu1 * rho, "a3": mu1,
        "a4": mu2, "a5": mu2 * rho, "a6": mu2,
        "a7": mu3, "a8": mu3 * rho,
        "c": lam * rho,
    }
    return chars, pw, rho


def tuple_int(t):
    return [int(x) for x in t]


__all__ = [name for name in dir() if not name.startswith("_")] + ["product", "Rational", "ZZ", "QQ"]
