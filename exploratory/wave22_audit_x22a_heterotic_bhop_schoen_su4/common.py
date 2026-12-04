"""Shared exact arithmetic for Audit X22A (independent of the audited 22A code).

Characters of G = Z3 x Z3 are pairs (a, b) meaning chi1^a chi2^b, in the
labelling of hep-th/0512177v3 (Eqs. 17, 18, 23, 24, 27, 28).
"""
from collections import Counter
from fractions import Fraction
from itertools import product

CHARS = tuple(product(range(3), repeat=2))


def cadd(*chars):
    return (sum(c[0] for c in chars) % 3, sum(c[1] for c in chars) % 3)


def cneg(c):
    return ((-c[0]) % 3, (-c[1]) % 3)


def cscale(k, c):
    return ((k * c[0]) % 3, (k * c[1]) % 3)


def as_list(module):
    return [module.get(c, 0) for c in CHARS]


# ---------------------------------------------------------------------------
# Equivariant line-bundle cohomology on the common base P^1.
# g1 rotates the base, g2 acts trivially on it.  O(d) is linearized so that the
# Cech monomial x0^(d-j) x1^j carries character twist + j*(1,0); H^1 of O(d),
# d <= -2, is spanned by x0^(-p) x1^(-q), p,q >= 1, p+q = -d, character
# twist - q*(1,0).  A global inversion of this convention inverts every
# character and leaves all self-conjugate modules below unchanged.
# ---------------------------------------------------------------------------
BASE_WEIGHT = (1, 0)


def p1_h0(d, twist=(0, 0)):
    return Counter(cadd(twist, cscale(j, BASE_WEIGHT)) for j in range(d + 1)) if d >= 0 else Counter()


def p1_h1(d, twist=(0, 0)):
    if d > -2:
        return Counter()
    return Counter(cadd(twist, cscale(-q, BASE_WEIGHT)) for q in range(1, -d))


def bundle_cohomology(summands):
    """summands: list of (degree, character).  Returns (H0, H1) Counters."""
    h0, h1 = Counter(), Counter()
    for d, c in summands:
        h0.update(p1_h0(d, c))
        h1.update(p1_h1(d, c))
    return h0, h1


def tensor(first, second):
    return [(d1 + d2, cadd(c1, c2)) for (d1, c1), (d2, c2) in product(first, second)]


def dims(summands):
    """Plain (non-equivariant) h0, h1 of a sum of O(d) on P^1."""
    h0 = sum(d + 1 for d, _ in summands if d >= 0)
    h1 = sum(-d - 1 for d, _ in summands if d <= -2)
    return h0, h1


# ---------------------------------------------------------------------------
# Invariant intersection ring of the Schoen cover X~ = B1 x_P1 B2.
# Basis (tau1, tau2, phi).  Nonzero triple numbers (hep-th/0602073v1 Eq. 34
# reproduces them): tau1^2 tau2 = tau1 tau2^2 = 3, tau1 tau2 phi = 9.
# ---------------------------------------------------------------------------
def triple(u, v, w):
    table = {(0, 0, 1): 3, (0, 1, 1): 3, (0, 1, 2): 9}
    total = 0
    for i, j, k in product(range(3), repeat=3):
        key = tuple(sorted((i, j, k)))
        if key in table:
            total += u[i] * v[j] * w[k] * table[key]
    return total


def curve_pairing(quadratic, divisor):
    """quadratic: dict {(i,j): coeff} for sum coeff * D_i D_j (i<=j)."""
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    return sum(coef * triple(basis[i], basis[j], divisor) for (i, j), coef in quadratic.items())


def slope_printed_eq34(a, x):
    """hep-th/0602073v1 Eq. (34) exactly as printed: 3(x1 x2 + 6y)(a1 x2 + a2 x1) + x1 x2(3a1 + 3a2 + 18b).
    It is cubic in the Kahler parameters, so it cannot be a slope (a published typo)."""
    a1, a2, b = a
    x1, x2, y = x
    return 3 * (x1 * x2 + 6 * y) * (a1 * x2 + a2 * x1) + x1 * x2 * (3 * a1 + 3 * a2 + 18 * b)


def slope_corrected_eq34(a, x):
    """Eq. (34) with x1 x2 -> x1 + x2 in the first factor; reproduces every expanded line of Eq. (35)."""
    a1, a2, b = a
    x1, x2, y = x
    return 3 * (x1 + x2 + 6 * y) * (a1 * x2 + a2 * x1) + x1 * x2 * (3 * a1 + 3 * a2 + 18 * b)


# hep-th/0602073v1 Eq. (35), each wall's expanded slope as printed, as coefficients of
# (x1^2, x2^2, x1 x2, y x1, y x2).
EQ35_EXPANDED = {
    (-1, -2, 2): (-6, -3, 18, -36, -18),
    (2, -2, -1): (-6, 6, -18, -36, 36),
    (2, -5, 1): (-15, 6, 0, -90, 36),
    (-4, 1, 2): (3, -12, 18, 18, -72),
    (-1, 1, -1): (3, -3, -18, 18, -18),
    (-2, 2, 0): (6, -6, 0, 36, -36),
    (-2, -1, 2): (-3, -6, 18, -18, -36),
    (1, -4, 2): (-12, 3, 18, -72, 18),
    (1, -1, -1): (-3, 3, -18, -18, 18),
}


def eq35_value(wall, x):
    c = EQ35_EXPANDED[wall]
    x1, x2, y = x
    return c[0] * x1 * x1 + c[1] * x2 * x2 + c[2] * x1 * x2 + c[3] * y * x1 + c[4] * y * x2


def frac(v):
    return v if isinstance(v, Fraction) else Fraction(v)
