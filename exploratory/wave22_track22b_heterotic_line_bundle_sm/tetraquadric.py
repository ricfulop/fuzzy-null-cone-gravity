"""The tetraquadric X = [P1 P1 P1 P1 | 2 2 2 2] (CICY 7862) and its freely acting Z2 x Z2.

Gamma generators act simultaneously on the homogeneous coordinates (x_{i0}, x_{i1}) of every P1:
  g1 = diag(1, -1)            (x0 -> x0, x1 -> -x1)
  g2 = [[0, 1], [1, 0]]       (x0 <-> x1)
as in Buchbinder-Constantin-Lukas arXiv:1404.2767 Eq. (5.1).  On O(k) with sum(k) even the
induced linear action is a genuine Z2 x Z2 representation (the generating matrices anticommute
on each factor, so their commutator acts by (-1)^{sum k}).  Characters are labelled (p, q) with
chi_{(p,q)}(g1^a g2^b) = (-1)^{pa+qb}, as in 1404.2767 Section 5.1.
"""
from __future__ import annotations

import random
from itertools import product

from ambient import AmbientGroup, act_on_basis
from koszul import EquivariantData, hypersurface_cohomology

DIMS = (1, 1, 1, 1)
NORMAL = (2, 2, 2, 2)
ORDER = 4

ID1 = ((0, 1), (1, 1))
G1 = ((0, 1), (1, -1))        # diag(1,-1)
G2 = ((1, 0), (1, 1))         # swap


def _compose(a, b):
    """Substitution composite: first apply b then a (x -> M_a M_b x) for monomial matrices.

    A factor element (perm, scal) means x_j -> scal[j] * x_{perm[j]}, i.e. matrix M with
    M[j][perm[j]] = scal[j].  Product M_a M_b has (M_a M_b)[j][l] = sum_m M_a[j][m] M_b[m][l].
    """
    perm_a, scal_a = a
    perm_b, scal_b = b
    n = len(perm_a)
    perm = [0] * n
    scal = [0] * n
    for j in range(n):
        m = perm_a[j]
        perm[j] = perm_b[m]
        scal[j] = scal_a[j] * scal_b[m]
    return (tuple(perm), tuple(scal))


G12 = _compose(G1, G2)


def gamma_elements():
    """Group elements [e, g1, g2, g1g2], each acting identically on the four P1 factors."""
    return [[ID1] * 4, [G1] * 4, [G2] * 4, [G12] * 4]


CHARACTERS = {
    (0, 0): [1, 1, 1, 1],
    (1, 0): [1, -1, 1, -1],
    (0, 1): [1, 1, -1, -1],
    (1, 1): [1, -1, -1, 1],
}


def gamma_data(twist=(0, 0)):
    """EquivariantData for Gamma; twist = character multiplying the natural linearization."""
    els = gamma_elements()
    chars = {}
    tw = CHARACTERS[twist]
    for lab, vals in CHARACTERS.items():
        # the twisted representation rho' = tw * rho; isotypic(rho', chi) = isotypic(rho, chi*tw)
        chars[lab] = [v * t for v, t in zip(vals, tw)]
    return EquivariantData(els, chars)


def char_mult(a, b):
    return ((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)


def all_monomials(degree_per_factor):
    """Monomials of multidegree d on (P1)^4 as tuples of per-factor exponent tuples."""
    per = [[(d - i, i) for i in range(d + 1)] for d in degree_per_factor]
    return list(product(*per))


def invariant_polynomial_basis():
    """Basis of Gamma-invariant polynomials of multidegree (2,2,2,2) (orbit sums with signs)."""
    grp = AmbientGroup(DIMS, NORMAL)
    eq = gamma_data()
    mats = [act_on_basis(g, grp) for g in eq.elements]
    basis = []
    seen = set()
    for j in range(grp.dim):
        v = [0] * grp.dim
        for m in mats:
            for i in range(grp.dim):
                v[i] += m[i][j]
        if any(v):
            key = tuple(v)
            if key in seen or tuple(-x for x in v) in seen:
                continue
            seen.add(key)
            basis.append(v)
    return grp, basis


def random_invariant_poly(seed, bound=50):
    """Generic Gamma-invariant tetraquadric with integer coefficients (deterministic seed)."""
    grp, basis = invariant_polynomial_basis()
    rng = random.Random(seed)
    coeffs = [rng.randint(-bound, bound) or 1 for _ in basis]
    poly = {}
    for c, v in zip(coeffs, basis):
        for i, x in enumerate(v):
            if x:
                mono = grp.basis[i]
                poly[mono] = poly.get(mono, 0) + c * x
    poly = {m: c for m, c in poly.items() if c}
    return poly, coeffs


def sum_even(k):
    return sum(k) % 2 == 0


def line_cohomology(k, poly, twist=(0, 0), exact=True, prime=None):
    """Gamma-equivariant cohomology of O_X(k) with the natural linearization times `twist`."""
    if not sum_even(k):
        raise ValueError("O(k) with odd total degree is not Gamma-equivariant")
    kwargs = {"exact": exact}
    if prime is not None:
        kwargs["prime"] = prime
    return hypersurface_cohomology(DIMS, NORMAL, k, poly, eq=gamma_data(twist), **kwargs)


def euler_char(k):
    """HRR on the tetraquadric: chi(O(k)) = (1/6) k^3 + (1/12) c2.k = 2 e3(k) + 2 e1(k)."""
    e1 = sum(k)
    e3 = 0
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(b + 1, 4):
                e3 += k[a] * k[b] * k[c]
    return 2 * e3 + 2 * e1
