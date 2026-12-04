"""Line-bundle cohomology on a product of projective spaces A = P^{n_1} x ... x P^{n_m}.

Bott's formula (the Borel-Weil-Bott theorem for P^n) with explicit representatives:
  H^0(P^n, O(d))  for d >= 0      : monomials x^b, b_j >= 0, sum b = d
  H^n(P^n, O(d))  for d <= -n-1   : Cech/local-cohomology classes x^{-a}, a_j >= 1, sum a = -d
  all other groups vanish.
Kunneth gives H^q(A, O(k)) as the tensor product, q = sum of factor degrees.

Module structure (multiplication by polynomials) acts factorwise:
  x^c . x^b = x^{b+c} on H^0-type factors,
  x^c . x^{-a} = x^{c-a} if every exponent stays <= -1, else 0, on H^n-type factors.

Group action by monomial substitutions x_j -> c_j x_{sigma(j)} (c_j = +-1) on every factor:
  polynomial monomial  x^b    -> prod c_j^{b_j} x^{sigma(b)}
  Laurent class        x^{-a} -> sgn(sigma) prod c_j^{a_j} x^{-sigma(a)}
The sgn(sigma) is the transformation law of generalized fractions [1/(f_0,...,f_n)]
(equivalently H^n(P^n, O(-n-1)) = det V as a GL(V)-module), and is what makes
Serre duality and the holomorphic Lefschetz (free action) checks close.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import product


def compositions(total, parts, minimum):
    """All tuples of `parts` integers >= minimum summing to total."""
    if parts == 0:
        if total == 0:
            yield ()
        return
    if parts == 1:
        if total >= minimum:
            yield (total,)
        return
    for first in range(minimum, total - minimum * (parts - 1) + 1):
        for rest in compositions(total - first, parts - 1, minimum):
            yield (first,) + rest


@lru_cache(maxsize=None)
def factor_basis(n, d):
    """(type, list of exponent tuples) for H^*(P^n, O(d)); type 0, n, or None (zero)."""
    if d >= 0:
        return 0, tuple(compositions(d, n + 1, 0))
    if d <= -n - 1:
        return n, tuple(tuple(-x for x in c) for c in compositions(-d, n + 1, 1))
    return None, ()


def h_factor(n, d):
    t, b = factor_basis(n, d)
    return (t, len(b))


class AmbientGroup:
    """H^*(A, O(k)) with explicit basis, graded by the set of H^n-type factors."""

    def __init__(self, dims, k):
        self.dims = tuple(dims)
        self.k = tuple(k)
        types = []
        bases = []
        for n, d in zip(self.dims, self.k):
            t, b = factor_basis(n, d)
            types.append(t)
            bases.append(b)
        if any(t is None for t in types):
            self.q = None
            self.types = None
            self.basis = []
        else:
            self.types = tuple(types)
            self.q = sum(types)
            self.basis = list(product(*bases))
        self.index = {e: i for i, e in enumerate(self.basis)}

    @property
    def dim(self):
        return len(self.basis)

    def stype(self):
        """Tuple of booleans: which factors are H^n-type (None if the group vanishes)."""
        if self.types is None:
            return None
        return tuple(t > 0 for t in self.types)


def multiplication_matrix(src, tgt, poly):
    """Matrix (rows = tgt basis, cols = src basis) of multiplication by poly.

    poly: dict mapping monomial (tuple of per-factor exponent tuples) -> integer coefficient.
    Returns None when the map is zero for degree/type reasons.
    """
    if src.dim == 0 or tgt.dim == 0:
        return None
    if src.types != tgt.types:
        return None  # module maps preserve the H^0/H^n type of every factor
    mat = [[0] * src.dim for _ in range(tgt.dim)]
    for j, e in enumerate(src.basis):
        for mono, c in poly.items():
            new = []
            ok = True
            for t, ei, mi in zip(src.types, e, mono):
                s = tuple(a + b for a, b in zip(ei, mi))
                if t > 0 and any(x >= 0 for x in s):
                    ok = False
                    break
                new.append(s)
            if not ok:
                continue
            i = tgt.index.get(tuple(new))
            if i is None:
                raise ValueError("multiplication left the target basis")
            mat[i][j] += c
    return mat


def perm_sign(perm):
    sign = 1
    seen = [False] * len(perm)
    for i in range(len(perm)):
        if not seen[i]:
            j = i
            length = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                length += 1
            if length % 2 == 0:
                sign = -sign
    return sign


def act_on_basis(group_elem, grp):
    """Signed-permutation matrix of a monomial group element on the basis of grp.

    group_elem: list over factors of (perm, scal) with x_j -> scal[j] * x_{perm[j]}.
    Returns matrix rows=cols=grp.dim (integers).
    """
    dim = grp.dim
    mat = [[0] * dim for _ in range(dim)]
    for j, e in enumerate(grp.basis):
        coeff = 1
        new = []
        for (perm, scal), t, ei in zip(group_elem, grp.types, e):
            ne = [0] * len(ei)
            for idx, x in enumerate(ei):
                ne[perm[idx]] = x
                if scal[idx] == -1 and (abs(x) % 2 == 1):
                    coeff = -coeff
            if t > 0:
                coeff *= perm_sign(perm)
            new.append(tuple(ne))
        i = grp.index[tuple(new)]
        mat[i][j] += coeff
    return mat
