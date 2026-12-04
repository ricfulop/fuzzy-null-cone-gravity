"""Pure-Python exact lattice algebra for the divisor-product lattice L (no Sage).

PROVENANCE: hermite_basis, in_span and smith_invariants are copied from Audit
X17A, commit 1ab4db9, exploratory/wave17_audit_x17a_matter_parity_p3/verify.py
(Hermite basis first, then a smallest-pivot Smith reduction).  Everything else
(discriminant group, glue and constraint subgroups) is written for Track 18B.

Conventions.  L is the Z-span of the 21 products p_i of (H, x, y, e1, f1, f2)
restricted to Y.  A class u in L (x) Q is represented by its pairing vector
pi(u) = (u . p_i)_i in Q^21.  The map p_i -> row i of the Gram matrix identifies
L with the Z-span R of the Gram rows; u is in L iff pi(u) is in R, u is in the
dual L* iff pi(u) is integral.  An integral surface S of Y has an integral
pairing vector pi(S); its orthogonal projection to L (x) Q is the element with
the same pairing vector.  Pairing of two elements: u.u' = a . pi(u') where a
solves Gram a = pi(u).
"""
from fractions import Fraction as Fr
from math import gcd


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matvec(m, v):
    return [dot(r, v) for r in m]


def hermite_basis(vectors):
    """Row-style Hermite basis (echelon, integer) of the Z-span of integer vectors."""
    basis = []
    work = [list(map(int, v)) for v in vectors if any(v)]
    n = len(work[0]) if work else 0
    col = 0
    while work and col < n:
        nz = [v for v in work if v[col]]
        if not nz:
            col += 1
            continue
        while len([v for v in work if v[col]]) > 1:
            nz = sorted((v for v in work if v[col]), key=lambda v: abs(v[col]))
            piv = nz[0]
            for v in nz[1:]:
                q = v[col] // piv[col]
                for k in range(n):
                    v[k] -= q * piv[k]
            work = [v for v in work if any(v)]
        piv = next(v for v in work if v[col])
        if piv[col] < 0:
            piv = [-x for x in piv]
        work = [v for v in work if v[col] == 0 and v is not piv]
        work = [v for v in work if any(v)]
        basis.append((col, piv))
        col += 1
    return basis


def in_span(basis, target):
    """Is the integer vector target in the Z-span given by hermite_basis?"""
    t = list(target)
    for col, piv in basis:
        if t[col] % piv[col]:
            return False
        q = t[col] // piv[col]
        t = [a - q * b for a, b in zip(t, piv)]
    return not any(t)


def smith_invariants(mat):
    """Nonzero invariant factors of an integer matrix (Hermite basis first)."""
    a = [list(v) for _, v in hermite_basis([list(map(int, r)) for r in mat])]
    if not a:
        return []
    m, n = len(a), len(a[0])
    inv = []
    for t in range(min(m, n)):
        while True:
            cand = [(abs(a[i][j]), i, j) for i in range(t, m) for j in range(t, n) if a[i][j]]
            if not cand:
                return inv
            _, i, j = min(cand)
            a[t], a[i] = a[i], a[t]
            for r in a:
                r[t], r[j] = r[j], r[t]
            p = a[t][t]
            done = True
            for i in range(t + 1, m):
                q = a[i][t] // p
                if q:
                    a[i] = [x - q * y for x, y in zip(a[i], a[t])]
                done = done and a[i][t] == 0
            for j in range(t + 1, n):
                q = a[t][j] // p
                if q:
                    for r in a:
                        r[j] -= q * r[t]
                done = done and a[t][j] == 0
            if not done:
                continue
            bad = next((i for i in range(t + 1, m) for j in range(t + 1, n) if a[i][j] % p), None)
            if bad is None:
                break
            a[t] = [x + y for x, y in zip(a[t], a[bad])]
        inv.append(abs(a[t][t]))
    return inv


def rank_q(mat):
    m = [[Fr(x) for x in r] for r in mat]
    r = 0
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c] / m[r][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
    return r


def solve_q(gram, rhs):
    """One rational solution a of gram a = rhs (consistent system)."""
    n = len(gram)
    aug = [[Fr(x) for x in r] + [Fr(y)] for r, y in zip(gram, rhs)]
    piv_cols = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, n) if aug[i][c]), None)
        if p is None:
            continue
        aug[r], aug[p] = aug[p], aug[r]
        aug[r] = [x / aug[r][c] for x in aug[r]]
        for i in range(n):
            if i != r and aug[i][c]:
                f = aug[i][c]
                aug[i] = [x - f * y for x, y in zip(aug[i], aug[r])]
        piv_cols.append(c)
        r += 1
    assert all(not aug[i][n] for i in range(r, n)), "inconsistent"
    sol = [Fr(0)] * n
    for i, c in enumerate(piv_cols):
        sol[c] = aug[i][n]
    return sol


def lcm(a, b):
    return a * b // gcd(a, b)


class Lattice:
    """L (x) Q with elements stored as pairing vectors pi(u) in Q^21."""

    def __init__(self, gram):
        self.gram = [[int(a) for a in r] for r in gram]
        self.n = len(gram)
        self.R = hermite_basis([list(r) for r in self.gram])
        self.rank = len(self.R)

    def contains(self, pv):
        """u in L ?  (pv = pi(u) rational)"""
        if any(Fr(v).denominator != 1 for v in pv):
            return False
        return in_span(self.R, [int(v) for v in pv])

    def order(self, pv, bound=100000):
        den = 1
        for v in pv:
            den = lcm(den, Fr(v).denominator)
        for k in range(1, bound + 1):
            if self.contains([k * Fr(v) for v in pv]):
                return k
        raise RuntimeError("order bound exceeded")

    def coeffs(self, pv):
        return solve_q(self.gram, [Fr(v) for v in pv])

    def pair(self, pv1, pv2):
        return dot(self.coeffs(pv1), [Fr(v) for v in pv2])

    def subgroup(self, gens, extra=None):
        """Finite subgroup of (L (x) Q)/L generated by pairing vectors gens,
        enumerated element by element (exact).  Returns a list of
        representatives (pairing vectors) of distinct cosets."""
        elems = [[Fr(0)] * self.n]
        for g in gens:
            g = [Fr(v) for v in g]
            o = self.order(g)
            new = []
            for e in elems:
                for k in range(o):
                    cand = [a + k * b for a, b in zip(e, g)]
                    if not any(self.contains([p - q for p, q in zip(cand, f)]) for f in new):
                        new.append(cand)
            elems = new
        return elems
