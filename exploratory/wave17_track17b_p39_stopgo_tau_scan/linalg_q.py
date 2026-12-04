"""Small exact linear algebra over Q (Fractions) used by the certificates."""
from __future__ import annotations

from fractions import Fraction as Fr
from math import gcd

try:  # optional exact accelerator
    import flint as _flint
except Exception:  # pragma: no cover
    _flint = None


def _solve_flint(A, b):
    m, n = len(A), len(A[0])
    ent = []
    for row, bb in zip(A, b):
        for x in row:
            x = Fr(x)
            ent.append(_flint.fmpq(x.numerator, x.denominator))
        bb = Fr(bb)
        ent.append(_flint.fmpq(bb.numerator, bb.denominator))
    M = _flint.fmpq_mat(m, n + 1, ent)
    R, r = M.rref()
    x = [Fr(0)] * n
    for i in range(r):
        piv = next(j for j in range(n + 1) if R[i, j] != 0)
        if piv == n:
            return None
        v = R[i, n]
        x[piv] = Fr(int(v.p), int(v.q))
    return x


def rref(M, ncols=None):
    """Reduced row echelon form; returns (R, pivots)."""
    A = [[Fr(x) for x in row] for row in M]
    if not A:
        return [], []
    nc = len(A[0]) if ncols is None else ncols
    piv, r = [], 0
    for c in range(nc):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A, piv


def rank(M):
    if not M:
        return 0
    return len(rref(M)[1])


def solve(A, b):
    """One exact solution x of A x = b (A list of rows), or None if inconsistent.
    Free variables are set to zero.  Uses FLINT's exact fmpq_mat when available
    (identical results, faster), else pure Fractions."""
    n = len(A[0])
    if _flint is not None and len(A) * n > 400:
        return _solve_flint(A, b)
    aug = [list(row) + [bb] for row, bb in zip(A, b)]
    R, piv = rref(aug, n + 1)
    if n in piv:
        return None
    x = [Fr(0)] * n
    for row, c in zip(R, piv):
        x[c] = row[n]
    return x


def matvec(A, x):
    return [sum(Fr(a) * xi for a, xi in zip(row, x)) for row in A]


def primitive(v):
    """Scale a rational vector to a primitive integer vector (same direction)."""
    den = 1
    for x in v:
        x = Fr(x)
        den = den * x.denominator // gcd(den, x.denominator)
    iv = [int(Fr(x) * den) for x in v]
    g = 0
    for x in iv:
        g = gcd(g, abs(x))
    return tuple(x // g for x in iv) if g else tuple(iv)


def double_description(ineqs, dim):
    """Extreme rays of the pointed cone {x : a.x >= 0 for all a in ineqs}, exact.
    Standard incremental double description with the combinatorial adjacency
    test.  Returns primitive integer vectors."""
    ineqs = [[Fr(x) for x in a] for a in ineqs]
    chosen = []
    for a in ineqs:
        if rank(chosen + [a]) > len(chosen):
            chosen.append(a)
        if len(chosen) == dim:
            break
    assert len(chosen) == dim, "cone not pointed"
    M = [row + [Fr(int(i == j)) for j in range(dim)] for i, row in enumerate(chosen)]
    R, _ = rref(M, 2 * dim)
    inv = [r[dim:] for r in R]
    rays = [[inv[i][j] for i in range(dim)] for j in range(dim)]
    processed = list(chosen)
    for a in ineqs:
        if a in processed:
            continue
        vals = [sum(x * y for x, y in zip(a, r)) for r in rays]
        keep = [r for r, v in zip(rays, vals) if v >= 0]
        posv = [(r, v) for r, v in zip(rays, vals) if v > 0]
        neg = [(r, v) for r, v in zip(rays, vals) if v < 0]
        zsets = {}
        for idx, r in enumerate(rays):
            zsets[idx] = frozenset(i for i, b in enumerate(processed)
                                   if sum(x * y for x, y in zip(b, r)) == 0)
        ridx = {id(r): idx for idx, r in enumerate(rays)}
        new = list(keep)
        for (p, vp) in posv:
            zp = zsets[ridx[id(p)]]
            for (q, vq) in neg:
                zq = zsets[ridx[id(q)]]
                common = zp & zq
                if len(common) < dim - 2:
                    continue
                # adjacency: no other ray's zero set contains `common`
                adjacent = True
                for idx, r in enumerate(rays):
                    if r is p or r is q:
                        continue
                    if common <= zsets[idx]:
                        adjacent = False
                        break
                if not adjacent:
                    continue
                new.append([-vq * x + vp * y for x, y in zip(p, q)])
        processed.append(a)
        uniq = {}
        for r in new:
            iv = primitive(r)
            uniq[iv] = [Fr(x) for x in iv]
        rays = list(uniq.values())
    return sorted(tuple(int(x) for x in r) for r in rays)
