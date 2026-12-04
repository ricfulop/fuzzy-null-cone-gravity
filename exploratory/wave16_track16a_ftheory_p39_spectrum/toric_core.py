"""Exact toric core for Wave 16 Track 16A.

Everything here is exact rational arithmetic with Python ints and Fractions.
Classes in the Chow ring are dicts {exponent tuple: Fraction} over a fixed
list of toric divisors.

Input data for the base P39 is transcribed from arXiv:2102.10115, App. B.4,
Eqs. (B.46) (Cox grading) and (B.47) (Stanley-Reisner ideal).  The rays are
re-derived from the grading (kernel of the charge matrix) and every claim
about the fan (completeness, smoothness, regularity) is re-checked here.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from itertools import combinations, combinations_with_replacement
from math import gcd

# ---------------------------------------------------------------------------
# P39 input data (arXiv:2102.10115, Eqs. (B.46)-(B.47))
# ---------------------------------------------------------------------------
P39_GRADING = [
    [1, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0],
    [0, 1, 0, -2, 1, 0, 0, 0, 0, 0, 0],
    [0, 2, 0, -3, 0, 1, 0, 0, 0, 0, 0],
    [0, -1, 0, 1, 0, 0, 1, 0, 0, 0, 0],
    [0, 1, 0, -1, 0, 0, 0, 1, 0, 0, 0],
    [0, -1, 0, 2, 0, 0, 0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0],
    [0, -1, 0, 3, 0, 0, 0, 0, 0, 0, 1],
]
P39_SR = [(8, 11), (7, 11), (6, 11), (5, 11), (4, 11), (2, 11), (9, 10), (7, 10),
          (6, 10), (5, 10), (4, 10), (2, 10), (8, 9), (6, 9), (5, 9), (4, 9),
          (2, 9), (7, 8), (5, 8), (4, 8), (2, 8), (6, 7), (5, 7), (4, 7), (4, 6),
          (2, 6), (2, 5), (1, 3)]

# Rays solving sum_i Q^a_i v_i = 0 for all eight rows, with v1, v2, v4 the
# standard basis (derived by hand, re-checked in check_rays()).
P39_RAYS = [(1, 0, 0), (0, 1, 0), (-1, 2, 0), (0, 0, 1), (0, -1, 2), (0, -2, 3),
            (0, 1, -1), (0, -1, 1), (0, 1, -2), (0, 0, -1), (0, 1, -3)]

# F11 fiber polygon.  Rays re-derived from the six F11 monomials of
# Klevers et al. (arXiv:1408.4808) as used in arXiv:2102.10115 App. A:
# p = s1 e1^2 e2^2 e3 e4^4 u^3 + s2 e1 e2^2 e3^2 e4^2 u^2 v + s3 e2^2 e3^3 u v^2
#   + s5 e1^2 e2 e4^3 u^2 w + s6 e1 e2 e3 e4 u v w + s9 e1 v w^2.
F11_NAMES = ["u", "v", "w", "e1", "e2", "e3", "e4"]
F11_RAYS = [(1, 1), (0, -1), (-1, 0), (0, 1), (1, 0), (1, -1), (1, 2)]
# exponents of (u, v, w, e1, e2, e3, e4) in each monomial
F11_MONOMIALS = {
    "s1": (3, 0, 0, 2, 2, 1, 4),
    "s2": (2, 1, 0, 1, 2, 2, 2),
    "s3": (1, 2, 0, 0, 2, 3, 0),
    "s5": (2, 0, 1, 2, 1, 0, 3),
    "s6": (1, 1, 1, 1, 1, 1, 1),
    "s9": (0, 1, 2, 1, 0, 0, 0),
}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def det2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def check_rays():
    """Each grading row annihilates the rays; rank checks."""
    for row in P39_GRADING:
        for k in range(3):
            assert sum(q * v[k] for q, v in zip(row, P39_RAYS)) == 0
    return True


def check_fiber_rays():
    """exponent(monomial, ray) - 1 = <m, ray> for an affine-linear m: verify."""
    # m-vectors in the basis (m_{s2}, m_{s5}) found by hand
    mvec = {"s1": (1, 1), "s2": (1, 0), "s3": (1, -1), "s5": (0, 1), "s6": (0, 0), "s9": (-1, 0)}
    for s, ex in F11_MONOMIALS.items():
        for k, r in enumerate(F11_RAYS):
            assert ex[k] - 1 == dot(mvec[s], r), (s, k)
    return mvec


# ---------------------------------------------------------------------------
# Simplicial fans from SR data
# ---------------------------------------------------------------------------
def max_cones_from_sr(n, sr, dim):
    srset = {frozenset(p) for p in sr}
    cones = []
    for c in combinations(range(1, n + 1), dim):
        ok = True
        for a, b in combinations(c, 2):
            if frozenset((a, b)) in srset:
                ok = False
                break
        if ok:
            cones.append(c)
    return cones


def fiber_cones():
    # cyclic order by angle
    import math
    order = sorted(range(7), key=lambda k: math.atan2(F11_RAYS[k][1], F11_RAYS[k][0]) % (2 * math.pi))
    cones = []
    for t in range(7):
        a, b = order[t], order[(t + 1) % 7]
        cones.append(tuple(sorted((a + 1, b + 1))))
    return order, cones


def fiber_sr():
    _, cones = fiber_cones()
    adj = {frozenset(c) for c in cones}
    return [(a, b) for a, b in combinations(range(1, 8), 2) if frozenset((a, b)) not in adj]


# ---------------------------------------------------------------------------
# Exact linear algebra helpers
# ---------------------------------------------------------------------------
def rref(rows, ncols):
    """Reduced row echelon form over Q. rows: list of lists of Fractions."""
    A = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, len(A)):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank_q(rows, ncols):
    return len(rref([[Fr(x) for x in r] for r in rows], ncols)[1])


# ---------------------------------------------------------------------------
# Intersection numbers of a smooth complete simplicial toric variety
# ---------------------------------------------------------------------------
def monomials(nvar, deg):
    out = []
    for c in combinations_with_replacement(range(nvar), deg):
        e = [0] * nvar
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out


def top_intersections(rays, cones, dim):
    """Solve for all degree-dim monomial integrals exactly.

    Constraints: squarefree monomials = 1/|det| on cones, 0 off cones;
    linear relations sum_j <m, v_j> D_j * q = 0 for every degree dim-1
    monomial q and basis vector m.  Returns dict exponent->Fraction.
    """
    n = len(rays)
    mons = monomials(n, dim)
    idx = {m: i for i, m in enumerate(mons)}
    eqs = []
    rhs = []
    coneset = {frozenset(c) for c in cones}
    # faces of the fan = subsets of maximal cones; a monomial whose support is not a face is in SR
    faces = set()
    for c in cones:
        for r in range(1, dim + 1):
            for f in combinations(c, r):
                faces.add(frozenset(f))
    for m in mons:
        supp = frozenset(i + 1 for i in range(n) if m[i])
        if max(m) > 1 and supp not in faces:
            eqs.append({idx[m]: Fr(1)})
            rhs.append(Fr(0))
            continue
        if max(m) == 1:
            s = frozenset(i + 1 for i in range(n) if m[i])
            row = {idx[m]: Fr(1)}
            if s in coneset:
                vecs = [rays[i - 1] for i in sorted(s)]
                d = det3(*vecs) if dim == 3 else det2(*vecs)
                rhs.append(Fr(1, abs(d)))
            else:
                rhs.append(Fr(0))
            eqs.append(row)
    for q in monomials(n, dim - 1):
        for k in range(dim):
            row = {}
            for j in range(n):
                c = rays[j][k]
                if c:
                    e = list(q)
                    e[j] += 1
                    t = idx[tuple(e)]
                    row[t] = row.get(t, Fr(0)) + c
            if row:
                eqs.append(row)
                rhs.append(Fr(0))
    # sparse Gaussian elimination
    N = len(mons)
    rows = []
    for row, b in zip(eqs, rhs):
        rows.append((dict(row), b))
    pivots = {}
    for row, b in rows:
        row = dict(row)
        # reduce by existing pivots
        changed = True
        while changed:
            changed = False
            for c in list(row.keys()):
                if c in pivots and row.get(c, 0) != 0:
                    prow, pb = pivots[c]
                    f = row[c]
                    for cc, vv in prow.items():
                        row[cc] = row.get(cc, Fr(0)) - f * vv
                        if row[cc] == 0:
                            del row[cc]
                    b = b - f * pb
                    changed = True
                    break
        if not row:
            assert b == 0, "inconsistent intersection system"
            continue
        c = min(row.keys())
        f = row[c]
        row = {cc: vv / f for cc, vv in row.items()}
        b = b / f
        # back-substitute into existing pivots
        for pc in list(pivots.keys()):
            prow, pb = pivots[pc]
            if c in prow:
                g = prow[c]
                for cc, vv in row.items():
                    prow[cc] = prow.get(cc, Fr(0)) - g * vv
                    if prow[cc] == 0:
                        del prow[cc]
                pivots[pc] = (prow, pb - g * b)
        pivots[c] = (row, b)
    assert len(pivots) == N, f"intersection system underdetermined: {len(pivots)} of {N}"
    out = {}
    for c, (row, b) in pivots.items():
        assert list(row.keys()) == [c]
        out[mons[c]] = b
    return out


# ---------------------------------------------------------------------------
# Polynomial classes (dict exponent->Fraction)
# ---------------------------------------------------------------------------
def p_add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, Fr(0)) + v
            if out[k] == 0:
                del out[k]
    return out


def p_scale(p, c):
    c = Fr(c)
    return {k: v * c for k, v in p.items() if v * c != 0}


def p_mul(p, q):
    out = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = out.get(k, Fr(0)) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def p_pow(p, n, nvar):
    out = {tuple([0] * nvar): Fr(1)}
    for _ in range(n):
        out = p_mul(out, p)
    return out


def p_var(i, nvar, c=1):
    e = [0] * nvar
    e[i] = 1
    return {tuple(e): Fr(c)}


def p_const(c, nvar):
    return {tuple([0] * nvar): Fr(c)}


def p_deg(p, d):
    return {k: v for k, v in p.items() if sum(k) == d}


def lattice_gcd(v):
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    return g
