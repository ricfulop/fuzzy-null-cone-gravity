"""Exact integer and rational linear algebra for Audit X23F.

Written independently for this audit. Everything uses Python ints or
fractions.Fraction; no floating point enters a certified statement.

Main tools
- hnf_with_transform(A): row Hermite form H = U A with U unimodular.
- left_kernel(A): a Z-basis of {y in Z^m : y A = 0} for a rational matrix A.
- zspan_coeffs(rows, c): integer k with sum_j k_j rows_j = c, or None.
- rank_q(A): rank over Q.
- solvable_mod1(A, b): does A u = b (mod Z^m) have a real solution u?
"""
from fractions import Fraction
from math import gcd
import sys

sys.set_int_max_str_digits(0)


def lcm(a, b):
    return a // gcd(a, b) * b if a and b else max(a, b)


def common_den(rows):
    d = 1
    for r in rows:
        for x in r:
            d = lcm(d, Fraction(x).denominator)
    return d


def to_int_matrix(rows, scale=None):
    """Scale a rational matrix to integers; return (matrix, scale)."""
    if scale is None:
        scale = common_den(rows)
    out = []
    for r in rows:
        rr = []
        for x in r:
            v = Fraction(x) * scale
            assert v.denominator == 1
            rr.append(int(v))
        out.append(rr)
    return out, scale


def hnf_with_transform(A):
    """Row-style Hermite normal form over Z.

    Returns (H, U, pivots) with H = U*A, U unimodular (m x m), H in row
    echelon form with positive pivots; rows of H after len(pivots) are zero.
    """
    m = len(A)
    n = len(A[0]) if m else 0
    H = [list(map(int, r)) for r in A]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    pivots = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        # Euclid on column c among rows r..m-1
        while True:
            nz = [i for i in range(r, m) if H[i][c] != 0]
            if not nz:
                break
            i0 = min(nz, key=lambda i: abs(H[i][c]))
            if i0 != r:
                H[r], H[i0] = H[i0], H[r]
                U[r], U[i0] = U[i0], U[r]
            done = True
            for i in range(r + 1, m):
                if H[i][c] != 0:
                    q = H[i][c] // H[r][c]
                    if q:
                        H[i] = [a - q * b for a, b in zip(H[i], H[r])]
                        U[i] = [a - q * b for a, b in zip(U[i], U[r])]
                    if H[i][c] != 0:
                        done = False
            if done:
                break
        if all(H[i][c] == 0 for i in range(r, m)):
            continue
        if H[r][c] < 0:
            H[r] = [-a for a in H[r]]
            U[r] = [-a for a in U[r]]
        # reduce rows above
        for i in range(r):
            q = H[i][c] // H[r][c]
            if q:
                H[i] = [a - q * b for a, b in zip(H[i], H[r])]
                U[i] = [a - q * b for a, b in zip(U[i], U[r])]
        pivots.append(c)
        r += 1
    return H, U, pivots


def left_kernel(A):
    """Z-basis of the integer left kernel {y in Z^m : y.A = 0} of rational A."""
    if not A:
        return []
    Ai, _ = to_int_matrix(A)
    H, U, piv = hnf_with_transform(Ai)
    return [U[i] for i in range(len(piv), len(A))]


def rank_q(A):
    if not A:
        return 0
    Ai, _ = to_int_matrix(A)
    _, _, piv = hnf_with_transform(Ai)
    return len(piv)


def zspan_coeffs(rows, c):
    """Integer coefficients k with sum_j k_j*rows[j] == c, or None.

    rows: list of rational vectors; c: rational vector.
    """
    allr = list(rows) + [c]
    scale = common_den(allr)
    Ri, _ = to_int_matrix(rows, scale)
    ci = [int(Fraction(x) * scale) for x in c]
    H, U, piv = hnf_with_transform(Ri)
    rem = list(ci)
    a = [0] * len(piv)
    for t, col in enumerate(piv):
        if rem[col] % H[t][col] != 0:
            return None
        q = rem[col] // H[t][col]
        a[t] = q
        if q:
            rem = [x - q * y for x, y in zip(rem, H[t])]
    if any(rem):
        return None
    m = len(rows)
    k = [sum(a[t] * U[t][j] for t in range(len(piv))) for j in range(m)]
    # verify exactly
    chk = [sum(Fraction(k[j]) * Fraction(rows[j][i]) for j in range(m)) for i in range(len(c))]
    assert all(chk[i] == Fraction(c[i]) for i in range(len(c)))
    return k


def frac_mod1(x):
    x = Fraction(x)
    return x - (x.numerator // x.denominator)


def solvable_mod1(A, b):
    """Exact test: exists real u with A u - b in Z^m.

    Criterion (Pontryagin duality): y.b in Z for every integer y in the
    left kernel of A. Returns (bool, kernel basis).
    """
    K = left_kernel(A)
    for y in K:
        s = sum(Fraction(yi) * Fraction(bi) for yi, bi in zip(y, b))
        if frac_mod1(s) != 0:
            return False, K
    return True, K


def solve_mod1(A, b):
    """Return one rational solution u of A u = b (mod 1) or None.

    Uses the HNF of A^T-like reduction: we look for u with A u = b + z for an
    integer z chosen so that b+z is in the column space; via the kernel test
    and then a rational least-norm solve of A u = b + z found by HNF.
    """
    ok, K = solvable_mod1(A, b)
    if not ok:
        return None
    # Find integer z with b+z in colspace(A): colspace = {w : y.w = 0 for y in K}
    # Solve K z = -K b exactly over Z (K b is integral by the test).
    m = len(A)
    n = len(A[0])
    rhs = [-sum(Fraction(yi) * Fraction(bi) for yi, bi in zip(y, b)) for y in K]
    z = [0] * m
    if K:
        # integer solution of K z = rhs; columns of K^T ... use zspan on columns
        cols = [[K[r][j] for r in range(len(K))] for j in range(m)]
        coeff = zspan_coeffs(cols, rhs)
        assert coeff is not None
        z = coeff
    target = [Fraction(bi) + zi for bi, zi in zip(b, z)]
    # rational solve A u = target (consistent); Gaussian elimination
    M = [[Fraction(x) for x in A[i]] + [target[i]] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    for i in range(r, m):
        assert M[i][n] == 0
    u = [Fraction(0)] * n
    for i, c in enumerate(piv):
        u[c] = M[i][n]
    for i in range(m):
        s = sum(Fraction(A[i][j]) * u[j] for j in range(n))
        assert frac_mod1(s - Fraction(b[i])) == 0
    return u


def nullspace_q(A, ncols=None):
    """Rational basis of {u : A u = 0}."""
    if not A:
        return [[Fraction(int(i == j)) for j in range(ncols)] for i in range(ncols)]
    m = len(A)
    n = len(A[0])
    M = [[Fraction(x) for x in row] for row in A]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, m) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, c in enumerate(piv):
            v[c] = -M[i][f]
        basis.append(v)
    return basis


def dot(a, b):
    return sum(Fraction(x) * Fraction(y) for x, y in zip(a, b))
