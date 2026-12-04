"""Pure-Python exact integer lattice tools (HNF, Smith invariants, membership)."""
from __future__ import annotations

from fractions import Fraction as Fr
from math import gcd


def hnf_rows(rows):
    """Row-style Hermite normal form basis of the Z-span of integer rows."""
    A = [list(map(int, r)) for r in rows if any(r)]
    if not A:
        return []
    ncol = len(A[0])
    basis = []
    col = 0
    while A and col < ncol:
        nz = [r for r in A if r[col] != 0]
        z = [r for r in A if r[col] == 0]
        if not nz:
            col += 1
            continue
        # Euclid on column col
        while len(nz) > 1:
            nz.sort(key=lambda r: abs(r[col]))
            p = nz[0]
            new = [p]
            for r in nz[1:]:
                q = r[col] // p[col]
                rr = [a - q * b for a, b in zip(r, p)]
                if rr[col] != 0:
                    new.append(rr)
                elif any(rr):
                    z.append(rr)
            nz = new
        p = nz[0]
        if p[col] < 0:
            p = [-x for x in p]
        basis.append(p)
        A = z
        col += 1
    # reduce above-diagonal entries
    pivc = []
    for r in basis:
        pivc.append(next(i for i, x in enumerate(r) if x))
    for i in range(len(basis)):
        for j in range(i):
            c = pivc[i]
            q = basis[j][c] // basis[i][c]
            if q:
                basis[j] = [a - q * b for a, b in zip(basis[j], basis[i])]
    return basis


def in_lattice(basis, vec):
    """Is the rational vector vec in the Z-span of the HNF basis rows?"""
    v = [Fr(x) for x in vec]
    for r in basis:
        c = next(i for i, x in enumerate(r) if x)
        coef = v[c] / r[c]
        if coef.denominator != 1:
            return False, None
        v = [a - coef * b for a, b in zip(v, r)]
    return all(x == 0 for x in v), None


def coords_in_basis(basis, vec):
    v = [Fr(x) for x in vec]
    coefs = []
    for r in basis:
        c = next(i for i, x in enumerate(r) if x)
        coef = v[c] / r[c]
        coefs.append(coef)
        v = [a - coef * b for a, b in zip(v, r)]
    return coefs, all(x == 0 for x in v)


def det_int(M):
    """Exact determinant via Bareiss."""
    A = [list(map(int, r)) for r in M]
    n = len(A)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return 0
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def smith_invariants(M):
    """Invariant factors of an integer matrix (nonzero ones)."""
    A = [list(map(int, r)) for r in M]
    m = len(A)
    n = len(A[0]) if m else 0
    invs = []
    t = 0
    while t < min(m, n):
        # find nonzero pivot with minimal abs value in submatrix
        best = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < abs(A[best[0]][best[1]])):
                    best = (i, j)
        if best is None:
            break
        i, j = best
        A[t], A[i] = A[i], A[t]
        for r in A:
            r[t], r[j] = r[j], r[t]
        done = False
        while not done:
            done = True
            p = A[t][t]
            for i in range(t + 1, m):
                if A[i][t] != 0:
                    q = A[i][t] // p
                    A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                    if A[i][t] != 0:
                        done = False
            for j in range(t + 1, n):
                if A[t][j] != 0:
                    q = A[t][j] // p
                    for r in A:
                        r[j] -= q * r[t]
                    if A[t][j] != 0:
                        done = False
            if not done:
                best = None
                for i in range(t, m):
                    for j in range(t, n):
                        if (i == t or j == t) and A[i][j] != 0 and (best is None or abs(A[i][j]) < abs(A[best[0]][best[1]])):
                            best = (i, j)
                i, j = best
                A[t], A[i] = A[i], A[t]
                for r in A:
                    r[t], r[j] = r[j], r[t]
                continue
            # divisibility condition
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if A[i][j] % A[t][t] != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad:
                A[t] = [a + b for a, b in zip(A[t], A[bad[0]])]
                done = False
        invs.append(abs(A[t][t]))
        t += 1
    return invs


def lcm(a, b):
    return a * b // gcd(a, b)
