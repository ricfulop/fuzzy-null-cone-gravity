"""Exact rational and integer linear algebra for Audit X18A (own code, no sympy)."""
from fractions import Fraction as Fr
from math import gcd


def rref(rows):
    """Reduced row echelon form over Q. Returns (R, pivots)."""
    a = [[Fr(x) for x in r] for r in rows]
    if not a:
        return [], []
    n = len(a[0])
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(a)) if a[i][c] != 0), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        inv = 1 / a[r][c]
        a[r] = [x * inv for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        piv.append(c)
        r += 1
        if r == len(a):
            break
    return a[:r], piv


def rank(rows):
    return len(rref(rows)[1])


def nullspace(rows, n=None):
    """Basis of {v : rows . v = 0} over Q."""
    if not rows:
        return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    n = len(rows[0])
    r, piv = rref(rows)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -r[i][f]
        basis.append(v)
    return basis


def solve(rows, rhs):
    """One solution of rows . v = rhs (or None), plus nullspace basis."""
    aug = [list(r) + [b] for r, b in zip(rows, rhs)]
    r, piv = rref(aug)
    n = len(rows[0])
    if n in piv:
        return None, None
    v = [Fr(0)] * n
    for i, c in enumerate(piv):
        v[c] = r[i][n]
    return v, nullspace(rows)


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in bt] for r in a]


def transpose(a):
    return [list(r) for r in zip(*a)]


def hnf_basis(vectors):
    """Z-basis (row HNF) of the lattice spanned by integer vectors."""
    rows = [list(map(int, v)) for v in vectors if any(v)]
    if not rows:
        return []
    n = len(rows[0])
    basis = []
    col = 0
    while rows and col < n:
        nz = [r for r in rows if r[col] != 0]
        zr = [r for r in rows if r[col] == 0]
        if not nz:
            col += 1
            continue
        while len(nz) > 1:
            nz.sort(key=lambda r: abs(r[col]))
            p = nz[0]
            new = [p]
            for r in nz[1:]:
                q = r[col] // p[col]
                rr = [x - q * y for x, y in zip(r, p)]
                if rr[col] != 0:
                    new.append(rr)
                elif any(rr):
                    zr.append(rr)
            nz = new
        p = nz[0]
        if p[col] < 0:
            p = [-x for x in p]
        basis.append(p)
        rows = [r for r in zr if any(r)]
        col += 1
    return basis


def smith_diagonal(m):
    """Nonzero Smith invariants of an integer matrix (smallest-pivot Euclid)."""
    a = [list(map(int, r)) for r in m]
    rows, cols = len(a), len(a[0])
    diag = []
    for t in range(min(rows, cols)):
        while True:
            best = None
            for i in range(t, rows):
                for j in range(t, cols):
                    if a[i][j] and (best is None or abs(a[i][j]) < best[0]):
                        best = (abs(a[i][j]), i, j)
            if best is None:
                return diag
            _, i, j = best
            a[t], a[i] = a[i], a[t]
            for r in a:
                r[t], r[j] = r[j], r[t]
            p = a[t][t]
            dirty = False
            for i in range(t + 1, rows):
                if a[i][t]:
                    q = a[i][t] // p
                    a[i] = [x - q * y for x, y in zip(a[i], a[t])]
                    dirty = dirty or a[i][t] != 0
            for j in range(t + 1, cols):
                if a[t][j]:
                    q = a[t][j] // p
                    for r in a:
                        r[j] -= q * r[t]
                    dirty = dirty or a[t][j] != 0
            if dirty:
                continue
            bad = next((i for i in range(t + 1, rows) for j in range(t + 1, cols) if a[i][j] % p), None)
            if bad is not None:
                a[t] = [x + y for x, y in zip(a[t], a[bad])]
                continue
            break
        diag.append(abs(a[t][t]))
    return diag


def lcm_den(vals):
    out = 1
    for v in vals:
        d = Fr(v).denominator
        out = out * d // gcd(out, d)
    return out


def int_solve(A, b):
    """Integer solution z of A z = b (A: list of rows, integer), or None.

    Column-style Hermite elimination with the unimodular transform tracked.
    Returns (z, kernel_basis) where kernel_basis spans {z : A z = 0} over Z.
    """
    m, n = len(A), len(A[0])
    cols = [[int(A[i][j]) for i in range(m)] for j in range(n)]
    U = [[int(i == j) for i in range(n)] for j in range(n)]  # U[j] = column j of transform
    piv_rows = []
    c0 = 0
    for r in range(m):
        if c0 >= n:
            break
        while True:
            nz = [j for j in range(c0, n) if cols[j][r] != 0]
            if not nz:
                break
            j = min(nz, key=lambda k: abs(cols[k][r]))
            cols[c0], cols[j] = cols[j], cols[c0]
            U[c0], U[j] = U[j], U[c0]
            done = True
            for k in range(c0 + 1, n):
                if cols[k][r]:
                    q = cols[k][r] // cols[c0][r]
                    cols[k] = [x - q * y for x, y in zip(cols[k], cols[c0])]
                    U[k] = [x - q * y for x, y in zip(U[k], U[c0])]
                    if cols[k][r]:
                        done = False
            if done:
                break
        if any(cols[j][r] for j in range(c0, n)):
            piv_rows.append((r, c0))
            c0 += 1
    # forward substitution: H y = b with H lower-echelon in pivot structure
    y = [0] * n
    res = [int(v) for v in b]
    for r, c in piv_rows:
        if res[r] % cols[c][r]:
            return None, None
        y[c] = res[r] // cols[c][r]
        res = [x - y[c] * h for x, h in zip(res, cols[c])]
    if any(res):
        return None, None
    z = [sum(y[c] * U[c][i] for c in range(n)) for i in range(n)]
    kernel = [U[c] for c in range(c0, n)]
    return z, kernel
