"""Exact linear algebra used by every certified claim of Track 22B.

Two independent rank routines:
  * rank_q      : fraction-free Bareiss elimination over Z (exact rank over Q).
  * rank_mod_p  : Gaussian elimination over GF(p) in pure Python ints.
Integer matrices are lists of lists of Python ints (no numpy, no overflow).
"""
from __future__ import annotations

import sys

sys.set_int_max_str_digits(0)

PRIMES = (2147483629, 2147483587, 1000000007, 998244353)


def rank_q(rows):
    """Exact rank over Q of an integer matrix via Bareiss fraction-free elimination."""
    m = [list(r) for r in rows if any(r)]
    if not m:
        return 0
    ncol = len(m[0])
    nrow = len(m)
    rank = 0
    prev = 1
    col = 0
    while rank < nrow and col < ncol:
        piv = None
        for i in range(rank, nrow):
            if m[i][col] != 0:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        if piv != rank:
            m[rank], m[piv] = m[piv], m[rank]
        p = m[rank][col]
        for i in range(rank + 1, nrow):
            a = m[i][col]
            row_i = m[i]
            row_r = m[rank]
            for j in range(col + 1, ncol):
                row_i[j] = (p * row_i[j] - a * row_r[j]) // prev
            row_i[col] = 0
        prev = p
        rank += 1
        col += 1
    return rank


def rank_mod_p(rows, p=PRIMES[0]):
    """Rank over GF(p) of an integer matrix."""
    m = [[x % p for x in r] for r in rows]
    m = [r for r in m if any(r)]
    if not m:
        return 0
    ncol = len(m[0])
    nrow = len(m)
    rank = 0
    for col in range(ncol):
        piv = None
        for i in range(rank, nrow):
            if m[i][col]:
                piv = i
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        inv = pow(m[rank][col], p - 2, p)
        row_r = [(x * inv) % p for x in m[rank]]
        m[rank] = row_r
        for i in range(nrow):
            if i != rank and m[i][col]:
                f = m[i][col]
                row_i = m[i]
                m[i] = [(row_i[j] - f * row_r[j]) % p for j in range(ncol)]
        rank += 1
        if rank == nrow:
            break
    return rank


def matmul(a, b):
    """Integer matrix product (lists of lists)."""
    if not a or not b:
        return []
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in bt] for r in a]


def transpose(a):
    return [list(r) for r in zip(*a)] if a else []


def column_space_basis(cols):
    """Given a list of integer column vectors, return a maximal Q-independent subset (exact)."""
    basis = []
    cur_rank = 0
    for v in cols:
        if not any(v):
            continue
        trial = basis + [v]
        r = rank_q(trial)
        if r > cur_rank:
            basis.append(v)
            cur_rank = r
    return basis


def smith_diagonal(mat):
    """Smith normal form diagonal (invariant factors) of an integer matrix, exact."""
    a = [list(r) for r in mat]
    if not a or not a[0]:
        return []
    nr, nc = len(a), len(a[0])
    diag = []
    t = 0
    while t < min(nr, nc):
        # find nonzero entry of minimal abs value in submatrix
        best = None
        for i in range(t, nr):
            for j in range(t, nc):
                if a[i][j] != 0 and (best is None or abs(a[i][j]) < abs(a[best[0]][best[1]])):
                    best = (i, j)
        if best is None:
            break
        i, j = best
        a[t], a[i] = a[i], a[t]
        for r in a:
            r[t], r[j] = r[j], r[t]
        while True:
            changed = False
            p = a[t][t]
            for i in range(t + 1, nr):
                if a[i][t] != 0:
                    q = a[i][t] // p
                    a[i] = [x - q * y for x, y in zip(a[i], a[t])]
                    if a[i][t] != 0:
                        a[t], a[i] = a[i], a[t]
                        changed = True
                        break
            if changed:
                continue
            p = a[t][t]
            for j in range(t + 1, nc):
                if a[t][j] != 0:
                    q = a[t][j] // p
                    for r in a:
                        r[j] -= q * r[t]
                    if a[t][j] != 0:
                        for r in a:
                            r[t], r[j] = r[j], r[t]
                        changed = True
                        break
            if changed:
                continue
            # divisibility condition
            p = a[t][t]
            bad = None
            for i in range(t + 1, nr):
                for j in range(t + 1, nc):
                    if a[i][j] % p != 0:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad:
                i, _ = bad
                a[t] = [x + y for x, y in zip(a[t], a[i])]
                continue
            break
        diag.append(abs(a[t][t]))
        t += 1
    return diag


def hermite_rows(vectors):
    """Row-style Hermite normal form basis (over Z) of the lattice spanned by integer vectors."""
    rows = [list(v) for v in vectors if any(v)]
    if not rows:
        return []
    n = len(rows[0])
    basis = []
    col = 0
    while rows and col < n:
        nz = [r for r in rows if r[col] != 0]
        z = [r for r in rows if r[col] == 0]
        if not nz:
            col += 1
            continue
        while len(nz) > 1:
            nz.sort(key=lambda r: abs(r[col]))
            piv = nz[0]
            new = [piv]
            for r in nz[1:]:
                q = r[col] // piv[col]
                rr = [x - q * y for x, y in zip(r, piv)]
                if rr[col] != 0:
                    new.append(rr)
                elif any(rr):
                    z.append(rr)
            nz = new
        piv = nz[0]
        if piv[col] < 0:
            piv = [-x for x in piv]
        basis.append(piv)
        rows = z
        col += 1
    # reduce above-diagonal entries
    pivcols = []
    for b in basis:
        pc = next(i for i, x in enumerate(b) if x != 0)
        pivcols.append(pc)
    for i in range(len(basis)):
        for j in range(i):
            pc = pivcols[i]
            q = basis[j][pc] // basis[i][pc]
            if q:
                basis[j] = [x - q * y for x, y in zip(basis[j], basis[i])]
    return basis


def in_lattice(v, hnf):
    """Exact membership of integer vector v in the lattice with row-HNF basis hnf."""
    r = list(v)
    for b in hnf:
        pc = next(i for i, x in enumerate(b) if x != 0)
        if r[pc] % b[pc] != 0:
            return False
        q = r[pc] // b[pc]
        r = [x - q * y for x, y in zip(r, b)]
    return not any(r)
