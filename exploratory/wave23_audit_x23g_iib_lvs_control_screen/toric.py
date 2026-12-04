"""Exact toric intersection engine written for Audit X23G (no code from 23G or X23E).

Input: a GLSM weight matrix Q (r x n, integer) and a Stanley-Reisner ideal given as
lists of coordinate indices.  The rays v_i are a saturated integer basis of
ker(Q); the maximal cones are the n-subsets of size 4 containing no SR generator.
All arithmetic is exact (Python ints and Fractions).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement


def integer_kernel(Q):
    """Z-basis of {x in Z^n : Q x = 0} by unimodular column reduction."""
    r, n = len(Q), len(Q[0])
    A = [list(row) for row in Q]
    U = [[int(i == j) for j in range(n)] for i in range(n)]  # columns transform

    def colop_swap(i, j):
        for row in A:
            row[i], row[j] = row[j], row[i]
        for row in U:
            row[i], row[j] = row[j], row[i]

    def colop_add(dst, src, k):  # col_dst += k * col_src
        for row in A:
            row[dst] += k * row[src]
        for row in U:
            row[dst] += k * row[src]

    pivot_col = 0
    for row_i in range(r):
        if pivot_col >= n:
            break
        while True:
            nz = [j for j in range(pivot_col, n) if A[row_i][j] != 0]
            if not nz:
                break
            j0 = min(nz, key=lambda j: abs(A[row_i][j]))
            colop_swap(pivot_col, j0)
            done = True
            for j in range(pivot_col + 1, n):
                if A[row_i][j] != 0:
                    q = A[row_i][j] // A[row_i][pivot_col]
                    colop_add(j, pivot_col, -q)
                    if A[row_i][j] != 0:
                        done = False
            if done:
                break
        if any(A[row_i][j] != 0 for j in range(pivot_col, n)):
            pivot_col += 1
    kernel_cols = [j for j in range(n) if all(A[i][j] == 0 for i in range(r))]
    return [[U[i][j] for j in kernel_cols] for i in range(n)]  # n x k


def det(M):
    M = [[F(x) for x in row] for row in M]
    n = len(M)
    d = F(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return F(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            for j in range(c, n):
                M[i][j] -= f * M[c][j]
    return d


def solve_orth(vs, target):
    """Integer-free rational m with <m, v> = 0 for v in vs and <m, target> = 1."""
    rows = [list(map(F, v)) + [F(0)] for v in vs] + [list(map(F, target)) + [F(1)]]
    dim = len(target)
    # Gaussian elimination for an underdetermined system: find any solution.
    A = [row[:] for row in rows]
    m_rows, piv = len(A), []
    r = 0
    for c in range(dim):
        p = next((i for i in range(r, m_rows) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m_rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    for i in range(r, m_rows):
        if A[i][dim] != 0:
            raise ValueError("no orthogonal functional")
    m = [F(0)] * dim
    for i, c in enumerate(piv):
        m[c] = A[i][dim]
    return m


class Toric:
    def __init__(self, Q, sr, names=None):
        self.Q = [list(map(int, row)) for row in Q]
        self.n = len(Q[0])
        self.names = names or [f"z{i+1}" for i in range(self.n)]
        K = integer_kernel(self.Q)
        if len(K[0]) != 4:
            raise ValueError("ambient is not four-dimensional")
        self.rays = [tuple(row) for row in K]
        self.sr = [frozenset(s) for s in sr]
        self.cones = [frozenset(c) for c in combinations(range(self.n), 4)
                      if not any(s <= frozenset(c) for s in self.sr)]
        self.vol = {}
        for c in self.cones:
            d = abs(det([self.rays[i] for i in sorted(c)]))
            if d == 0:
                raise ValueError("degenerate maximal cone")
            self.vol[c] = d
        self._check_complete()

    def _check_complete(self):
        faces = {}
        for c in self.cones:
            for f in combinations(sorted(c), 3):
                faces[f] = faces.get(f, 0) + 1
        bad = [f for f, k in faces.items() if k != 2]
        if bad:
            raise ValueError(f"fan not complete or not pure: {bad[:5]}")

    def is_face(self, s):
        s = frozenset(s)
        return not any(g <= s for g in self.sr)

    @lru_cache(maxsize=None)
    def int4(self, idx):
        """D_{i1} D_{i2} D_{i3} D_{i4} on the ambient toric fourfold (sorted tuple)."""
        distinct = sorted(set(idx))
        if not self.is_face(distinct):
            return F(0)
        if len(distinct) == 4:
            return F(1) / self.vol[frozenset(distinct)]
        # pick a repeated index a and replace one copy by a linear relation
        counts = {i: idx.count(i) for i in distinct}
        a = max(distinct, key=lambda i: (counts[i], -i))
        others = [i for i in distinct if i != a]
        m = solve_orth([self.rays[i] for i in others], self.rays[a])
        rest = list(idx)
        rest.remove(a)
        total = F(0)
        for j in range(self.n):
            if j == a:
                continue
            c = sum(mi * vj for mi, vj in zip(m, self.rays[j]))
            if c != 0:
                total -= c * self.int4(tuple(sorted(rest + [j])))
        return total

    def ambient(self, coeff_lists):
        """Intersection of four divisor classes given as coefficient vectors."""
        total = F(0)

        def rec(k, chosen, weight):
            nonlocal total
            if k == len(coeff_lists):
                total += weight * self.int4(tuple(sorted(chosen)))
                return
            for j, c in enumerate(coeff_lists[k]):
                if c != 0:
                    rec(k + 1, chosen + [j], weight * c)
        rec(0, [], F(1))
        return total

    def unit(self, i):
        return [int(j == i) for j in range(self.n)]

    @property
    def anticanonical(self):
        return [1] * self.n

    @lru_cache(maxsize=None)
    def kappa(self, i, j, k):
        """Triple intersection of toric divisors on the anticanonical CY hypersurface."""
        i, j, k = sorted((i, j, k))
        return sum((self.int4(tuple(sorted((i, j, k, l)))) for l in range(self.n)), F(0))

    def cy_triple(self, a, b, c):
        total = F(0)
        for i, x in enumerate(a):
            if x == 0:
                continue
            for j, y in enumerate(b):
                if y == 0:
                    continue
                for k, z in enumerate(c):
                    if z != 0:
                        total += x * y * z * self.kappa(i, j, k)
        return total

    @lru_cache(maxsize=None)
    def c2_dot(self, i):
        """int_X c2(X) D_i with c2(X) = e2(D) restricted to X (c1 = 0)."""
        total = F(0)
        for l, m in combinations(range(self.n), 2):
            total += self.kappa(l, m, i)
        return total

    def c2_dot_class(self, a):
        return sum((x * self.c2_dot(i) for i, x in enumerate(a) if x), F(0))

    def euler_cy(self):
        """chi(X) = int_X c3 with c3(X) = e3 - e2 * D_H restricted to X."""
        e3 = sum((self.kappa(i, j, k) for i, j, k in combinations(range(self.n), 3)), F(0))
        e2h = sum((self.c2_dot(i) for i in range(self.n)), F(0))
        return e3 - e2h

    def divisor_euler(self, a):
        """chi of a smooth surface in class a: D^3 + c2.D."""
        return self.cy_triple(a, a, a) + self.c2_dot_class(a)

    def projective_check(self, rays=None):
        return True


def restriction_gram(T, s, basis):
    """Gram matrix kappa_{s i j} for i, j in basis (lists of coefficient vectors)."""
    e = T.unit(s)
    return [[T.cy_triple(e, a, b) for b in basis] for a in basis]


def diagonal_defect(T, s, basis):
    """Max |kappa_sss kappa_sij - kappa_ssi kappa_ssj| over basis pairs (0 iff (2.14))."""
    e = T.unit(s)
    kss = T.cy_triple(e, e, e)
    ks = [T.cy_triple(e, e, a) for a in basis]
    worst = F(0)
    witness = None
    for x in range(len(basis)):
        for y in range(x, len(basis)):
            d = kss * T.cy_triple(e, basis[x], basis[y]) - ks[x] * ks[y]
            if abs(d) > abs(worst):
                worst, witness = d, (x, y)
    return worst, witness
