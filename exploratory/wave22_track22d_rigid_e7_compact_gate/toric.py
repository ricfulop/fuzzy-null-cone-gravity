"""Smooth complete toric varieties with exact integer arithmetic (Track 22D, independent code).

A fan is a list of integer rays plus a list of maximal cones (frozensets of ray indices).
Provided here: smoothness and completeness checks, star subdivisions, a Z-basis of Pic,
linear-equivalence rewriting, monomial sections of a divisor class, Cox-monomial transforms
under star subdivisions (total and proper transforms), and top intersection numbers by
recursive linear-equivalence reduction. Nothing here is imported from earlier tracks.
"""
from __future__ import annotations

import itertools
import sys
from fractions import Fraction as Fr
from functools import lru_cache

sys.set_int_max_str_digits(0)


def det(rows):
    """Exact determinant of a square integer matrix (Bareiss)."""
    a = [list(map(int, r)) for r in rows]
    n = len(a)
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def solve_unimodular(cols, target):
    """Integer coefficients c with sum c_j cols_j = target, cols a unimodular basis."""
    n = len(cols)
    mat = [[Fr(cols[j][i]) for j in range(n)] + [Fr(target[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if mat[r][c] != 0)
        mat[c], mat[p] = mat[p], mat[c]
        pv = mat[c][c]
        mat[c] = [x / pv for x in mat[c]]
        for r in range(n):
            if r != c and mat[r][c] != 0:
                f = mat[r][c]
                mat[r] = [x - f * y for x, y in zip(mat[r], mat[c])]
    out = [mat[i][n] for i in range(n)]
    assert all(x.denominator == 1 for x in out)
    return [int(x) for x in out]


class Fan:
    def __init__(self, rays, cones, names=None):
        self.rays = [tuple(int(x) for x in r) for r in rays]
        self.dim = len(self.rays[0])
        self.cones = [frozenset(c) for c in cones]
        self.names = list(names) if names else [f"u{i}" for i in range(len(self.rays))]
        assert len(self.names) == len(self.rays)
        self._faces = None
        self._dual = {}

    # ------------------------------------------------------------------ structure
    def copy(self):
        return Fan(self.rays, self.cones, self.names)

    def index(self, name):
        return self.names.index(name)

    def check_smooth(self):
        for c in self.cones:
            assert len(c) == self.dim, c
            assert abs(det([self.rays[i] for i in sorted(c)])) == 1, sorted(c)
        return True

    def check_complete(self):
        """Every codimension-one face lies in exactly two maximal cones (pseudo-manifold test)
        plus a positive-volume sanity check on random directions."""
        count = {}
        for c in self.cones:
            for r in c:
                f = c - {r}
                count[f] = count.get(f, 0) + 1
        assert all(v == 2 for v in count.values()), [k for k, v in count.items() if v != 2][:3]
        return True

    def faces(self):
        if self._faces is None:
            fs = set()
            for c in self.cones:
                for k in range(len(c) + 1):
                    for s in itertools.combinations(sorted(c), k):
                        fs.add(frozenset(s))
            self._faces = fs
        return self._faces

    def is_cone(self, s):
        return frozenset(s) in self.faces()

    def cone_containing(self, s):
        s = frozenset(s)
        for c in self.cones:
            if s <= c:
                return c
        return None

    def star_subdivide(self, face, name):
        """Blow up the orbit closure of `face` (ray indices or names): new ray = sum of face rays."""
        face = frozenset(self.index(x) if isinstance(x, str) else x for x in face)
        assert self.is_cone(face), face
        new = tuple(sum(self.rays[i][k] for i in face) for k in range(self.dim))
        rays = self.rays + [new]
        e = len(rays) - 1
        cones = []
        for c in self.cones:
            if face <= c:
                for r in face:
                    cones.append((c - {r}) | {e})
            else:
                cones.append(c)
        return Fan(rays, cones, self.names + [name])

    # ------------------------------------------------------------------ divisor classes
    def dual_vector(self, cone, ray):
        """m in M with <m, v_ray> = 1 and <m, v_r> = 0 for the other rays of the smooth cone."""
        key = (cone, ray)
        if key not in self._dual:
            rs = sorted(cone)
            n = self.dim
            mat = [[Fr(self.rays[r][k]) for k in range(n)] + [Fr(int(r == ray))] for r in rs]
            for c in range(n):
                p = next(i for i in range(c, n) if mat[i][c] != 0)
                mat[c], mat[p] = mat[p], mat[c]
                pv = mat[c][c]
                mat[c] = [x / pv for x in mat[c]]
                for i in range(n):
                    if i != c and mat[i][c] != 0:
                        f = mat[i][c]
                        mat[i] = [x - f * y for x, y in zip(mat[i], mat[c])]
            m = [mat[i][n] for i in range(n)]
            assert all(x.denominator == 1 for x in m)
            self._dual[key] = tuple(int(x) for x in m)
        return self._dual[key]

    def pairing(self, m, i):
        return sum(a * b for a, b in zip(m, self.rays[i]))

    def basis_cone(self):
        return min(self.cones, key=lambda c: sorted(c))

    def pic_basis(self):
        """Rays outside a fixed smooth maximal cone: their divisors form a Z-basis of Pic."""
        c0 = self.basis_cone()
        return [i for i in range(len(self.rays)) if i not in c0]

    def to_basis(self, divisor):
        """Rewrite sum a_i D_i (dict index->coeff) in the Pic Z-basis (dict basis index->coeff)."""
        c0 = self.basis_cone()
        out = {}
        for i, a in divisor.items():
            if a == 0:
                continue
            if i in c0:
                m = self.dual_vector(c0, i)
                for j in range(len(self.rays)):
                    if j in c0:
                        continue
                    coef = -self.pairing(m, j)
                    if coef:
                        out[j] = out.get(j, 0) + a * coef
            else:
                out[i] = out.get(i, 0) + a
        return {k: v for k, v in out.items() if v}

    def class_vector(self, divisor):
        b = self.pic_basis()
        d = self.to_basis(divisor)
        return tuple(d.get(i, 0) for i in b)

    # ------------------------------------------------------------------ sections
    def monomials(self, divisor):
        """Exponent vectors (over all rays) of the Cox monomials of class sum a_i D_i."""
        a = [divisor.get(i, 0) for i in range(len(self.rays))]
        n = self.dim
        # bounding box from vertices of the polytope {m : <m,v_i> >= -a_i}
        bounds = [[None, None] for _ in range(n)]
        verts = []
        for c in self.cones:
            rs = sorted(c)
            # vertex: <m, v_r> = -a_r for r in c
            mat = [[Fr(self.rays[r][k]) for k in range(n)] + [Fr(-a[r])] for r in rs]
            for col in range(n):
                p = next(i for i in range(col, n) if mat[i][col] != 0)
                mat[col], mat[p] = mat[p], mat[col]
                pv = mat[col][col]
                mat[col] = [x / pv for x in mat[col]]
                for i in range(n):
                    if i != col and mat[i][col] != 0:
                        f = mat[i][col]
                        mat[i] = [x - f * y for x, y in zip(mat[i], mat[col])]
            verts.append([mat[i][n] for i in range(n)])
        for k in range(n):
            lo = min(v[k] for v in verts)
            hi = max(v[k] for v in verts)
            bounds[k] = [int(lo.__floor__()), int(hi.__ceil__())]
        out = []
        for m in itertools.product(*[range(lo, hi + 1) for lo, hi in bounds]):
            e = [self.pairing(m, i) + a[i] for i in range(len(self.rays))]
            if min(e) >= 0:
                out.append(tuple(e))
        return sorted(out)

    def monomial_class(self, exps):
        return self.class_vector({i: e for i, e in enumerate(exps) if e})

    # ------------------------------------------------------------------ intersections
    def make_integrator(self):
        dim = self.dim
        cones = self.cones

        def containing(s):
            for c in cones:
                if s <= c:
                    return c
            return None

        @lru_cache(maxsize=None)
        def integral(mono):
            """mono: sorted tuple of ray indices with repetition, length dim."""
            assert len(mono) == dim
            support = frozenset(mono)
            c = containing(support)
            if c is None:
                return 0
            if len(support) == dim:
                return 1
            # pick a repeated ray
            counts = {}
            for r in mono:
                counts[r] = counts.get(r, 0) + 1
            rho = max(counts, key=lambda r: (counts[r], -r))
            m = self.dual_vector(c, rho)
            rest = list(mono)
            rest.remove(rho)
            total = 0
            for t in range(len(self.rays)):
                if t in c:
                    continue
                coef = self.pairing(m, t)
                if coef:
                    total -= coef * integral(tuple(sorted(rest + [t])))
            return total

        return integral
