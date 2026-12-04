"""Independent toric geometry for Calabi-Yau hypersurfaces (no CYTools).

- Batyrev Hodge numbers of the anticanonical hypersurface from the lattice
  points of a reflexive 4-polytope and of its polar dual.
- Star triangulation from a height vector (lower hull with the origin lowered).
- Exact quadruple intersection numbers of the simplicial toric fourfold, by
  linear relations, and the Calabi-Yau triple intersections
  kappa_abc = D_a D_b D_c (sum_d D_d).
"""
from __future__ import annotations

import itertools
import math
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy.spatial import ConvexHull


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def facet_normals(points):
    """Integer facet normals u (with <u, x> >= -1) of a reflexive polytope."""
    pts = np.array(points, dtype=float)
    hull = ConvexHull(pts)
    out = set()
    for eq in hull.equations:
        a, b = eq[:-1], eq[-1]
        if b >= 0:
            raise ValueError("origin not interior")
        u = a / b
        ui = tuple(int(round(x)) for x in u)
        if max(abs(x - y) for x, y in zip(u, ui)) > 1e-8:
            raise ValueError("polytope not reflexive (non-integral facet distance)")
        out.add(ui)
    return sorted(out)


def _rank(vecs):
    return int(np.linalg.matrix_rank(np.array(vecs, dtype=float))) if vecs else 0


def hodge_numbers(P, Q):
    """(h11, h21) of the CY hypersurface for the polytope with points P (Delta polar, N lattice)
    and dual points Q (Delta, M lattice), Batyrev's formula."""

    def h11_of(P, Q):
        verts_dual = facet_normals(P)  # vertices of the dual polytope
        for u in verts_dual:
            if tuple(u) not in {tuple(q) for q in Q}:
                raise ValueError("facet normal is not a dual lattice point")
        nonzero = [p for p in P if any(p)]
        tight = {}
        for p in nonzero:
            T = frozenset(j for j, u in enumerate(verts_dual) if _dot(u, p) == -1)
            tight.setdefault(T, []).append(p)
        facet_int = sum(len(v) for T, v in tight.items() if len(T) == 1)
        corr = 0
        for T, v in tight.items():
            if len(T) == 2:
                q1, q2 = (verts_dual[j] for j in T)
                g = 0
                for a, b in zip(q1, q2):
                    g = math.gcd(g, abs(a - b))
                corr += len(v) * (g - 1)
        return len(P) - 5 - facet_int + corr

    return h11_of(P, Q), h11_of(Q, P)


def facet_interior_points(P):
    verts_dual = facet_normals(P)
    out = []
    for p in P:
        if not any(p):
            continue
        T = [j for j, u in enumerate(verts_dual) if _dot(u, p) == -1]
        if len(T) == 1:
            out.append(tuple(p))
    return out


def star_triangulation(points, heights):
    """points[0] must be the origin. Returns sorted 4-tuples of ray indices
    (1-based into points) for the maximal cones of the star triangulation."""
    pts = np.array(points, dtype=float)
    h = np.array(heights, dtype=float).copy()
    if len(h) != len(pts):
        raise ValueError("one height per point")
    if any(points[0]):
        raise ValueError("origin first")
    h[0] = h[1:].min() - 1.0e3
    lifted = np.c_[pts, h]
    hull = ConvexHull(lifted, qhull_options="Qt")
    cones = []
    for simp, eq in zip(hull.simplices, hull.equations):
        if eq[-2] >= -1e-12:
            continue  # upper facet
        if 0 not in simp:
            raise ValueError("triangulation not star")
        cones.append(tuple(sorted(int(i) for i in simp if i != 0)))
    return sorted(set(cones))


def _int_det(M):
    return int(round(np.linalg.det(np.array(M, dtype=float))))


def nullspace_rational(rows, n):
    """Exact basis of {m in Q^n : <m, r> = 0 for r in rows} (Gaussian elimination)."""
    A = [[Fraction(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        A[r] = [x / A[r][c] for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        m = [Fraction(0)] * n
        m[f] = Fraction(1)
        for i, c in enumerate(piv):
            m[c] = -A[i][f]
        basis.append(m)
    return basis


class ToricIntersections:
    """Exact intersection numbers on the simplicial toric fourfold of a fan."""

    def __init__(self, rays, cones):
        self.rays = {i: tuple(r) for i, r in rays.items()}
        self.cones = [tuple(c) for c in cones]
        self.vol = {}
        for c in self.cones:
            d = abs(_int_det([self.rays[i] for i in c]))
            if d == 0:
                raise ValueError("degenerate cone")
            self.vol[c] = d
        self.faces = set()
        for c in self.cones:
            for k in (1, 2, 3, 4):
                for f in itertools.combinations(c, k):
                    self.faces.add(f)
        self.nbr3 = {}
        for c in self.cones:
            for f in itertools.combinations(c, 3):
                self.nbr3.setdefault(f, []).append(next(i for i in c if i not in f))
        bad = [f for f, v in self.nbr3.items() if len(v) != 2]
        if bad:
            raise ValueError(f"fan not complete: {len(bad)} walls with != 2 cones")

    def _m_perp(self, others, a):
        """Exact rational m orthogonal to the rays in `others` with <m, v_a> != 0."""
        ns = nullspace_rational([self.rays[i] for i in others], 4)
        cand = list(ns)
        if len(ns) > 1:
            cand += [[x + y for x, y in zip(ns[0], ns[1])]]
        for m in cand:
            if _dot(m, self.rays[a]) != 0:
                return m
        raise ValueError("no m found")

    @lru_cache(maxsize=None)
    def Q(self, ms):
        """Quadruple intersection D_{i1} D_{i2} D_{i3} D_{i4}; ms a sorted 4-tuple."""
        supp = tuple(sorted(set(ms)))
        if supp not in self.faces:
            return Fraction(0)
        if len(supp) == 4:
            return Fraction(1, self.vol[supp])
        counts = {i: ms.count(i) for i in supp}
        a = max(supp, key=lambda i: (counts[i], i))  # a repeated index
        rest = list(ms)
        rest.remove(a)  # monomial D_a * prod(rest); use a relation on prod(rest)
        others = [i for i in supp if i != a]
        m = self._m_perp(others, a)
        ma = sum(x * y for x, y in zip(m, self.rays[a]))
        tot = Fraction(0)
        for i, v in self.rays.items():
            if i in supp:
                continue
            mi = sum(x * y for x, y in zip(m, v))
            if mi == 0:
                continue
            key = tuple(sorted(rest + [i]))
            if tuple(sorted(set(key))) in self.faces:
                tot += mi * self.Q(key)
        return -tot / ma

    def kappa(self, a, b, c):
        """Calabi-Yau triple intersection D_a D_b D_c (sum_d D_d)."""
        tot = Fraction(0)
        for d in self.rays:
            key = tuple(sorted((a, b, c, d)))
            if tuple(sorted(set(key))) in self.faces:
                tot += self.Q(key)
        return tot

    def kappa_tensor(self, idx):
        """Dense float tensor kappa over the divisor list idx (exact values in a dict too)."""
        n = len(idx)
        pos = {d: k for k, d in enumerate(idx)}
        K = np.zeros((n, n, n))
        exact = {}
        for a, b, c in itertools.combinations_with_replacement(sorted(idx), 3):
            sup = tuple(sorted(set((a, b, c))))
            if sup not in self.faces:
                continue
            v = self.kappa(a, b, c)
            if v != 0:
                exact[(a, b, c)] = v
                for p in set(itertools.permutations((a, b, c))):
                    K[pos[p[0]], pos[p[1]], pos[p[2]]] = float(v)
        return K, exact
