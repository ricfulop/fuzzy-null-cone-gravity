"""Fine, regular, star triangulations (FRSTs) of 3D reflexive polytopes.

A fine star triangulation of a 3D reflexive polytope Delta is the cone over a
fine triangulation of its boundary; since edges are subdivided by all their
lattice points, the boundary triangulation is the union of independently chosen
fine triangulations of the facets.  Each facet sits at lattice distance 1 from
the origin, so every fine facet triangulation is unimodular and the fan is smooth.

Exhaustive mode (used for P39): every fine triangulation of every facet is
enumerated by an advancing-front backtracking search that places, for the
lexicographically smallest open front edge, every unimodular triangle on its
open side that does not overlap the triangles already placed; each
triangulation is produced exactly once.  The global fan is then tested for
regularity (= projectivity) exactly: either an exact rational ample class
(J.C > 0 on every wall curve) or an exact Farkas certificate (a non-negative
combination of wall curves equal to zero).

Sampling mode (used for the QSM families): random generic heights h on the
boundary points; with the origin pushed to -infinity the lower hull induces on
every facet the h-regular triangulation of its points, and the glued star
triangulation is regular by construction (re-verified by the wall LP).
Fineness is checked and non-fine draws are discarded.
"""
from __future__ import annotations

import random
from fractions import Fraction as Fr
from itertools import combinations, permutations

from toric3d import det3


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def facets_of_points(points):
    """Facets of conv(points) (origin interior).  Returns list of
    (normal m with <m,p> >= -1, sorted tuple of point indices on it)."""
    pts = [tuple(p) for p in points]
    seen = {}
    for i, j, k in combinations(range(len(pts)), 3):
        nrm = (lambda u, v: (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]))(
            sub(pts[j], pts[i]), sub(pts[k], pts[i]))
        if nrm == (0, 0, 0):
            continue
        h = dot(nrm, pts[i])
        if h == 0:
            continue
        if h > 0:
            nrm = tuple(-x for x in nrm)
            h = -h
        vals = [dot(nrm, p) for p in pts]
        if all(x >= h for x in vals):
            on = tuple(t for t, x in enumerate(vals) if x == h)
            if on not in seen:
                m = tuple(Fr(x, -h) for x in nrm)
                assert all(x.denominator == 1 for x in m), "not reflexive"
                seen[on] = tuple(int(x) for x in m)
    return [(m, on) for on, m in seen.items()]


# ----------------------------------------------------------------------------
# facet triangulations
# ----------------------------------------------------------------------------
class Facet:
    def __init__(self, points, idx):
        self.P = points
        self.idx = list(idx)  # global point indices
        # boundary edges directed with the facet interior on the left (det3 > 0)
        self.bedges = []
        for a, b in permutations(self.idx, 2):
            sgn = [det3(self.P[a], self.P[b], self.P[c]) for c in self.idx if c not in (a, b)]
            if all(s >= 0 for s in sgn) and any(s > 0 for s in sgn):
                # no point strictly inside segment (a,b)
                between = [c for c in self.idx if c not in (a, b) and
                           det3(self.P[a], self.P[b], self.P[c]) == 0 and
                           dot(sub(self.P[c], self.P[a]), sub(self.P[c], self.P[b])) < 0]
                if not between:
                    self.bedges.append((a, b))
        self.area = None

    def orient(self, a, b, c):
        return det3(self.P[a], self.P[b], self.P[c])

    def disjoint(self, t1, t2):
        """Interiors of CCW triangles t1, t2 disjoint (separating edge test)."""
        for s, o in ((t1, t2), (t2, t1)):
            for e in range(3):
                a, b = s[e], s[(e + 1) % 3]
                if all(self.orient(a, b, v) <= 0 for v in o):
                    return True
        return False

    def triangulations(self, limit=None):
        out = []
        front0 = set(self.bedges)

        def rec(front, tris):
            if limit is not None and len(out) >= limit:
                return
            if not front:
                out.append(tuple(sorted(tuple(sorted(t)) for t in tris)))
                return
            a, b = min(front)
            for c in self.idx:
                if c in (a, b) or self.orient(a, b, c) != 1:
                    continue
                t = (a, b, c)
                if not all(self.disjoint(t, s) for s in tris):
                    continue
                nf = set(front)
                nf.discard((a, b))
                for (x, y) in ((b, c), (c, a)):
                    if (x, y) in nf:
                        nf.discard((x, y))
                    else:
                        nf.add((y, x))
                rec(nf, tris + [t])

        rec(front0, [])
        return out

    def regular_triangulation(self, h):
        """h-regular subdivision of the facet points (lower hull of (p, h(p))).
        Returns the triangle list if it is a fine unimodular triangulation."""
        tris = []
        pts = self.idx
        for a, b, c in combinations(pts, 3):
            d = self.orient(a, b, c)
            if d == 0:
                continue
            if d < 0:
                b, c = c, b
                d = -d
            # plane through lifted a,b,c: for point x on the facet the barycentric
            # coordinates give the interpolated height; x lies strictly above iff
            # det3 weights combine: H(x) = (h_a det(x,b,c) + h_b det(a,x,c) + h_c det(a,b,x)) / d
            ok = True
            for x in pts:
                if x in (a, b, c):
                    continue
                Hx = Fr(h[a] * self.orient(x, b, c) + h[b] * self.orient(a, x, c) + h[c] * self.orient(a, b, x), d)
                if h[x] <= Hx:
                    ok = False
                    break
            if ok:
                tris.append((a, b, c, d))
        if any(t[3] != 1 for t in tris):
            return None
        used = {v for t in tris for v in t[:3]}
        if used != set(pts):
            return None
        out = tuple(sorted(tuple(sorted(t[:3])) for t in tris))
        # non-generic heights (a fourth point on a lifted plane) can leave holes:
        # accept only a full triangulation (area and edge-manifold check)
        if not self.is_triangulation(out):
            return None
        return out

    def normalized_area(self):
        if self.area is None:
            # boundary cycle from the directed boundary edges, then fan from one vertex
            nxt = dict(self.bedges)
            start = self.bedges[0][0]
            cyc = [start]
            while True:
                b = nxt[cyc[-1]]
                if b == start:
                    break
                cyc.append(b)
            self.area = sum(self.orient(cyc[0], cyc[i], cyc[i + 1]) for i in range(1, len(cyc) - 1))
        return self.area

    def is_triangulation(self, tris):
        if sum(abs(self.orient(*t)) for t in tris) != self.normalized_area():
            return False
        if any(abs(self.orient(*t)) != 1 for t in tris):
            return False
        bset = {tuple(sorted(e)) for e in self.bedges}
        cnt = {}
        for t in tris:
            for e in combinations(t, 2):
                cnt[e] = cnt.get(e, 0) + 1
        for e, c in cnt.items():
            if c != (1 if e in bset else 2):
                return False
        return all(e in cnt for e in bset)


# ----------------------------------------------------------------------------
# polytope automorphisms (lattice), acting on the point list
# ----------------------------------------------------------------------------
def automorphisms(points, vertices):
    """All GL(3,Z) maps preserving the point set; returned as permutations of
    point indices."""
    pts = [tuple(p) for p in points]
    index = {p: i for i, p in enumerate(pts)}
    vs = list(vertices)
    src = None
    for a, b, c in combinations(vs, 3):
        if det3(pts[a], pts[b], pts[c]) != 0:
            src = (a, b, c)
            break
    S = [[pts[src[k]][r] for k in range(3)] for r in range(3)]  # columns = source vectors
    d = det3(*[pts[s] for s in src])
    out = []
    for tgt in permutations(vs, 3):
        if abs(det3(*[pts[t] for t in tgt])) != abs(d):
            continue
        Dm = [[pts[tgt[k]][r] for k in range(3)] for r in range(3)]
        # A = Dm S^{-1}
        A = _mat_mul_inv(Dm, S)
        if A is None:
            continue
        perm = []
        ok = True
        for p in pts:
            q = tuple(sum(A[r][k] * p[k] for k in range(3)) for r in range(3))
            if q not in index:
                ok = False
                break
            perm.append(index[q])
        if ok:
            out.append(tuple(perm))
    return out


def _mat_mul_inv(Dm, S):
    # inverse of S (3x3 integer) as Fractions
    a, b, c = ([S[r][k] for r in range(3)] for k in range(3))
    d = det3(a, b, c)
    if d == 0:
        return None
    cr = lambda u, v: (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    rows = [cr(b, c), cr(c, a), cr(a, b)]  # S^{-1} = rows / d
    A = [[Fr(sum(Dm[r][k] * rows[k][s] for k in range(3)), d) for s in range(3)] for r in range(3)]
    if any(x.denominator != 1 for row in A for x in row):
        return None
    A = [[int(x) for x in row] for row in A]
    if abs(det3(*[[A[r][s] for r in range(3)] for s in range(3)])) != 1:
        return None
    return A


def canonical(cones, autos):
    best = None
    for perm in autos:
        key = tuple(sorted(tuple(sorted(perm[i] for i in c)) for c in cones))
        if best is None or key < best:
            best = key
    return best


# ----------------------------------------------------------------------------
# polytope wrapper
# ----------------------------------------------------------------------------
class Polytope3:
    def __init__(self, points):
        self.points = [tuple(p) for p in points if tuple(p) != (0, 0, 0)]
        self.facets = facets_of_points(self.points)
        self.F = [Facet(self.points, on) for _, on in self.facets]
        nf = {i: sum(1 for _, on in self.facets if i in on) for i in range(len(self.points))}
        self.vertices = [i for i, k in nf.items() if k >= 3]
        self.n_facets_containing = nf

    def all_fine_star(self, per_facet_limit=None):
        per = [F.triangulations(limit=per_facet_limit) for F in self.F]
        return per

    def sample_regular(self, rng, scale=None, noise=None):
        n = len(self.points)
        if scale is None:
            scale = rng.choice([8, 16, 32, 64, 128, 512])
        if noise is None:
            noise = 10 ** 6
        # convex part scale * 10^4 * |p|^2 plus integer noise in [0, 10^6): fine
        # triangulations are likely for large scale, varied ones for small scale;
        # the wide noise range makes exact ties (degenerate lifts) rare
        h = [scale * 10 ** 4 * dot(p, p) + rng.randrange(noise) for p in self.points]
        cones = []
        for F in self.F:
            t = F.regular_triangulation(h)
            if t is None:
                return None, h
            cones.extend(t)
        return tuple(sorted(set(cones))), h
