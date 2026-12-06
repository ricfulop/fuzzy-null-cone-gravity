"""Independent exact toric geometry for audit X24K.

Written from the definitions, without Track 24K's or X24G's code:

* polytope faces from the facet normals (the vertices of the polar polytope);
* Batyrev's Hodge-number formula, so h11 = 93 is recomputed, not copied;
* the regular triangulation of every facet induced by the published heights.
  Candidates come from a floating lower hull and are then certified exactly:
  every other facet point lies strictly above each simplex's lifted hyperplane,
  and the normalized volumes add up to the polytope's volume;
* the Chow ring of the simplicial toric fourfold through the linear-relation
  recursion, giving kappa_X(i, j, k) = D_i D_j D_k (sum_rho D_rho) and
  c2(X).D = sum_{rho < sigma} kappa_X(rho, sigma, D);
* the two-face star of a ray: neighbours in cyclic order, self-intersections
  and the Gram matrix of S + neighbours on S.

All arithmetic that feeds a verdict is integer or Fraction.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd

import numpy as np


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det_int(rows):
    """Exact determinant of a square integer matrix (Bareiss)."""
    m = [list(map(int, r)) for r in rows]
    n = len(m)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            for i in range(k + 1, n):
                if m[i][k]:
                    m[k], m[i] = m[i], m[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def rref_q(rows):
    """Reduced row echelon form over Q; returns (rows, pivot columns)."""
    m = [[Fraction(x) for x in r] for r in rows]
    piv, r = [], 0
    ncol = len(m[0]) if m else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        inv = 1 / m[r][c]
        m[r] = [x * inv for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
        if r == len(m):
            break
    return m[:r], piv


def rank_q(rows):
    rows = [list(r) for r in rows]
    if not rows:
        return 0
    return len(rref_q(rows)[1])


def solve_q(a, b):
    """Solve the square system a x = b exactly."""
    n = len(a)
    aug = [list(map(Fraction, a[i])) + [Fraction(b[i])] for i in range(n)]
    red, piv = rref_q(aug)
    if piv != list(range(n)):
        raise ValueError("singular system")
    return [red[i][n] for i in range(n)]


def gcd_minors_2(u, v):
    g = 0
    for i, j in combinations(range(len(u)), 2):
        g = gcd(g, u[i] * v[j] - u[j] * v[i])
    return g


class Polytope:
    """A 4d reflexive lattice polytope given by its points and its polar's points."""

    def __init__(self, points, dual_points):
        self.pts = [tuple(int(x) for x in p) for p in points]
        cand = [tuple(int(x) for x in m) for m in dual_points if any(m)]
        for m in cand:
            if min(dot(m, p) for p in self.pts) < -1:
                raise ValueError("dual point violates reflexivity")
        self.normals = [m for m in cand
                        if rank_q([p for p in self.pts if dot(m, p) == -1]) == 4]
        self.tight = [frozenset(k for k, m in enumerate(self.normals) if dot(m, p) == -1)
                      for p in self.pts]
        self.face_dim = [4 - rank_q([self.normals[k] for k in t]) if t else 4
                         for t in self.tight]
        self.active = [i for i in range(len(self.pts)) if i and self.face_dim[i] <= 2]

    def face_of(self, t):
        return [i for i in range(len(self.pts)) if self.tight[i] >= t]

    def faces(self):
        """Faces that carry relative-interior lattice points, keyed by tight set."""
        seen = {}
        for i, t in enumerate(self.tight):
            if t and t not in seen:
                seen[t] = self.face_dim[i]
        return seen

    def interior_count(self, t):
        return sum(1 for i in range(len(self.pts)) if self.tight[i] == t)


def lattice_points(normals, box):
    """All lattice points v in a box with <m, v> >= -1 for every m in normals."""
    rng = [range(lo, hi + 1) for lo, hi in box]
    out = []
    import itertools
    for v in itertools.product(*rng):
        if all(dot(m, v) >= -1 for m in normals):
            out.append(v)
    return out


def batyrev(poly, dual):
    """h11 of the CY from poly (points = divisors) and h21, by Batyrev's formula."""
    def h(p, q):
        fp = p.faces()
        lp = len(p.pts)
        facet_int = sum(p.interior_count(t) for t, d in fp.items() if d == 3)
        corr = 0
        verts_p = [i for i in range(len(p.pts)) if p.face_dim[i] == 0]
        for t, d in fp.items():
            if d != 2:
                continue
            n_int = p.interior_count(t)
            if not n_int:
                continue
            fverts = [p.pts[i] for i in verts_p if p.tight[i] >= t]
            dual_face = [j for j, m in enumerate(q.pts) if all(dot(m, v) == -1 for v in fverts)]
            tt = frozenset.intersection(*[q.tight[j] for j in dual_face])
            n_dual_int = sum(1 for j in dual_face if q.tight[j] == tt)
            corr += n_int * n_dual_int
        return lp - 5 - facet_int + corr
    return h(poly, dual), h(dual, poly)


class Fan:
    """Star fan over the boundary from a height-induced regular triangulation."""

    def __init__(self, poly, heights):
        if len(heights) != len(poly.active) + 1:
            raise ValueError("heights must cover the origin and every non-facet-interior point")
        self.poly = poly
        self.h = {0: int(heights[0])}
        for k, i in enumerate(poly.active):
            self.h[i] = int(heights[k + 1])
        if poly.active != list(range(1, len(poly.active) + 1)):
            raise ValueError("active points are not the leading block of the point list")
        self.cones = []
        self.facet_volume = {}
        for f, m in enumerate(poly.normals):
            idx = [i for i in poly.active if f in poly.tight[i]]
            tets = self._triangulate_facet(idx)
            self.facet_volume[f] = sum(abs(det_int([poly.pts[i] for i in t])) for t in tets)
            self.cones.extend(tets)
        self.cones = sorted(set(self.cones))
        self.volume = sum(self.facet_volume.values())
        self._ring_setup()

    @classmethod
    def from_cones(cls, poly, cones):
        """A fan given by its published maximal cones (indices into poly.pts)."""
        self = cls.__new__(cls)
        self.poly = poly
        self.h = {}
        self.cones = sorted(tuple(sorted(int(x) for x in c)) for c in cones)
        self.facet_volume = {}
        self.volume = sum(abs(det_int([poly.pts[i] for i in c])) for c in self.cones)
        self._ring_setup()
        return self

    def _triangulate_facet(self, idx):
        if len(idx) <= 12:
            # small facet: test every 4-subset exactly
            return [t for t in combinations(sorted(idx), 4) if self._lower_simplex(t, idx)]
        from scipy.spatial import ConvexHull
        pts = self.poly.pts
        arr = np.array([pts[i] for i in idx], dtype=float)
        # affine 3d coordinates: drop the coordinate with the largest normal entry
        cen = arr.mean(axis=0)
        u, s, vt = np.linalg.svd(arr - cen)
        xyz = (arr - cen) @ vt[:3].T
        hs = np.array([self.h[i] for i in idx], dtype=float)
        hs = (hs - hs.min()) / max(1.0, hs.max() - hs.min())
        lifted = np.column_stack([xyz, hs])
        hull = ConvexHull(lifted)
        cand = set()
        for simplex, eq in zip(hull.simplices, hull.equations):
            if eq[3] < -1e-12:
                cand.add(tuple(sorted(idx[k] for k in simplex)))
        tets = []
        for t in sorted(cand):
            if self._lower_simplex(t, idx):
                tets.append(t)
        return tets

    def _lower_simplex(self, t, idx):
        pts = self.poly.pts
        v = [pts[i] for i in t]
        d = det_int(v)
        if d == 0:
            return False
        hv = [self.h[i] for i in t]
        # linear w with w.v_i = h_i: the hyperplane misses the origin, so linear = affine on the facet
        w = solve_q([list(r) for r in v], hv)
        for i in idx:
            if i in t:
                continue
            if self.h[i] <= dot(w, pts[i]):
                return False
        return True

    # ---------------------------------------------------------------- ring
    def _ring_setup(self):
        self.faces_set = set()
        self.link = defaultdict(set)
        self.cone_vol = {}
        pts = self.poly.pts
        for c in self.cones:
            self.cone_vol[frozenset(c)] = abs(det_int([pts[i] for i in c]))
            for r in range(1, 5):
                for sub in combinations(c, r):
                    fs = frozenset(sub)
                    self.faces_set.add(fs)
                    for x in c:
                        if x not in fs:
                            self.link[fs].add(x)

    def _mform(self, a, others):
        """A rational m with <m, v_x> = 0 for x in others and <m, v_a> = 1."""
        pts = self.poly.pts
        rows = [list(pts[x]) for x in others] + [list(pts[a])]
        rhs = [0] * len(others) + [1]
        k = 0
        while len(rows) < 4:
            e = [0, 0, 0, 0]
            e[k] = 1
            k += 1
            if rank_q(rows + [e]) == len(rows) + 1:
                rows.append(e)
                rhs.append(0)
        return solve_q(rows, rhs)

    @lru_cache(maxsize=None)
    def quad(self, key):
        """Intersection number D^alpha on the toric fourfold; key = sorted 4-tuple."""
        supp = sorted(set(key))
        fs = frozenset(supp)
        if fs not in self.faces_set:
            return Fraction(0)
        if len(supp) == 4:
            return Fraction(1, self.cone_vol[fs])
        a = next(x for x in supp if key.count(x) >= 2)
        others = [x for x in supp if x != a]
        m = self._mform(a, others)
        rest = list(key)
        rest.remove(a)
        total = Fraction(0)
        for rho in self.link[fs]:
            c = dot(m, self.poly.pts[rho])
            if c:
                total -= c * self.quad(tuple(sorted(rest + [rho])))
        return total

    def kappa(self, i, j, k):
        base = {i, j, k}
        fs = frozenset(base)
        if fs not in self.faces_set:
            return Fraction(0)
        cand = base | self.link[fs]
        return sum((self.quad(tuple(sorted((i, j, k, r)))) for r in cand), Fraction(0))

    def star(self, s):
        return {s} | self.link[frozenset([s])]

    def c2_dot(self, s):
        st = sorted(self.star(s))
        tot = Fraction(0)
        for a, b in combinations(st, 2):
            if frozenset((a, b, s)) in self.faces_set:
                tot += self.kappa(a, b, s)
        return tot

    def chi_top(self, s):
        return self.kappa(s, s, s) + self.c2_dot(s)

    def walls(self):
        cnt = defaultdict(list)
        for c in self.cones:
            for sub in combinations(c, 3):
                cnt[frozenset(sub)].append(c)
        return {w: cs for w, cs in cnt.items()}


def two_face_star(poly, heights_map, s):
    """Regular triangulation of the 2-face containing ray s, restricted to the star of s.

    Returns neighbours in cyclic order and the self-intersection numbers
    C_i^2 = -a_i from u_{i-1} + u_{i+1} = a_i u_i, plus the face triangles.
    """
    if poly.face_dim[s] != 2:
        raise ValueError("ray is not interior to a two-face")
    t = poly.tight[s]
    idx = [i for i in poly.active if poly.tight[i] >= t]
    pts = poly.pts
    tris = []
    for a, b, c in combinations(idx, 3):
        u = [x - y for x, y in zip(pts[b], pts[a])]
        v = [x - y for x, y in zip(pts[c], pts[a])]
        if gcd_minors_2(u, v) == 0:
            continue
        # plane through the lifted a, b, c; every other point strictly above
        ok = True
        for d in idx:
            if d in (a, b, c):
                continue
            w = [x - y for x, y in zip(pts[d], pts[a])]
            lam, mu = _coords2(u, v, w)
            plane = heights_map[a] + lam * (heights_map[b] - heights_map[a]) + mu * (heights_map[c] - heights_map[a])
            if heights_map[d] <= plane:
                ok = False
                break
        if ok:
            tris.append((a, b, c))
    unimodular = all(gcd_minors_2([x - y for x, y in zip(pts[b], pts[a])],
                                  [x - y for x, y in zip(pts[c], pts[a])]) == 1 for a, b, c in tris)
    used = sorted({x for tri in tris for x in tri})
    mine = [tri for tri in tris if s in tri]
    adj = defaultdict(set)
    for tri in mine:
        o = [x for x in tri if x != s]
        adj[o[0]].add(o[1])
        adj[o[1]].add(o[0])
    if any(len(adj[x]) != 2 for x in adj):
        raise ValueError("link of the ray is not a cycle")
    cyc = [min(adj)]
    prev = None
    while True:
        nxt = sorted(adj[cyc[-1]] - {prev}) if prev is not None else sorted(adj[cyc[-1]])[:1]
        if nxt[0] == cyc[0]:
            break
        prev = cyc[-1]
        cyc.append(nxt[0])
    if len(cyc) != len(adj):
        raise ValueError("link of the ray is not a single cycle")
    # lattice coordinates on the face from the unimodular pair (u1, u2)
    e1 = [x - y for x, y in zip(pts[cyc[0]], pts[s])]
    e2 = [x - y for x, y in zip(pts[cyc[1]], pts[s])]
    vecs = []
    for x in cyc:
        w = [p - q for p, q in zip(pts[x], pts[s])]
        lam, mu = _coords2(e1, e2, w)
        if lam.denominator != 1 or mu.denominator != 1:
            raise ValueError("face lattice basis is not unimodular")
        vecs.append((int(lam), int(mu)))
    k = len(cyc)
    a_i = []
    for i in range(k):
        prv, cur, nxt = vecs[i - 1], vecs[i], vecs[(i + 1) % k]
        sx, sy = prv[0] + nxt[0], prv[1] + nxt[1]
        if cur[0]:
            a = Fraction(sx, cur[0])
        else:
            a = Fraction(sy, cur[1])
        if a * cur[0] != sx or a * cur[1] != sy or a.denominator != 1:
            raise ValueError("fan is not smooth at the ray")
        a_i.append(int(a))
    return {"ray": s, "face_points": idx, "triangles": len(tris), "used_points": used,
            "fine": used == sorted(idx), "unimodular": unimodular,
            "neighbours": cyc, "self_intersections": [-a for a in a_i]}


def _coords2(u, v, w):
    """Solve w = lam u + mu v exactly for vectors in a rank-2 sublattice of Q^4."""
    for i, j in combinations(range(len(u)), 2):
        d = u[i] * v[j] - u[j] * v[i]
        if d:
            lam = Fraction(w[i] * v[j] - w[j] * v[i], d)
            mu = Fraction(u[i] * w[j] - u[j] * w[i], d)
            if any(lam * a + mu * b != c for a, b, c in zip(u, v, w)):
                raise ValueError("point not in the face plane")
            return lam, mu
    raise ValueError("degenerate directions")


def surface_gram(star):
    """Gram matrix on S of (S, C_1, ..., C_k) from the cyclic star of a 2-face ray."""
    cyc, sq = star["neighbours"], star["self_intersections"]
    k = len(cyc)
    g = [[0] * (k + 1) for _ in range(k + 1)]
    g[0][0] = 12 - k
    for i in range(k):
        g[0][i + 1] = g[i + 1][0] = -2 - sq[i]
        g[i + 1][i + 1] = sq[i]
        for j in range(k):
            if j != i and (abs(i - j) == 1 or abs(i - j) == k - 1):
                g[i + 1][j + 1] = 1
    return g


def class_rank(poly, rays):
    """Rank of the classes [D_j], j in rays, in Pic(V) = Z^{active} / M."""
    act = poly.active
    pos = {r: k for k, r in enumerate(act)}
    rel = [[poly.pts[r][c] for r in act] for c in range(4)]
    vecs = []
    for j in rays:
        e = [0] * len(act)
        e[pos[j]] = 1
        vecs.append(e)
    return rank_q(rel + vecs) - rank_q(rel)
