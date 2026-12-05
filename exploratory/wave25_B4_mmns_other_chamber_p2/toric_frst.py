"""Independent exact integer/rational toric geometry, FRST lifting, and quiver-contraction engine.

Written from scratch for Wave 25 B4 (MMNS other-chamber P2 screen).
Never imports or merges Wave 24 audit code; checks every lifting cone and
intersection number in exact unbounded Python ints / Fractions.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import math

import numpy as np
from scipy.spatial import ConvexHull


def dot_int(a, b):
    return int(a[0]) * int(b[0]) + int(a[1]) * int(b[1]) + int(a[2]) * int(b[2]) + int(a[3]) * int(b[3])


def dot_q(a, b):
    return sum((x * y for x, y in zip(a, b)), Fraction(0))


def det4_int(m):
    """Exact 4x4 determinant in unbounded Python ints."""
    a00, a01, a02, a03 = map(int, m[0])
    a10, a11, a12, a13 = map(int, m[1])
    a20, a21, a22, a23 = map(int, m[2])
    a30, a31, a32, a33 = map(int, m[3])
    s0 = a00 * a11 - a10 * a01
    s1 = a00 * a12 - a10 * a02
    s2 = a00 * a13 - a10 * a03
    s3 = a01 * a12 - a11 * a02
    s4 = a01 * a13 - a11 * a03
    s5 = a02 * a13 - a12 * a03
    c5 = a22 * a33 - a32 * a23
    c4 = a21 * a33 - a31 * a23
    c3 = a21 * a32 - a31 * a22
    c2 = a20 * a33 - a30 * a23
    c1 = a20 * a32 - a30 * a22
    c0 = a20 * a31 - a30 * a21
    return s0 * c5 - s1 * c4 + s2 * c3 + s3 * c2 - s4 * c1 + s5 * c0


def det3_int(m):
    """Exact 3x3 determinant in Python ints."""
    a00, a01, a02 = map(int, m[0])
    a10, a11, a12 = map(int, m[1])
    a20, a21, a22 = map(int, m[2])
    return (
        a00 * (a11 * a22 - a12 * a21)
        - a01 * (a10 * a22 - a12 * a20)
        + a02 * (a10 * a21 - a11 * a20)
    )


def solve_4x4_int(rows, rhs):
    """Return (denom > 0, numer_vec[4]) such that rows * (numer_vec / denom) == rhs exactly."""
    d = det4_int(rows)
    if d == 0:
        raise ValueError("singular 4x4 integer matrix")
    numers = []
    for col in range(4):
        mat = [list(r) for r in rows]
        for row_i in range(4):
            mat[row_i][col] = int(rhs[row_i])
        numers.append(det4_int(mat))
    if d < 0:
        d = -d
        numers = [-x for x in numers]
    return d, numers


def rank_q(rows):
    """Exact rank over Q using Fraction row reduction."""
    if not rows:
        return 0
    m = [[Fraction(x) for x in r] for r in rows]
    ncols = len(m[0])
    rank = 0
    for col in range(ncols):
        piv = next((r for r in range(rank, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        p = m[rank][col]
        for r in range(rank + 1, len(m)):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[rank])]
        rank += 1
        if rank == len(m):
            break
    return rank


def rank_int_fast(rows):
    """Exact rank over Q via scaled integer Gaussian elimination (zero Fraction overhead)."""
    if not rows:
        return 0
    m = [[int(x) for x in r] for r in rows]
    ncols = len(m[0])
    rank = 0
    for col in range(ncols):
        piv = next((r for r in range(rank, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        p = m[rank][col]
        for r in range(rank + 1, len(m)):
            v = m[r][col]
            if v:
                g = math.gcd(abs(p), abs(v))
                p_red, v_red = p // g, v // g
                row_r = m[r]
                row_p = m[rank]
                for c in range(col, ncols):
                    row_r[c] = row_r[c] * p_red - row_p[c] * v_red
        rank += 1
        if rank == len(m):
            break
    return rank


def solve_q(a, b):
    n = len(a)
    m = [list(map(Fraction, row)) + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular system")
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def nullspace_q(rows, ncols):
    """Exact nullspace over Q via incremental sparse-pivot RREF."""
    pivots = []
    rref_rows = []
    rref_nz = []
    for raw in rows:
        row = [Fraction(x) for x in raw]
        for prow, pcol, pnz in zip(rref_rows, pivots, rref_nz):
            f = row[pcol]
            if f:
                for c in pnz:
                    row[c] -= f * prow[c]
        pcol = next((c for c in range(ncols) if row[c] != 0), None)
        if pcol is None:
            continue
        p = row[pcol]
        if p != 1:
            row = [x / p if x else Fraction(0) for x in row]
        nz = [c for c in range(ncols) if row[c] != 0]
        # Back-substitute into existing RREF rows
        for idx_r, (prow, pnz) in enumerate(zip(rref_rows, rref_nz)):
            f = prow[pcol]
            if f:
                for c in nz:
                    prow[c] -= f * row[c]
                rref_nz[idx_r] = [c for c in range(ncols) if prow[c] != 0]
        # Insert keeping pivots sorted
        ins = 0
        while ins < len(pivots) and pivots[ins] < pcol:
            ins += 1
        pivots.insert(ins, pcol)
        rref_rows.insert(ins, row)
        rref_nz.insert(ins, nz)

    piv_set = set(pivots)
    free = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for f in free:
        vec = [Fraction(0)] * ncols
        vec[f] = Fraction(1)
        for prow, pc in zip(rref_rows, pivots):
            if prow[f]:
                vec[pc] = -prow[f]
        basis.append(vec)
    return basis


def inertia_q(matrix):
    m = [[Fraction(x) for x in row] for row in matrix]
    n = len(m)
    plus = minus = 0
    active = list(range(n))
    while active:
        piv = next((i for i in active if m[i][i] != 0), None)
        if piv is None:
            pair = next(((i, j) for i in active for j in active if i < j and m[i][j] != 0), None)
            if pair is None:
                break
            i, j = pair
            for k in range(n):
                m[i][k] += m[j][k]
            for k in range(n):
                m[k][i] += m[k][j]
            piv = i
        d = m[piv][piv]
        if d > 0:
            plus += 1
        else:
            minus += 1
        rest = [i for i in active if i != piv]
        for i in rest:
            if m[i][piv]:
                f = m[i][piv] / d
                for k in rest:
                    m[i][k] -= f * m[piv][k]
        for i in rest:
            m[i][piv] = m[piv][i] = Fraction(0)
        active = rest
    return plus, minus, n - plus - minus


def rank_gf2(rows, ncols):
    """Exact rank of a binary matrix over GF(2) using integer bitmasks."""
    if not rows:
        return 0
    pivots = {}
    for r in rows:
        mask = 0
        for c, v in enumerate(r):
            if int(v) & 1:
                mask |= 1 << c
        while mask:
            lsb = mask & -mask
            piv = pivots.get(lsb)
            if piv is None:
                pivots[lsb] = mask
                break
            mask ^= piv
    return len(pivots)


def is_consistent_gf2(rows, rhs, ncols):
    """Return True iff A x = rhs (mod 2) has a solution over GF(2)."""
    pivots = {}
    rhs_bit = 1 << ncols
    for r, b in zip(rows, rhs):
        mask = 0
        for c, v in enumerate(r):
            if int(v) & 1:
                mask |= 1 << c
        if int(b) & 1:
            mask |= rhs_bit
        while mask:
            lsb = mask & -mask
            if lsb == rhs_bit:
                return False
            piv = pivots.get(lsb)
            if piv is None:
                pivots[lsb] = mask
                break
            mask ^= piv
    return True


class ReflexivePolytope:
    """4D reflexive polytope verified against integral facet normals and Batyrev Hodge numbers."""

    def __init__(self, points, dual_points=None):
        self.points = [tuple(int(x) for x in p) for p in points]
        if self.points[0] != (0, 0, 0, 0):
            raise ValueError("origin must be index 0")
        arr = np.array(self.points, dtype=float)
        hull = ConvexHull(arr)
        normals = set()
        for eq in hull.equations:
            on = [i for i, p in enumerate(arr) if abs(float(np.dot(eq[:4], p)) + eq[4]) < 1e-7]
            basis = []
            for i in on:
                if rank_int_fast([self.points[j] for j in basis + [i]]) == len(basis) + 1:
                    basis.append(i)
                if len(basis) == 4:
                    break
            if len(basis) < 4:
                raise ValueError("degenerate hull facet")
            d, num = solve_4x4_int([self.points[i] for i in basis], [-1, -1, -1, -1])
            if any(x % d != 0 for x in num):
                raise ValueError("non-integral dual vertex")
            u = tuple(x // d for x in num)
            if any(dot_int(u, self.points[i]) != -1 for i in on):
                raise ValueError("facet hyperplane mismatch")
            normals.add(u)
        self.normals = sorted(normals)
        for p in self.points:
            if min(dot_int(u, p) for u in self.normals) < -1:
                raise ValueError("point outside polytope")
        self.tight = [
            frozenset(k for k, u in enumerate(self.normals) if dot_int(u, p) == -1)
            for p in self.points
        ]
        self.face_dim = [
            4 - rank_int_fast([self.normals[k] for k in t]) if t else 4
            for t in self.tight
        ]
        self.vertices = [i for i, d in enumerate(self.face_dim) if d == 0]
        self.active = [i for i in range(1, len(self.points)) if self.face_dim[i] <= 2]
        self.dual = self._compute_dual()
        if dual_points is not None:
            given = sorted(tuple(int(x) for x in p) for p in dual_points)
            if given != sorted(self.dual):
                raise ValueError("dual points mismatch")
        vert_pts = [self.points[i] for i in self.vertices]
        self.dual_tight = {
            u: frozenset(k for k, v in zip(self.vertices, vert_pts) if dot_int(u, v) == -1)
            for u in self.dual
        }
        self._verify_box()
        self._facet_cache = {}
        for u in self.normals:
            F = [i for i in self.active if dot_int(u, self.points[i]) == -1]
            vol = round(ConvexHull(np.array([[0, 0, 0, 0]] + [self.points[i] for i in F], float)).volume * 24)
            base = self.points[F[0]]
            diffs = [[p - q for p, q in zip(self.points[i], base)] for i in F]
            axes = next(c for c in combinations(range(4), 3) if rank_int_fast([[d[k] for k in c] for d in diffs]) == 3)
            self._facet_cache[u] = (F, vol, axes)

    def _box_points(self, verts, normals):
        lo = np.min(np.array(verts), axis=0)
        hi = np.max(np.array(verts), axis=0)
        grids = np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij")
        cand = np.stack([g.ravel() for g in grids], axis=1)
        ok = np.all(cand @ np.array(normals).T >= -1, axis=1)
        return {tuple(int(x) for x in row) for row in cand[ok]}

    def _verify_box(self):
        verts = [self.points[i] for i in self.vertices]
        if self._box_points(verts, self.normals) != set(self.points):
            raise ValueError("points != lattice points of polytope")

    def _compute_dual(self):
        verts = [self.points[i] for i in self.vertices]
        return sorted(self._box_points(self.normals, verts))

    def face_vertices(self, i):
        t = self.tight[i]
        return frozenset(v for v in self.vertices if t <= self.tight[v])

    def dual_interior_count(self, i):
        fv = self.face_vertices(i)
        return sum(1 for u in self.dual if self.dual_tight[u] == fv)

    def hodge(self):
        groups = {}
        for i, t in enumerate(self.tight):
            if t:
                groups.setdefault(t, []).append(i)
        facet_int = sum(len(v) for t, v in groups.items() if self.face_dim[v[0]] == 3)
        two_face = sum(len(v) * self.dual_interior_count(v[0]) for t, v in groups.items() if self.face_dim[v[0]] == 2)
        h11 = len(self.points) - 5 - facet_int + two_face

        dgroups = {}
        for u, t in self.dual_tight.items():
            if t:
                dgroups.setdefault(t, []).append(u)

        def drank(t):
            return rank_int_fast([self.points[v] for v in t])

        dfacet = sum(len(v) for t, v in dgroups.items() if drank(t) == 1)
        dtwo = 0
        for t, us in dgroups.items():
            if drank(t) == 2:
                edge_int = sum(1 for i in range(len(self.points)) if self.tight[i] and self.face_vertices(i) == t)
                dtwo += len(us) * edge_int
        h21 = len(self.dual) - 5 - dfacet + dtwo
        return h11, h21

    def braun(self, i):
        g = self.dual_interior_count(i)
        d = self.face_dim[i]
        if d == 0:
            return (1, 0, g)
        if d == 1:
            return (1, g, 0)
        if d == 2:
            return (1 + g, 0, 0)
        return (0, 0, 0)


def class_rank(active, points, subset):
    pos = {r: k for k, r in enumerate(active)}
    rows = []
    for j in sorted(set(subset)):
        row = [0] * len(active)
        row[pos[j]] = 1
        rows.append(row)
    for a in range(4):
        rows.append([points[r][a] for r in active])
    return rank_int_fast(rows) - 4


def enumerate_p2_triangles(P: ReflexivePolytope, op: list[int], h11: int):
    """Complete polytope-level screen for 2-face interior points s admitting a P2 triangle."""
    groups = {}
    for i in P.active:
        if P.face_dim[i] == 2:
            groups.setdefault(P.tight[i], []).append(i)
    out = []
    op_set = set(op)
    rank_cache = {}
    for tight_set, interior in sorted(groups.items(), key=lambda kv: min(kv[1])):
        members = [i for i in P.active if tight_set <= P.tight[i]]
        base = P.points[members[0]]
        diffs = [[x - y for x, y in zip(P.points[i], base)] for i in members]
        pair = next((a, b) for a, b in combinations(range(4), 2) if rank_int_fast([[d[a], d[b]] for d in diffs]) == 2)
        xy = {i: (P.points[i][pair[0]], P.points[i][pair[1]]) for i in members}

        def orient(p, q, r):
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

        for s in sorted(interior):
            comps = 1 + P.dual_interior_count(s)
            others = [i for i in members if i != s]
            for a, b, c in combinations(others, 3):
                A, B, C = xy[a], xy[b], xy[c]
                area = orient(A, B, C)
                if area == 0:
                    continue
                sgn = 1 if area > 0 else -1
                S = xy[s]
                if not (sgn * orient(A, B, S) > 0 and sgn * orient(B, C, S) > 0 and sgn * orient(C, A, S) > 0):
                    continue
                clean = True
                for q in others:
                    if q in (a, b, c):
                        continue
                    Q = xy[q]
                    if sgn * orient(A, B, Q) >= 0 and sgn * orient(B, C, Q) >= 0 and sgn * orient(C, A, Q) >= 0:
                        clean = False
                        break
                if clean:
                    hit_key = frozenset(op_set & {a, b, c, s})
                    if hit_key not in rank_cache:
                        rest = sorted(op_set - hit_key)
                        rank_cache[hit_key] = class_rank(P.active, P.points, rest)
                    rk = rank_cache[hit_key]
                    is_bary = all(
                        3 * x == y1 + y2 + y3
                        for x, y1, y2, y3 in zip(P.points[s], P.points[a], P.points[b], P.points[c])
                    )
                    out.append({
                        "ray": s,
                        "components": comps,
                        "triangle": [a, b, c],
                        "barycentre": is_bary,
                        "op_rank_without_star": rk,
                        "strict_ready": rk == h11 - 1,
                        "tight_facets": sorted(tight_set),
                    })
    return out


def p2_lifting_heights(
    P: ReflexivePolytope,
    s: int,
    tri: list[int],
    variant: int = 0,
    op_set: set[int] | None = None,
    tie_seed: int = 0,
) -> dict[int, int]:
    """Construct exact integer heights forcing (a,b,s),(b,c,s),(c,a,s) inside the 2-face of s.

    Uses integer barycentric slack on the 2-face F2 containing s and separation off F2,
    plus a non-diagonal strictly convex quadratic perturbation and deterministic nonlinear
    jitter to break axis-aligned parallelogram coplanarities cleanly.
    variant=0: standard anisotropic convex quadratic perturbation.
    variant=1: condenser-avoiding lift (pushes published condensers off F2 higher).
    """
    a, b, c = tri
    t_set = P.tight[s]
    f2_members = [i for i in P.active if t_set <= P.tight[i]]
    pa, pb, pc = P.points[a], P.points[b], P.points[c]
    e1 = [pb[k] - pa[k] for k in range(4)]
    e2 = [pc[k] - pa[k] for k in range(4)]
    ax = next((i, j) for i, j in combinations(range(4), 2) if e1[i] * e2[j] - e1[j] * e2[i] != 0)
    i0, i1 = ax
    det2 = e1[i0] * e2[i1] - e1[i1] * e2[i0]

    denom = abs(det2)
    sgn2 = 1 if det2 > 0 else -1
    h_tri = {}
    for p in f2_members:
        dx = P.points[p][i0] - pa[i0]
        dy = P.points[p][i1] - pa[i1]
        num1 = sgn2 * (dx * e2[i1] - dy * e2[i0])
        num2 = sgn2 * (e1[i0] * dy - e1[i1] * dx)
        num0 = denom - num1 - num2
        h_tri[p] = max(0, -num0, -num1, -num2)

    # Exact interior barycentric numerators of s inside (a, b, c)
    s_dx = P.points[s][i0] - pa[i0]
    s_dy = P.points[s][i1] - pa[i1]
    s_num1 = sgn2 * (s_dx * e2[i1] - s_dy * e2[i0])
    s_num2 = sgn2 * (e1[i0] * s_dy - e1[i1] * s_dx)
    s_num0 = denom - s_num1 - s_num2
    min_num_s = max(1, min(s_num0, s_num1, s_num2))

    if variant == 0:
        w = (1, 2, 3, 5)
        lw = (1, 2, 3, 5)
    else:
        w = (11, 7, 3, 2)
        lw = (5, -3, 2, -1)

    def _qform(pt):
        lin = lw[0] * pt[0] + lw[1] * pt[1] + lw[2] * pt[2] + lw[3] * pt[3]
        return sum(w[d] * pt[d] * pt[d] for d in range(4)) + lin * lin

    max_q = max(_qform(P.points[i]) for i in P.active) + 1
    tri_scale = max(10**5, 8 * 2000 * max_q)
    delta_s = min(tri_scale // 4, (tri_scale * min_num_s) // 2)
    max_tri_h = max(h_tri.values(), default=1)
    off_scale = max(10**7, 8 * tri_scale * (max_tri_h + 1))

    heights = {}
    star_four = {a, b, c, s}
    for i in P.active:
        pt = P.points[i]
        g_f2 = sum(dot_int(P.normals[k], pt) + 1 for k in t_set)
        q_val = _qform(pt)
        x = i + 1 + 17 * tie_seed
        jitter = 0 if i in star_four else ((x * x * 131 + x * 73 + (x * x * x) % 1993) % 1997) + 1
        s_drop = -delta_s if i == s else 0
        val = off_scale * g_f2 + tri_scale * h_tri.get(i, 0) + s_drop + (2000 * q_val + jitter)
        heights[i] = int(val)
    return heights


def p2_ads_background_heights(
    P: ReflexivePolytope,
    s: int,
    tri: list[int],
    h_ads: dict[int, int],
    tie_seed: int = 0,
) -> dict[int, int]:
    """Local P2 lifting atop the published MMNS AdS height vector off F2."""
    a, b, c = tri
    t_set = P.tight[s]
    f2_members = [i for i in P.active if t_set <= P.tight[i]]
    pa, pb, pc = P.points[a], P.points[b], P.points[c]
    e1 = [pb[k] - pa[k] for k in range(4)]
    e2 = [pc[k] - pa[k] for k in range(4)]
    i0, i1 = next((i, j) for i, j in combinations(range(4), 2) if e1[i] * e2[j] - e1[j] * e2[i] != 0)
    det2 = e1[i0] * e2[i1] - e1[i1] * e2[i0]
    denom = abs(det2)
    sgn2 = 1 if det2 > 0 else -1
    h_tri = {}
    for p in f2_members:
        dx, dy = P.points[p][i0] - pa[i0], P.points[p][i1] - pa[i1]
        n1 = sgn2 * (dx * e2[i1] - dy * e2[i0])
        n2 = sgn2 * (e1[i0] * dy - e1[i1] * dx)
        n0 = denom - n1 - n2
        h_tri[p] = max(0, -n0, -n1, -n2)
    s_dx, s_dy = P.points[s][i0] - pa[i0], P.points[s][i1] - pa[i1]
    sn1 = sgn2 * (s_dx * e2[i1] - s_dy * e2[i0])
    sn2 = sgn2 * (e1[i0] * s_dy - e1[i1] * s_dx)
    sn0 = denom - sn1 - sn2
    min_ns = max(1, min(sn0, sn1, sn2))
    max_ads = max(abs(int(v)) for v in h_ads.values()) + 1
    tri_scale = max(10**5, 8 * max_ads)
    delta_s = min(tri_scale // 4, (tri_scale * min_ns) // 2)
    off_scale = max(10**7, 8 * tri_scale * (max(h_tri.values(), default=1) + 1))

    heights = {}
    star_four = {a, b, c, s}
    for i in P.active:
        g_f2 = sum(dot_int(P.normals[k], P.points[i]) + 1 for k in t_set)
        jitter = 0 if (tie_seed == 0 or i in star_four) else ((i + 1 + 17 * tie_seed) ** 2 * 131) % 997 + 1
        heights[i] = int(off_scale * g_f2 + tri_scale * h_tri.get(i, 0) + (-delta_s if i == s else 0) + int(h_ads[i]) + jitter)
    return heights


def _lift_certified_int(points, F, h, cell):
    if len(set(cell)) != 4:
        return False
    rows = [points[i] for i in cell]
    d = det4_int(rows)
    if d == 0:
        return False
    denom, num = solve_4x4_int(rows, [h[i] for i in cell])
    for q in F:
        if q in cell:
            continue
        if denom * h[q] - dot_int(num, points[q]) <= 0:
            return False
    return True


_HULL_STRATEGIES = (
    ("affine_reduced", True, None),
    ("affine_reduced_Qt", True, "Qt Qbb Qc"),
    ("affine_reduced_Q12", True, "Qt Qbb Qc Q12"),
    ("plain", False, None),
    ("affine_reduced_QJ", True, "QJ Qbb Qc"),
)


def _facet_lower_cells_int(points, F, h, axes, strategy):
    _, reduce_affine, options = _HULL_STRATEGIES[strategy]
    coords = np.array([[points[i][k] for k in axes] for i in F], dtype=float)
    if reduce_affine:
        hv = [Fraction(h[i]) for i in F]
        idx = [0]
        for k in range(1, len(F)):
            trial = idx + [k]
            if rank_int_fast([[points[F[j]][a] - points[F[idx[0]]][a] for a in axes] for j in trial[1:]]) == len(trial) - 1:
                idx = trial
            if len(idx) == 4:
                break
        A = [[Fraction(1)] + [Fraction(points[F[j]][a]) for a in axes] for j in idx]
        coef = solve_q(A, [hv[j] for j in idx])
        red = [hv[j] - coef[0] - sum(coef[1 + m] * points[F[j]][a] for m, a in enumerate(axes)) for j in range(len(F))]
        scale = max((abs(x) for x in red), default=Fraction(1)) or Fraction(1)
        hcol = [float(x / scale) for x in red]
    else:
        hcol = [float(h[i]) for i in F]
    lifted = np.column_stack([coords, np.array(hcol, dtype=float)])
    try:
        hull = ConvexHull(lifted, qhull_options=options) if options else ConvexHull(lifted)
    except Exception:
        return None
    cells = set()
    for eq, simplex in zip(hull.equations, hull.simplices):
        if eq[3] >= -1e-12:
            continue
        cells.add(tuple(sorted(F[k] for k in simplex)))
    return cells


def star_triangulation_int(P: ReflexivePolytope, heights: dict[int, int]):
    """Exact certified regular fine star triangulation from integer heights."""
    points = P.points
    cones = set()
    for u in P.normals:
        F, facet_vol, axes = P._facet_cache[u]
        if len(F) == 4:
            cones.add(tuple(sorted(F)))
            continue
        for strat in range(len(_HULL_STRATEGIES)):
            cells = _facet_lower_cells_int(points, F, heights, axes, strat)
            if (
                cells is not None
                and sum(abs(det4_int([points[i] for i in c])) for c in cells) == facet_vol
                and all(_lift_certified_int(points, F, heights, c) for c in cells)
            ):
                cones.update(cells)
                break
        else:
            raise ValueError(f"failed exact lifting certification on facet {u}")

    certified = sorted(cones)
    walls = {}
    for cone in certified:
        for w in combinations(cone, 3):
            walls.setdefault(w, []).append(cone)
    if any(len(v) != 2 for v in walls.values()):
        raise ValueError("wall pairing failed")
    used = {i for c in certified for i in c}
    if used != set(P.active):
        raise ValueError("triangulation not fine on active points")
    return certified, walls


def verify_p2_star_in_frst(cones, s: int, tri: list[int]) -> tuple[bool, list[int]]:
    """Verify 2-face star of s equals edges {(a,s),(b,s),(c,s)} and return 1-ring neighbours of s."""
    a, b, c = tri
    target_pairs = {frozenset((a, b, s)), frozenset((b, c, s)), frozenset((c, a, s))}
    seen_s_tris = set()
    nbrs = set()
    for cone in cones:
        if s in cone:
            for x in cone:
                if x != s:
                    nbrs.add(x)
            for sub in combinations(cone, 3):
                if s in sub:
                    seen_s_tris.add(frozenset(sub))
    # Every 2-face sub-triangle of s in target_pairs must appear in cones
    ok_star = target_pairs <= seen_s_tris
    # And no other point in F2 may share a 2-cone with s: checked by caller via f2_set
    return ok_star, sorted(nbrs)


def exact_surface_screen(P: ReflexivePolytope, cones, s: int, op: list[int], o7s: list[int]) -> dict:
    """Exact CY3 hypersurface intersection screen restricted to star(s) cones.

    Since every recursion path in Ring.kappa(i, j, s) keeps s in support, cones not
    containing s never enter Ring.A(..., s, ...). This computes exact S^3, c2.S, rank_G,
    true CY3 meeting set `meet`, exact d_pub, and exact O7 intersections on X in ~1 ms.
    """
    s_cones = [c for c in cones if s in c]
    s_ring = Ring(P.points, s_cones)
    nb = s_ring.neighbours(s)
    idx = [s] + nb
    G = [[s_ring.kappa(i, j, s) for j in idx] for i in idx]
    meet = {idx[a] for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))}
    meet.discard(s)
    keep = [a for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))]
    Gk = [[G[a][b] for b in keep] for a in keep]
    r_rank = rank_q(Gk) if Gk else 0
    S3 = s_ring.kappa(s, s, s)
    c2S = s_ring.c2_dot(s)
    chi_O = (2 * S3 + c2S) / 12
    disjoint_pub = sorted(set(op) - meet - {s})
    d_pub = class_rank(P.active, P.points, disjoint_pub)
    o7_meet = sorted(set(o7s) & (meet | {s}))
    return {
        "S3": int(S3),
        "c2S": int(c2S),
        "chi_O": str(chi_O),
        "rank_G": r_rank,
        "n_nbrs": len(nb),
        "n_meet": len(meet),
        "meet": sorted(meet),
        "cond_meet": sorted(meet & set(op)),
        "d_pub": d_pub,
        "o7_meet": o7_meet,
    }


class Ring:
    """Exact CY triple intersections via ambient linear-relation recursion."""

    def __init__(self, points, cones):
        self.v = points
        self.link = {}
        self.mult = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(det4_int([points[i] for i in cone]))
            for k in range(1, 5):
                for sub in combinations(cone, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cone) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._m_vec_cache = lru_cache(maxsize=None)(self._m_vector_uncached)
        self._kappa = {}

    def _m_vector_uncached(self, i, others):
        rows = [self.v[u] for u in others]
        basis = nullspace_q(rows, 4) if rows else [[Fraction(int(k == j)) for k in range(4)] for j in range(4)]
        vi = self.v[i]
        for m in basis:
            if m[0] * vi[0] + m[1] * vi[1] + m[2] * vi[2] + m[3] * vi[3] != 0:
                return tuple(m)
        raise ValueError("non-simplicial cone")

    def _ambient(self, mono):
        support = frozenset(mono)
        if support not in self.link:
            return Fraction(0)
        if len(support) == 4:
            return Fraction(1, self.mult[support])
        counts = {x: mono.count(x) for x in support}
        i = min(x for x, cnt in counts.items() if cnt >= 2)
        m = self._m_vec_cache(i, tuple(sorted(support - {i})))
        m0, m1, m2, m3 = m
        rest = list(mono)
        rest.remove(i)
        total = Fraction(0)
        for rho in self.link[support]:
            vr = self.v[rho]
            c = m0 * vr[0] + m1 * vr[1] + m2 * vr[2] + m3 * vr[3]
            if c:
                total += c * self._A(tuple(sorted(rest + [rho])))
        vi = self.v[i]
        denom = m0 * vi[0] + m1 * vi[1] + m2 * vi[2] + m3 * vi[3]
        return -total / denom

    def A(self, *mono):
        return self._A(tuple(sorted(mono)))

    def kappa(self, i, j, k):
        key = tuple(sorted((i, j, k)))
        if key in self._kappa:
            return self._kappa[key]
        support = frozenset(key)
        if support not in self.link:
            val = Fraction(0)
        else:
            val = sum((self.A(*key, l) for l in support | self.link[support]), Fraction(0))
        self._kappa[key] = val
        return val

    def neighbours(self, s):
        return sorted(self.link.get(frozenset([s]), set()))

    def c2_dot(self, k):
        nbrs = [k] + self.neighbours(k)
        total = Fraction(0)
        for a, b in combinations(sorted(set(nbrs)), 2):
            total += self.kappa(a, b, k)
        return total


def contraction_and_isolation_cert(
    P: ReflexivePolytope,
    cones,
    walls,
    ring: Ring,
    s: int,
    op: list[int],
    o7s: list[int],
):
    """Exact point-contraction LP + exact isolation + O7 intersection + GF(2) Freed-Witten check."""
    from scipy.optimize import linprog

    active = P.active
    pos = {r: k for k, r in enumerate(active)}
    n = len(active)

    nb = ring.neighbours(s)
    idx = [s] + nb
    G = [[ring.kappa(i, j, s) for j in idx] for i in idx]
    meet = {idx[a] for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))}
    meet.discard(s)
    keep = [a for a in range(len(idx)) if any(G[a][b] for b in range(len(idx)))]
    Gk = [[G[a][b] for b in keep] for a in keep]
    idxk = [idx[a] for a in keep]
    r_rank = rank_q(Gk) if Gk else 0
    npos, nneg, nzero = inertia_q(Gk) if Gk else (0, 0, 0)

    S3 = ring.kappa(s, s, s)
    c2S = ring.c2_dot(s)
    chi_O = (2 * S3 + c2S) / 12
    disjoint_pub = sorted(set(op) - meet - {s})
    d_pub = class_rank(active, P.points, disjoint_pub)

    # O7 intersections with S
    o7_meet = sorted(set(o7s) & (meet | {s}))
    o7_nonzero_pairings = [j for j in o7_meet if any(ring.kappa(j, a, s) != 0 for a in idx)]

    # Exact GF(2) Freed-Witten check: can B = (1/2) sum_a b_a D_a satisfy:
    # (2B + D_s) . D_s . D_j == 0 (mod 2) for j in idx, AND
    # (2B + D_k) . D_k . D_j == 0 (mod 2) for all disjoint_pub condensers k?
    fw_rows, fw_rhs = [], []
    fw_integral = True

    def _kappa_mod2(a, b, c):
        nonlocal fw_integral
        val = ring.kappa(a, b, c)
        if val.denominator != 1:
            fw_integral = False
            return None
        return int(val) & 1

    # Check S parity condition
    for j in idx:
        if any(ring.kappa(a, j, s) != 0 for a in idx):
            row = [0] * n
            for a in idx:
                bit = _kappa_mod2(a, j, s)
                if bit is None:
                    break
                if bit:
                    row[pos[a]] = 1
            rhs_b = _kappa_mod2(s, j, s)
            if not fw_integral:
                break
            fw_rows.append(row)
            fw_rhs.append(rhs_b)
    # Check disjoint condensers
    if fw_integral:
        for k in disjoint_pub:
            nbk = [k] + ring.neighbours(k)
            for j in nbk:
                row = [0] * n
                for a in nbk:
                    bit = _kappa_mod2(a, j, k)
                    if bit is None:
                        break
                    if bit:
                        row[pos[a]] = 1
                rhs_b = _kappa_mod2(k, j, k)
                if not fw_integral:
                    break
                if any(row) or rhs_b:
                    fw_rows.append(row)
                    fw_rhs.append(rhs_b)
            if not fw_integral:
                break
    fw_compatible = is_consistent_gf2(fw_rows, fw_rhs, n) if fw_integral else False

    # Ambient-nef contraction LP
    eq_rows = []
    for j in idxk:
        row = [Fraction(0)] * n
        for rho in idx:
            v = ring.kappa(rho, j, s)
            if v:
                row[pos[rho]] += v
        eq_rows.append(row)

    wall_list = sorted(walls)
    wall_face_dim = {}
    for w in wall_list:
        common = P.tight[w[0]] & P.tight[w[1]] & P.tight[w[2]]
        wall_face_dim[w] = 4 - (rank_int_fast([P.normals[k] for k in common]) if common else 0)

    wrows = []
    for wall in wall_list:
        row = [Fraction(0)] * n
        for rho in set(wall) | ring.link[frozenset(wall)]:
            row[pos[rho]] += ring.A(rho, *wall)
        wrows.append(row)

    basis = nullspace_q(eq_rows, n)
    contraction_status = "INFEASIBLE"
    killed_surfaces = []
    forced_surfaces = []
    if basis:
        from scipy.sparse import csc_matrix, eye as sp_eye, hstack as sp_hstack, vstack as sp_vstack

        Nmat = np.array([[float(x) for x in b] for b in basis]).T
        Bmat = np.array([[float(x) for x in r] for r in wrows]) @ Nmat
        kdim = Nmat.shape[1]
        m = len(wrows)
        B_sp = csc_matrix(-Bmat)
        Z_sp = csc_matrix((m, m))
        I_sp = sp_eye(m, format="csc")
        A_ub = sp_vstack([sp_hstack([B_sp, Z_sp]), sp_hstack([B_sp, I_sp])], format="csc")
        b_ub = np.zeros(2 * m, dtype=float)
        res = linprog(
            [0.0] * kdim + [-1.0] * m,
            A_ub=A_ub,
            b_ub=b_ub,
            bounds=[(None, None)] * kdim + [(0.0, 1.0)] * m,
            method="highs",
        )
        if res.status == 0:
            c_vec = res.x[:kdim]
            vals = Bmat @ c_vec
            zero_walls = [i for i, val in enumerate(vals) if abs(val) < 1e-7]
            # Exact solve pinning zero walls = 0 and maximizing strictly positive slack
            exact_eq = eq_rows + [wrows[i] for i in zero_walls]
            basis2 = nullspace_q(exact_eq, n)
            if basis2:
                N2 = np.array([[float(x) for x in b] for b in basis2]).T
                pos_walls = [i for i in range(m) if i not in zero_walls]
                if pos_walls:
                    B2 = np.array([[float(x) for x in wrows[i]] for i in pos_walls]) @ N2
                    k2 = N2.shape[1]
                    res2 = linprog(
                        [0.0] * k2,
                        A_ub=-B2,
                        b_ub=[-1.0] * len(pos_walls),
                        bounds=[(None, None)] * k2,
                        method="highs",
                    )
                    if res2.status == 0:
                        psi = None
                        ok_j = ok_w = False
                        for lim in (10**4, 10**6, 10**9):
                            c2_exact = [Fraction(float(x)).limit_denominator(lim) for x in res2.x]
                            cand_psi = [
                                sum((basis2[a][i] * c2_exact[a] for a in range(len(basis2))), Fraction(0))
                                for i in range(n)
                            ]
                            ok_j = all(dot_q(r, cand_psi) == 0 for r in eq_rows)
                            ok_w = all(dot_q(r, cand_psi) >= 0 for r in wrows) and any(dot_q(r, cand_psi) > 0 for r in wrows)
                            if ok_j and ok_w:
                                psi = cand_psi
                                break
                        if ok_j and ok_w and psi is not None:
                            # Orbit finiteness check: every face sigma with s not in sigma and dim <= 2
                            zero_w_set = {wall_list[i] for i in zero_walls if s not in wall_list[i] and wall_face_dim[wall_list[i]] <= 2}
                            if not zero_w_set:
                                contraction_status = "CERTIFIED"
                            else:
                                mC = {}

                                def get_mC(cone):
                                    if cone not in mC:
                                        if all(psi[pos[i]].denominator == 1 for i in cone):
                                            denom, num = solve_4x4_int([P.points[i] for i in cone], [-int(psi[pos[i]]) for i in cone])
                                            mC[cone] = [Fraction(num[k], denom) for k in range(4)]
                                        else:
                                            mC[cone] = solve_q([P.points[i] for i in cone], [-psi[pos[i]] for i in cone])
                                    return mC[cone]

                                cone_sets = [(c, set(c)) for c in cones]
                                # Check dual-face rank on orbits of zero walls
                                sigmas = set()
                                for w in zero_w_set:
                                    for d in (1, 2):
                                        for sub in combinations(w, d):
                                            sigmas.add(sub)
                                orbit_ok = True
                                for sigma in sigmas:
                                    sig_set = set(sigma)
                                    cs = [c for c, cset in cone_sets if sig_set <= cset]
                                    common = frozenset.intersection(*(P.tight[i] for i in sigma))
                                    fdim = 4 - rank_int_fast([P.normals[k] for k in common]) if common else 4
                                    if fdim > 2:
                                        continue
                                    m0 = get_mC(cs[0])
                                    diffs = [[x - y for x, y in zip(get_mC(c), m0)] for c in cs[1:]]
                                    if (rank_q(diffs) if diffs else 0) < 4 - len(sigma):
                                        # Check 2-face escape
                                        if fdim == 2:
                                            t2 = common
                                            f2_vecs = [
                                                [P.points[j][k] - P.points[sigma[0]][k] for k in range(4)]
                                                for j in active if t2 <= P.tight[j]
                                            ]
                                            if rank_int_fast(f2_vecs + diffs) >= 4 - len(sigma):
                                                continue
                                        orbit_ok = False
                                        break
                                contraction_status = "CERTIFIED" if orbit_ok else "NOT_BIG"

                            if contraction_status == "CERTIFIED":
                                psi_map = {r: psi[pos[r]] for r in active}

                                def jdd(a, b):
                                    sup = {a, b} | ring.link.get(frozenset((a, b)), set())
                                    return sum((psi_map[r] * ring.kappa(r, a, b) for r in sup), Fraction(0))

                                def func_row(a, b):
                                    row = [Fraction(0)] * n
                                    for r in {a, b} | ring.link.get(frozenset((a, b)), set()):
                                        row[pos[r]] += ring.kappa(r, a, b)
                                    return row

                                s_rows = [func_row(j, s) for j in idxk]
                                s_rk = rank_q(s_rows)
                                for x in active:
                                    if x == s:
                                        continue
                                    nbx = [x] + ring.neighbours(x)
                                    if all(jdd(j, x) == 0 for j in nbx):
                                        killed_surfaces.append(x)
                                        if rank_q(s_rows + [func_row(j, x) for j in nbx]) == s_rk:
                                            forced_surfaces.append(x)
                    else:
                        contraction_status = "NOT_BIG"

    return {
        "ray": s,
        "S3": int(S3),
        "c2S": int(c2S),
        "chi_O": str(chi_O),
        "rank_G": r_rank,
        "inertia": [npos, nneg, nzero],
        "n_meet": len(meet),
        "d_pub": d_pub,
        "o7_meet_rays": o7_meet,
        "o7_nonzero_pairings": o7_nonzero_pairings,
        "fw_compatible_gf2": fw_compatible,
        "contraction_status": contraction_status,
        "killed_surfaces": killed_surfaces,
        "forced_surfaces_exact": forced_surfaces,
        "isolated": (contraction_status == "CERTIFIED" and len(killed_surfaces) == 0 and len(forced_surfaces) == 0),
    }
