"""Independent exact 4d reflexive polytope, P2/dP1 screen, FRST, point-contraction,
and mirror-dual period-geometry engine for Wave 25 Lane B1.

All headline algebraic checks (facet normals, lattice points, Batyrev Hodge numbers,
favorability, Braun rigid cohomology, lifting certificates, triple intersections,
Gram ranks/inertias, ambient-nef point-contraction certificates, and mirror triple
intersections) are performed in exact Python int / Fraction arithmetic. Floating-point
ConvexHull and HiGHS LP are used purely as proposal oracles verified exactly afterwards.
"""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull


# ---------------------------------------------------------------- exact linear algebra

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _frac_rows(rows):
    return [[Fraction(x) for x in row] for row in rows]


def rank_q(rows) -> int:
    m = _frac_rows(rows)
    if not m:
        return 0
    rank, ncols = 0, len(m[0])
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


def det_q(rows) -> Fraction:
    m = _frac_rows(rows)
    n, d = len(m), Fraction(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            m[col], m[piv] = m[piv], m[col]
            d = -d
        p = m[col][col]
        d *= p
        for r in range(col + 1, n):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[col])]
    return d


def solve_q(a, b) -> list[Fraction]:
    n = len(a)
    m = [list(map(Fraction, row)) + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular linear system")
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def nullspace_q(rows, ncols: int) -> list[list[Fraction]]:
    m = _frac_rows(rows)
    pivots, rank = [], 0
    for col in range(ncols):
        piv = next((r for r in range(rank, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        p = m[rank][col]
        m[rank] = [x / p for x in m[rank]]
        for r in range(len(m)):
            if r != rank and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[rank])]
        pivots.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for f in free:
        vec = [Fraction(0)] * ncols
        vec[f] = Fraction(1)
        for r, pc in enumerate(pivots):
            vec[pc] = -m[r][f]
        basis.append(vec)
    return basis


def inertia_q(matrix) -> tuple[int, int, int]:
    m = _frac_rows(matrix)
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


def rank_q_int(rows: list[list[int]]) -> int:
    """Exact rank over Q using fraction-free integer Gaussian elimination (zero overflow in Python int)."""
    if not rows:
        return 0
    m = [list(r) for r in rows]
    nrows = len(m)
    ncols = len(m[0])
    rank = 0
    for col in range(ncols):
        piv = next((r for r in range(rank, nrows) if m[r][col] != 0), None)
        if piv is None:
            continue
        if piv != rank:
            m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][col]
        pr = m[rank]
        for r in range(rank + 1, nrows):
            rv = m[r][col]
            if rv != 0:
                g = math.gcd(abs(pv), abs(rv))
                a = pv // g
                b = rv // g
                row_r = m[r]
                for c in range(col, ncols):
                    row_r[c] = a * row_r[c] - b * pr[c]
        rank += 1
        if rank == nrows:
            break
    return rank


def class_rank(active: list[int], points: list[tuple[int, ...]], subset) -> int:
    """Exact Picard class rank of subset via block-elimination duality:
    rank([V; E_subset]) - 4 = |subset_in_active| + rank(V_{active \\ subset}) - 4.
    Exact over Q and O(4 * |missing|) instead of O(|active|^3).
    """
    active_set = set(active)
    sub_in = {j for j in subset if j in active_set}
    missing = [r for r in active if r not in sub_in]
    if not missing:
        return len(sub_in) - 4
    sub_v = [[int(points[r][a]) for r in missing] for a in range(4)]
    return len(sub_in) + rank_q_int(sub_v) - 4


def _mat_mul_int(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def _inv_unimodular_4(U):
    inv_f = [solve_q(U, [1 if i == j else 0 for i in range(4)]) for j in range(4)]
    res = [[int(inv_f[j][i]) for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            if inv_f[j][i].denominator != 1:
                raise ValueError("Matrix is not unimodular")
    return res


def _lll_reduce_4d(verts: list[tuple[int, int, int, int]]) -> tuple[list[list[int]], list[list[int]]]:
    """Find a unimodular transform T in GL(4, Z) that makes the bounding box of verts compact."""
    # Start with identity; greedily apply integer shear steps to reduce max-norm of vertices
    T = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    pts = [list(v) for v in verts]

    def box_vol(ps):
        vol = 1
        for d in range(4):
            xs = [p[d] for p in ps]
            vol *= (max(xs) - min(xs) + 1)
        return vol

    cur_vol = box_vol(pts)
    for _ in range(40):
        improved = False
        for i in range(4):
            for j in range(4):
                if i == j:
                    continue
                # Estimate best integer k to subtract k * col_j from col_i
                num = sum(p[i] * p[j] for p in pts)
                den = sum(p[j] * p[j] for p in pts)
                if den == 0:
                    continue
                k_est = round(num / den)
                for k in sorted({k_est, k_est - 1, k_est + 1, 1, -1}, key=abs):
                    if k == 0:
                        continue
                    cand = [list(p) for p in pts]
                    for p in cand:
                        p[i] -= k * p[j]
                    v = box_vol(cand)
                    if v < cur_vol:
                        pts = cand
                        for c in range(4):
                            T[i][c] -= k * T[j][c]
                        cur_vol = v
                        improved = True
                        break
        if not improved:
            break
    T_inv = _inv_unimodular_4(T)
    return T, T_inv


def enumerate_lattice_points_4d(
    verts: list[tuple[int, int, int, int]],
    normals: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    """Exact enumeration of {p in Z^4 : <u, p> >= -1 for all u in normals}."""
    T, T_inv = _lll_reduce_4d(verts)
    # Transformed vertices p' = T p; transformed normals u' = u T_inv so <u', p'> = <u, p>
    t_verts = [tuple(sum(T[i][c] * v[c] for c in range(4)) for i in range(4)) for v in verts]
    t_norms = [tuple(sum(u[c] * T_inv[c][j] for c in range(4)) for j in range(4)) for u in normals]

    # Exact integer bounds per coordinate in transformed space
    lo = [min(v[d] for v in t_verts) for d in range(4)]
    hi = [max(v[d] for v in t_verts) for d in range(4)]
    box_size = math.prod(hi[d] - lo[d] + 1 for d in range(4))

    found_t: list[tuple[int, int, int, int]] = []
    if box_size <= 2_500_000:
        arr_n = np.array(t_norms, dtype=np.int64)
        # Vectorize over last 2 coordinates per (x0, x1) slice
        x2_vals = np.arange(lo[2], hi[2] + 1, dtype=np.int64)
        x3_vals = np.arange(lo[3], hi[3] + 1, dtype=np.int64)
        g2, g3 = np.meshgrid(x2_vals, x3_vals, indexing="ij")
        g2f = g2.ravel()
        g3f = g3.ravel()
        c23 = g2f[:, None] * arr_n[:, 2][None, :] + g3f[:, None] * arr_n[:, 3][None, :]
        for x0 in range(lo[0], hi[0] + 1):
            c0 = x0 * arr_n[:, 0]
            for x1 in range(lo[1], hi[1] + 1):
                c01 = c0 + x1 * arr_n[:, 1]
                ok = np.all(c23 + c01[None, :] >= -1, axis=1)
                if np.any(ok):
                    for a2, a3 in zip(g2f[ok].tolist(), g3f[ok].tolist()):
                        found_t.append((x0, x1, a2, a3))
    else:
        # Exact recursive LP/slice pruning for large boxes
        # Precompute exact bounds on x0, then x1(x0), x2(x0,x1), x3(x0,x1,x2) via inequalities
        for x0 in range(lo[0], hi[0] + 1):
            for x1 in range(lo[1], hi[1] + 1):
                for x2 in range(lo[2], hi[2] + 1):
                    # Exact rational interval for x3 from <u', (x0,x1,x2,x3)> >= -1
                    lb, ub = lo[3], hi[3]
                    feasible = True
                    for u0, u1, u2, u3 in t_norms:
                        rhs = -1 - u0 * x0 - u1 * x1 - u2 * x2
                        if u3 == 0:
                            if rhs > 0:
                                feasible = False
                                break
                        elif u3 > 0:
                            # u3 * x3 >= rhs => x3 >= ceil(rhs / u3)
                            val = (rhs + u3 - 1) // u3
                            if val > lb:
                                lb = val
                        else:
                            # u3 * x3 >= rhs => (-u3) * x3 <= -rhs => x3 <= floor(-rhs / -u3)
                            val = (-rhs) // (-u3)
                            if val < ub:
                                ub = val
                        if lb > ub:
                            feasible = False
                            break
                    if feasible:
                        for x3 in range(lb, ub + 1):
                            found_t.append((x0, x1, x2, x3))

    # Map back via T_inv and verify exact <u, p> >= -1 in Python int arithmetic
    pts: list[tuple[int, int, int, int]] = []
    for pt in found_t:
        orig = tuple(sum(T_inv[i][c] * pt[c] for c in range(4)) for i in range(4))
        if all(dot(u, orig) >= -1 for u in normals):
            pts.append(orig)
    pts_set = set(pts)
    if (0, 0, 0, 0) not in pts_set:
        raise ValueError("Origin missing from reflexive polytope")
    pts_set.discard((0, 0, 0, 0))
    return [(0, 0, 0, 0)] + sorted(pts_set)


def compute_exact_facet_normals(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    arr = np.array(verts, dtype=float)
    hull = ConvexHull(arr)
    normals: set[tuple[int, int, int, int]] = set()
    for eq in hull.equations:
        on = [i for i, p in enumerate(arr) if abs(float(np.dot(eq[:4], p)) + eq[4]) < 1e-6]
        basis: list[int] = []
        for i in on:
            if rank_q([verts[j] for j in basis + [i]]) == len(basis) + 1:
                basis.append(i)
            if len(basis) == 4:
                break
        if len(basis) < 4:
            raise ValueError("Facet without 4 independent lattice vertices")
        u = solve_q([verts[i] for i in basis], [-1, -1, -1, -1])
        if any(x.denominator != 1 for x in u):
            raise ValueError("Polytope is not reflexive (non-integral facet normal)")
        u_int = tuple(int(x) for x in u)
        if any(dot(u_int, v) < -1 for v in verts):
            raise ValueError("Facet normal violates reflexivity inequality")
        normals.add(u_int)
    return sorted(normals)


# ---------------------------------------------------------------- ReflexivePolytope

class ReflexivePolytope:
    """Exact 4d reflexive polytope with full lattice points, dual, Batyrev Hodge, and Braun h^bullet."""

    def __init__(self, points: list[tuple[int, int, int, int]], dual_points=None):
        self.points = [tuple(int(x) for x in p) for p in points]
        if self.points[0] != (0, 0, 0, 0):
            raise ValueError("origin must be point 0")
        self.normals = compute_exact_facet_normals(self.points)
        for p in self.points:
            if min(dot(u, p) for u in self.normals) < -1:
                raise ValueError("point outside facet inequalities")
        self.tight = [
            frozenset(k for k, u in enumerate(self.normals) if dot(u, p) == -1)
            for p in self.points
        ]
        self.vertices = [i for i, t in enumerate(self.tight) if self._rank(t) == 4]
        self.face_dim = [4 - self._rank(t) if t else 4 for t in self.tight]
        verts = [self.points[i] for i in self.vertices]
        full = enumerate_lattice_points_4d(verts, self.normals)
        if set(full) != set(self.points):
            raise ValueError(f"Point list incomplete: given {len(self.points)}, full {len(full)}")
        self.dual = enumerate_lattice_points_4d(self.normals, verts)
        if dual_points is not None:
            if sorted(tuple(int(x) for x in p) for p in dual_points) != sorted(self.dual):
                raise ValueError("Supplied dual points disagree with computed dual")
        self.dual_tight = {
            u: frozenset(k for k, v in zip(self.vertices, verts) if dot(u, v) == -1)
            for u in self.dual
        }
        self.active = [i for i in range(1, len(self.points)) if self.face_dim[i] <= 2]
        self.h11, self.h21 = self._compute_hodge()
        self.favorable = (len(self.active) - 4 == self.h11)
        self.pure_rigid = [i for i in self.active if self.braun(i) == (1, 0, 0)]

    @classmethod
    def from_vertices(cls, verts: list[tuple[int, int, int, int]]) -> "ReflexivePolytope":
        normals = compute_exact_facet_normals(verts)
        pts = enumerate_lattice_points_4d(verts, normals)
        return cls(pts)

    @classmethod
    def from_cgi_entry(cls, entry: dict[str, object]) -> "ReflexivePolytope":
        """Orient raw TU Wien vertices into the N-lattice Delta^circ matching (h11, h21)."""
        raw_v = entry["raw_vertices"]
        norms = compute_exact_facet_normals(raw_v)
        pts_a = enumerate_lattice_points_4d(raw_v, norms)
        # Decide whether pts_a is N-lattice (Delta^circ) or M-lattice (Delta)
        if len(pts_a) == entry["lN"] and len(raw_v) == entry["vN"]:
            P = cls(pts_a)
        elif len(pts_a) == entry["lM"] and len(raw_v) == entry["vM"]:
            P = cls.from_vertices(norms)
        else:
            # Fallback: test both orientations against exact Batyrev (h11, h21)
            P1 = cls(pts_a)
            if (P1.h11, P1.h21) == (entry["h11"], entry["h21"]):
                P = P1
            else:
                P = cls.from_vertices(norms)
        if (P.h11, P.h21) != (entry["h11"], entry["h21"]):
            raise ValueError(
                f"Batyrev mismatch: computed ({P.h11},{P.h21}) != header ({entry['h11']},{entry['h21']})"
            )
        return P

    def _rank(self, tight) -> int:
        return rank_q([self.normals[k] for k in tight]) if tight else 0

    def face_vertices(self, i: int) -> frozenset[int]:
        t = self.tight[i]
        return frozenset(v for v in self.vertices if t <= self.tight[v])

    def dual_interior_count(self, i: int) -> int:
        fv = self.face_vertices(i)
        return sum(1 for u in self.dual if self.dual_tight[u] == fv)

    def _compute_hodge(self) -> tuple[int, int]:
        groups: dict[frozenset[int], list[int]] = {}
        for i, t in enumerate(self.tight):
            if t:
                groups.setdefault(t, []).append(i)
        facet_interior = sum(len(v) for t, v in groups.items() if self._rank(t) == 1)
        two_face_term = sum(
            len(v) * self.dual_interior_count(v[0])
            for t, v in groups.items()
            if self._rank(t) == 2
        )
        h11 = len(self.points) - 5 - facet_interior + two_face_term

        dgroups: dict[frozenset[int], list[tuple[int, ...]]] = {}
        for u, t in self.dual_tight.items():
            if t:
                dgroups.setdefault(t, []).append(u)

        def drank(t) -> int:
            return rank_q([self.points[v] for v in t])

        dfacet = sum(len(v) for t, v in dgroups.items() if drank(t) == 1)
        dtwo = 0
        for t, us in dgroups.items():
            if drank(t) == 2:
                edge_interior = sum(
                    1
                    for i in range(len(self.points))
                    if self.tight[i] and self.face_vertices(i) == t
                )
                dtwo += len(us) * edge_interior
        h21 = len(self.dual) - 5 - dfacet + dtwo
        return h11, h21

    def braun(self, i: int) -> tuple[int, int, int]:
        g = self.dual_interior_count(i)
        dim = self.face_dim[i]
        if dim == 0:
            return (1, 0, g)
        if dim == 1:
            return (1, g, 0)
        if dim == 2:
            return (1 + g, 0, 0)
        return (0, 0, 0)


# ---------------------------------------------------------------- Stage 1: P^2 & dP_1 screen

def _orient2d(p, q, r) -> int:
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def screen_2face_p2_and_dp1(
    P: ReflexivePolytope,
    condenser_rays: list[int] | None = None,
    find_dp1: bool = True,
    find_f0: bool = True,
) -> dict[str, object]:
    """Phase-independent screen for empty P^2 triangles, smooth dP_1 quads, and smooth F_0 quads on 2-faces."""
    op = sorted(P.pure_rigid if condenser_rays is None else condenser_rays)
    faces: dict[frozenset[int], list[int]] = {}
    for i in P.active:
        if P.face_dim[i] == 2:
            faces.setdefault(P.tight[i], []).append(i)

    p2_hits = []
    dp1_hits = []
    f0_hits = []
    total_p2_triangles = 0
    strict_ready_p2 = 0
    total_dp1_quads = 0
    ready_dp1 = 0
    total_f0_quads = 0
    ready_f0 = 0

    for tight, interior in sorted(faces.items(), key=lambda kv: sorted(kv[1])):
        members = [i for i in P.active if tight <= P.tight[i]]
        base = P.points[members[0]]
        diffs = [tuple(P.points[i][k] - base[k] for k in range(4)) for i in members]
        pair = next(
            (a, b)
            for a, b in combinations(range(4), 2)
            if rank_q([[d[a], d[b]] for d in diffs]) == 2
        )
        xy = {i: (P.points[i][pair[0]], P.points[i][pair[1]]) for i in members}

        for s in interior:
            g = P.dual_interior_count(s)
            if g > 0:
                continue  # reducible divisor; skip for single smooth del Pezzo
            others = [i for i in members if i != s]
            S = xy[s]

            # 1. Exact empty P^2 triangles
            for a, b, c in combinations(others, 3):
                A, B, C = xy[a], xy[b], xy[c]
                area = _orient2d(A, B, C)
                if area == 0:
                    continue
                sgn = 1 if area > 0 else -1
                if not (
                    sgn * _orient2d(A, B, S) > 0
                    and sgn * _orient2d(B, C, S) > 0
                    and sgn * _orient2d(C, A, S) > 0
                ):
                    continue
                clean = True
                for q in others:
                    if q in (a, b, c):
                        continue
                    Q = xy[q]
                    if (
                        sgn * _orient2d(A, B, Q) >= 0
                        and sgn * _orient2d(B, C, Q) >= 0
                        and sgn * _orient2d(C, A, Q) >= 0
                    ):
                        clean = False
                        break
                if clean:
                    bary = all(
                        3 * P.points[s][k] == P.points[a][k] + P.points[b][k] + P.points[c][k]
                        for k in range(4)
                    )
                    rest = sorted(set(op) - {a, b, c, s})
                    rk = class_rank(P.active, P.points, rest)
                    is_sr = rk == P.h11 - 1
                    total_p2_triangles += 1
                    if is_sr:
                        strict_ready_p2 += 1
                    p2_hits.append(
                        {
                            "type": "P2",
                            "dp_n": 0,
                            "ray": s,
                            "star_verts": [a, b, c],
                            "barycentre": bary,
                            "d_rig": rk,
                            "target_rank": P.h11 - 1,
                            "zero_deficit": is_sr,
                            "tight_facets": sorted(tight),
                        }
                    )

            # 2. Exact smooth dP_1 quadrilaterals (4 rays around s with u1+u3=0, u2+u4=u1)
            if find_dp1:
                pt_map = {tuple(P.points[i][k] - P.points[s][k] for k in range(4)): i for i in others}
                seen_quads: set[frozenset[int]] = set()
                for a in others:
                    u1 = tuple(P.points[a][k] - P.points[s][k] for k in range(4))
                    neg_u1 = tuple(-x for x in u1)
                    if neg_u1 not in pt_map:
                        continue
                    c = pt_map[neg_u1]
                    for b in others:
                        if b in (a, c):
                            continue
                        u2 = tuple(P.points[b][k] - P.points[s][k] for k in range(4))
                        u4 = tuple(u1[k] - u2[k] for k in range(4))
                        if u4 not in pt_map:
                            continue
                        d = pt_map[u4]
                        if d in (a, b, c):
                            continue
                        qset = frozenset({a, b, c, d})
                        if qset in seen_quads:
                            continue
                        # Verify convex non-degenerate cyclic order and emptiness
                        # Cyclic order around s: a -> b -> c -> d -> a (since u2 and u4 lie on opposite sides of u1-u3)
                        if _orient2d(S, xy[a], xy[b]) == 0:
                            continue
                        sgn = 1 if _orient2d(S, xy[a], xy[b]) > 0 else -1
                        cyc = [a, b, c, d] if sgn > 0 else [a, d, c, b]
                        # Strict convexity and s strictly inside
                        ok_conv = True
                        for idx_e in range(4):
                            p0 = xy[cyc[idx_e]]
                            p1 = xy[cyc[(idx_e + 1) % 4]]
                            p2 = xy[cyc[(idx_e + 2) % 4]]
                            if _orient2d(p0, p1, p2) <= 0 or _orient2d(p0, p1, S) <= 0:
                                ok_conv = False
                                break
                        if not ok_conv:
                            continue
                        clean = True
                        for q in others:
                            if q in qset:
                                continue
                            Q = xy[q]
                            if all(
                                _orient2d(xy[cyc[idx_e]], xy[cyc[(idx_e + 1) % 4]], Q) >= 0
                                for idx_e in range(4)
                            ):
                                clean = False
                                break
                        if clean:
                            seen_quads.add(qset)
                            rest = sorted(set(op) - set(cyc) - {s})
                            rk = class_rank(P.active, P.points, rest)
                            is_ok = rk == P.h11 - 2
                            total_dp1_quads += 1
                            if is_ok:
                                ready_dp1 += 1
                            dp1_hits.append(
                                {
                                    "type": "dP1",
                                    "dp_n": 1,
                                    "ray": s,
                                    "star_verts": cyc,
                                    "d_rig": rk,
                                    "target_rank": P.h11 - 2,
                                    "zero_deficit": is_ok,
                                    "tight_facets": sorted(tight),
                                }
                            )

            # 3. Exact smooth Hirzebruch F0 = P^1 x P^1 quads (u1 + u3 = 0, u2 + u4 = 0, empty parallelogram)
            if find_f0:
                pt_map_f0 = {tuple(P.points[i][k] - P.points[s][k] for k in range(4)): i for i in others}
                seen_f0: set[frozenset[int]] = set()
                antipodes: list[tuple[int, int]] = []
                used_anti: set[int] = set()
                for a in others:
                    if a in used_anti:
                        continue
                    u1 = tuple(P.points[a][k] - P.points[s][k] for k in range(4))
                    neg_u1 = tuple(-x for x in u1)
                    if neg_u1 in pt_map_f0 and pt_map_f0[neg_u1] != a:
                        c = pt_map_f0[neg_u1]
                        antipodes.append((a, c))
                        used_anti.add(a)
                        used_anti.add(c)
                for (a, c), (b, d) in combinations(antipodes, 2):
                    qset = frozenset({a, b, c, d})
                    if qset in seen_f0:
                        continue
                    if _orient2d(S, xy[a], xy[b]) == 0:
                        continue
                    sgn = 1 if _orient2d(S, xy[a], xy[b]) > 0 else -1
                    cyc = [a, b, c, d] if sgn > 0 else [a, d, c, b]
                    ok_conv = True
                    for idx_e in range(4):
                        p0 = xy[cyc[idx_e]]
                        p1 = xy[cyc[(idx_e + 1) % 4]]
                        p2 = xy[cyc[(idx_e + 2) % 4]]
                        if _orient2d(p0, p1, p2) <= 0 or _orient2d(p0, p1, S) <= 0:
                            ok_conv = False
                            break
                    if not ok_conv:
                        continue
                    clean = True
                    for q in others:
                        if q in qset:
                            continue
                        Q = xy[q]
                        if all(
                            _orient2d(xy[cyc[idx_e]], xy[cyc[(idx_e + 1) % 4]], Q) >= 0
                            for idx_e in range(4)
                        ):
                            clean = False
                            break
                    if clean:
                        seen_f0.add(qset)
                        rest = sorted(set(op) - set(cyc) - {s})
                        rk = class_rank(P.active, P.points, rest)
                        is_ok = rk == P.h11 - 2
                        total_f0_quads += 1
                        if is_ok:
                            ready_f0 += 1
                        f0_hits.append(
                            {
                                "type": "F0",
                                "dp_n": 1,
                                "ray": s,
                                "star_verts": cyc,
                                "d_rig": rk,
                                "target_rank": P.h11 - 2,
                                "zero_deficit": is_ok,
                                "tight_facets": sorted(tight),
                            }
                        )

    return {
        "p2_triangles": total_p2_triangles,
        "p2_strict_ready": strict_ready_p2,
        "dp1_quads": total_dp1_quads,
        "dp1_zero_deficit": ready_dp1,
        "f0_quads": total_f0_quads,
        "f0_zero_deficit": ready_f0,
        "p2_hits": p2_hits,
        "dp1_hits": dp1_hits,
        "f0_hits": f0_hits,
    }


# ---------------------------------------------------------------- certified regular star FRST

_HULL_STRATEGIES = (
    ("norm_QbbQcQ12", False, "Qbb Qc Q12"),
    ("plain", False, None),
    ("affine_reduced_Q12", True, "Qbb Qc Q12"),
    ("affine_reduced", True, None),
)


def _lift_certified(points, F, h, cell) -> bool:
    if len(set(cell)) != 4 or det_q([points[i] for i in cell]) == 0:
        return False
    a = solve_q([points[i] for i in cell], [h[i] for i in cell])
    return all(h[q] - dot(a, points[q]) > 0 for q in F if q not in cell)


def _facet_lower_cells(points, F, h, axes, strategy):
    _, reduce_affine, options = _HULL_STRATEGIES[strategy]
    coords = np.array([[points[i][k] for k in axes] for i in F], dtype=float)
    if reduce_affine:
        hv = [h[i] for i in F]
        idx = [0]
        for k in range(1, len(F)):
            trial = idx + [k]
            if (
                rank_q(
                    [
                        [points[F[j]][a] - points[F[idx[0]]][a] for a in axes]
                        for j in trial[1:]
                    ]
                )
                == len(trial) - 1
            ):
                idx = trial
            if len(idx) == 4:
                break
        A = [[Fraction(1)] + [Fraction(points[F[j]][a]) for a in axes] for j in idx]
        coef = solve_q(A, [hv[j] for j in idx])
        red = [
            hv[j] - coef[0] - sum(coef[1 + m] * points[F[j]][a] for m, a in enumerate(axes))
            for j in range(len(F))
        ]
        scale = max(abs(x) for x in red) or Fraction(1)
        hcol = [float(x / scale) for x in red]
    else:
        hv_f = np.array([float(h[i]) for i in F], dtype=float)
        span = float(hv_f.max() - hv_f.min())
        hcol = ((hv_f - hv_f.min()) / (span if span > 0.0 else 1.0)).tolist()
    lifted = np.column_stack([coords, np.array(hcol, dtype=float)])
    try:
        hull = ConvexHull(lifted, qhull_options=options) if options else ConvexHull(lifted)
    except Exception:
        return None
    cells = set()
    for eq, simplex in zip(hull.equations, hull.simplices):
        if eq[3] >= -1e-11:
            continue
        c = tuple(sorted(F[k] for k in simplex))
        if det_q([points[i] for i in c]) != 0:
            cells.add(c)
    return cells


def star_triangulation_certified(
    points: list[tuple[int, int, int, int]],
    heights: dict[int, Fraction],
    active: list[int],
    normals: list[tuple[int, int, int, int]],
):
    """Exact regular fine star triangulation with per-cone rational lifting certificate."""
    facet_points = {}
    cones = set()
    for u in normals:
        F = [i for i in active if dot(u, points[i]) == -1]
        facet_points[tuple(u)] = F
        if len(F) == 4:
            cones.add(tuple(sorted(F)))
            continue
        base = points[F[0]]
        diffs = [[p - q for p, q in zip(points[i], base)] for i in F]
        axes = next(
            c
            for c in combinations(range(4), 3)
            if rank_q([[d[k] for k in c] for d in diffs]) == 3
        )
        facet_vol = round(
            ConvexHull(np.array([[0, 0, 0, 0]] + [points[i] for i in F], dtype=float)).volume * 24
        )
        for strategy in range(len(_HULL_STRATEGIES)):
            cells = _facet_lower_cells(points, F, heights, axes, strategy)
            if (
                cells is not None
                and sum(abs(det_q([points[i] for i in c])) for c in cells) == facet_vol
                and all(_lift_certified(points, F, heights, c) for c in cells)
            ):
                break
        else:
            raise ValueError(f"Failed to certify triangulation of facet {u}")
        cones.update(cells)

    certified = sorted(cones)
    for cone in certified:
        owners = [u for u, F in facet_points.items() if set(cone) <= set(F)]
        if len(owners) != 1:
            raise ValueError(f"Cone {cone} does not belong to a unique facet")
        if not _lift_certified(points, facet_points[owners[0]], heights, cone):
            raise ValueError(f"Cone {cone} failed exact lifting certificate")

    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for cone in certified:
        for wall in combinations(cone, 3):
            walls.setdefault(wall, []).append(cone)
    if any(len(v) != 2 for v in walls.values()):
        raise ValueError("Wall pairing failed")
    used = {i for c in certified for i in c}
    if used != set(active):
        raise ValueError("Triangulation not fine on active points")
    vol = int(sum(abs(det_q([points[i] for i in c])) for c in certified))
    return certified, walls, vol


def build_targeted_frst(
    P: ReflexivePolytope,
    target_ray: int | None = None,
    star_verts: list[int] | None = None,
    tight_facets: list[int] | None = None,
    max_seeds: int = 6,
):
    """Build strictly-convex rational heights realizing (target_ray, star_verts) and certify FRST.

    Uses a strictly convex non-axis quartic + quadratic sum over R^4 plus the exact
    piecewise-linear convex edge functional max(0, l_1, ..., l_k) for the target 2-face
    polygon. Strict convexity on R^4 guarantees fineness (every active point is an extreme
    point of the lower hull) while generic non-axis quartic terms break all parallelepiped
    coplanarities.
    """
    tight_set = frozenset(tight_facets) if tight_facets is not None else frozenset()
    face_members = (
        {i for i in P.active if tight_set <= P.tight[i]} if tight_set else set()
    )

    edge_funcs = []
    pair = (0, 1)
    if target_ray is not None and star_verts is not None:
        members = sorted(face_members)
        base = P.points[members[0]]
        diffs = [tuple(P.points[i][k] - base[k] for k in range(4)) for i in members]
        pair = next(
            (a, b)
            for a, b in combinations(range(4), 2)
            if rank_q([[d[a], d[b]] for d in diffs]) == 2
        )

        def _proj(pt):
            return (pt[pair[0]], pt[pair[1]])

        S = _proj(P.points[target_ray])
        cyc = list(star_verts)
        if len(cyc) == 3 and _orient2d(_proj(P.points[cyc[0]]), _proj(P.points[cyc[1]]), _proj(P.points[cyc[2]])) < 0:
            cyc = [cyc[0], cyc[2], cyc[1]]
        for idx_e in range(len(cyc)):
            p0 = _proj(P.points[cyc[idx_e]])
            p1 = _proj(P.points[cyc[(idx_e + 1) % len(cyc)]])
            val_s = _orient2d(p0, p1, S)
            if val_s <= 0:
                raise ValueError("Target ray not strictly inside oriented star polygon")
            edge_funcs.append((p0, p1, Fraction(val_s)))

    base_dirs = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (1, 2, -1, 3),
        (2, -1, 3, 1),
        (-1, 3, 2, -2),
    ]
    base_shifts = [
        Fraction(1, 7),
        Fraction(2, 11),
        Fraction(3, 13),
        Fraction(5, 17),
        Fraction(7, 19),
        Fraction(11, 23),
        Fraction(13, 29),
    ]
    base_weights = [
        Fraction(11, 10),
        Fraction(13, 10),
        Fraction(17, 10),
        Fraction(19, 10),
        Fraction(1, 50),
        Fraction(1, 70),
        Fraction(1, 90),
    ]
    pl_scales = (Fraction(500), Fraction(2000), Fraction(100), Fraction(10000), Fraction(250), Fraction(5000))

    for seed in range(max_seeds):
        h: dict[int, Fraction] = {}
        shifts = [sh + Fraction(seed, 31 + 2 * idx) for idx, sh in enumerate(base_shifts)]
        pl_w = pl_scales[seed % len(pl_scales)]
        for i in P.active:
            pt = P.points[i]
            sc = sum(
                w
                * (
                    (Fraction(dot(v, pt)) - sh) ** 2
                    + Fraction(1, 20) * (Fraction(dot(v, pt)) - sh) ** 4
                )
                for v, sh, w in zip(base_dirs, shifts, base_weights)
            )
            if target_ray is None:
                h[i] = sc
            else:
                pr = (pt[pair[0]], pt[pair[1]])
                pl_tri = max(
                    [Fraction(0)]
                    + [Fraction(-_orient2d(p0, p1, pr), val_s) for p0, p1, val_s in edge_funcs]
                )
                h[i] = pl_w * pl_tri + sc / Fraction(100)
        try:
            cones, walls, vol = star_triangulation_certified(P.points, h, P.active, P.normals)
        except ValueError:
            continue
        if target_ray is not None and star_verts is not None:
            nbrs_in_face = {
                x
                for c in cones
                if target_ray in c
                for x in c
                if x != target_ray and x in face_members
            }
            if nbrs_in_face != set(star_verts):
                continue
        return cones, walls, vol, h, seed
    raise ValueError("Could not build certified targeted FRST within seed budget")


# ---------------------------------------------------------------- IntersectionRing & Contraction

class IntersectionRing:
    """Exact ambient and CY3 triple intersection numbers via linear-relation recursion."""

    def __init__(self, points: list[tuple[int, int, int, int]], cones: list[tuple[int, int, int, int]]):
        self.v = points
        self.cones = cones
        self.link: dict[frozenset[int], set[int]] = {}
        self.mult: dict[frozenset[int], int] = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(int(det_q([points[i] for i in cone])))
            for k in range(1, 5):
                for sub in combinations(cone, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cone) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._kappa: dict[tuple[int, int, int], Fraction] = {}

    def _m_vector(self, i: int, others: list[int]) -> list[Fraction]:
        rows = [self.v[u] for u in others]
        basis = (
            nullspace_q(rows, 4)
            if rows
            else [[Fraction(int(k == j)) for k in range(4)] for j in range(4)]
        )
        for m in basis:
            if dot(m, self.v[i]) != 0:
                return m
        raise ValueError("face not simplicial")

    def _ambient(self, mono: tuple[int, ...]) -> Fraction:
        support = frozenset(mono)
        if support not in self.link:
            return Fraction(0)
        if len(support) == 4:
            return Fraction(1, self.mult[support])
        counts = {x: mono.count(x) for x in support}
        i = min(x for x, c in counts.items() if c >= 2)
        m = self._m_vector(i, sorted(support - {i}))
        rest = list(mono)
        rest.remove(i)
        total = Fraction(0)
        for rho in self.link[support]:
            c = dot(m, self.v[rho])
            if c:
                total += c * self._A(tuple(sorted(rest + [rho])))
        return -total / dot(m, self.v[i])

    def A(self, *mono: int) -> Fraction:
        return self._A(tuple(sorted(mono)))

    def kappa(self, i: int, j: int, k: int) -> Fraction:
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

    def neighbours(self, s: int) -> list[int]:
        return sorted(self.link.get(frozenset([s]), set()))

    def c2_dot(self, k: int) -> Fraction:
        nbrs = sorted(set([k] + self.neighbours(k)))
        total = Fraction(0)
        for a, b in combinations(nbrs, 2):
            total += self.kappa(a, b, k)
        return total


def _lp_max_pos(N: np.ndarray, rows, lower, cap_rows=()):
    k = N.shape[1]
    B = np.array([[float(x) for x in r] for r in rows]) @ N if rows else np.zeros((0, k))
    m = len(cap_rows)
    A_ub, b_ub = [], []
    for i, r in enumerate(B):
        A_ub.append(list(-r) + [0.0] * m)
        b_ub.append(-float(lower[i]))
    for j, idx in enumerate(cap_rows):
        A_ub.append(list(-B[idx]) + [1.0 if q == j else 0.0 for q in range(m)])
        b_ub.append(0.0)
    return linprog(
        [0.0] * k + [-1.0] * m,
        A_ub=np.array(A_ub) if A_ub else None,
        b_ub=np.array(b_ub) if b_ub else None,
        bounds=[(None, None)] * k + [(0, 1)] * m,
        method="highs",
    )


def certify_point_contraction(
    ring: IntersectionRing,
    P: ReflexivePolytope,
    cones: list[tuple[int, int, int, int]],
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]],
    s: int,
    gram_rays: list[int],
) -> dict[str, object]:
    """Exact ambient-nef point-contraction certificate for prime surface S = D_s|_X."""
    active = P.active
    pos = {r: k for k, r in enumerate(active)}
    n = len(active)

    eq_rows = []
    for j in gram_rays:
        row = [Fraction(0)] * n
        for rho in active:
            v = ring.kappa(rho, j, s)
            if v:
                row[pos[rho]] += v
        eq_rows.append(row)

    wall_list = sorted(walls)
    wrows = []
    for w in wall_list:
        row = [Fraction(0)] * n
        for rho in set(w) | ring.link[frozenset(w)]:
            row[pos[rho]] += ring.A(rho, *w)
        wrows.append(row)

    basis = nullspace_q(eq_rows, n)
    if not basis:
        return {"status": "INFEASIBLE"}
    N = np.array([[float(x) for x in b] for b in basis]).T
    res = _lp_max_pos(N, wrows, [0] * len(wrows), list(range(len(wrows))))
    if res.status != 0:
        return {"status": f"LP_STATUS_{res.status}"}

    vals = (np.array([[float(x) for x in r] for r in wrows]) @ N) @ res.x[: N.shape[1]]
    zero = [i for i, v in enumerate(vals) if v <= 1e-7]
    basis2 = nullspace_q(eq_rows + [wrows[i] for i in zero], n)
    if not basis2:
        return {"status": "NOT_BIG", "zero_walls": len(zero)}

    N2 = np.array([[float(x) for x in b] for b in basis2]).T
    keep = [i for i in range(len(wrows)) if i not in set(zero)]
    res2 = _lp_max_pos(N2, [wrows[i] for i in keep], [1] * len(keep))
    if res2.status != 0:
        return {"status": "ROUNDING_FAILED", "phase": 2}

    c = [Fraction(float(x)).limit_denominator(10**6) for x in res2.x[: N2.shape[1]]]
    psi = [sum(b[k] * c[j] for j, b in enumerate(basis2)) for k in range(n)]
    for row in eq_rows:
        if sum(a * q for a, q in zip(row, psi) if a) != 0:
            return {"status": "ROUNDING_FAILED", "phase": "eq"}
    wall_vals = [sum(a * q for a, q in zip(row, psi) if a) for row in wrows]
    if min(wall_vals) < 0:
        return {"status": "ROUNDING_FAILED", "phase": "nef"}

    psi_of = {r: psi[pos[r]] for r in active}
    mC = {
        cone: solve_q([P.points[i] for i in cone], [-psi_of[i] for i in cone])
        for cone in cones
    }
    by_face: dict[frozenset[int], list[tuple[int, int, int, int]]] = {}
    for cone in cones:
        for k in range(0, 3):
            for sub in combinations(cone, k):
                by_face.setdefault(frozenset(sub), []).append(cone)

    failures = []
    relaxed = 0
    for sigma, cs in by_face.items():
        if s in sigma:
            continue
        common = (
            frozenset.intersection(*(P.tight[i] for i in sigma))
            if sigma
            else frozenset()
        )
        fdim = 4 - rank_q([P.normals[k] for k in common]) if common else 4
        if sigma and fdim > 2:
            continue
        base = mC[cs[0]]
        diffs = [[x - y for x, y in zip(mC[c_], base)] for c_ in cs[1:]]
        need = 4 - len(sigma)
        if (rank_q(diffs) if diffs else 0) == need:
            continue
        if sigma and fdim == 2:
            u1, u2 = sorted(common)[:2]
            m_e = [x - y for x, y in zip(P.normals[u1], P.normals[u2])]
            if rank_q(diffs + [m_e]) == need:
                relaxed += 1
                continue
        failures.append(sorted(sigma))

    den = math.lcm(*(q.denominator for q in psi))
    out = {
        "status": "NOT_BIG" if failures else "CERTIFIED",
        "zero_walls": len(zero),
        "total_walls": len(wrows),
        "psi_denominator_digits": len(str(den)),
        "orbits_checked": sum(1 for f in by_face if s not in f),
        "orbits_passed_2face_rule": relaxed,
    }
    if failures:
        out["not_big_examples"] = failures[:5]
    return out


# ---------------------------------------------------------------- Mirror-Dual Period Geometry

def _integer_divisor_basis(active: list[int], points: list[tuple[int, int, int, int]]):
    """Find an exact rational (and integer-scaled) basis of Pic(V) = Z^n / linear_rels.

    Returns (basis_indices, coeff_matrix) where D_j = sum_a coeff_matrix[j][a] * J_a
    and J_a = D_{basis_indices[a]} for a = 0..h-1 (exact over Q; checked integral when
    chosen rays form a unimodular subset of the linear relations).
    """
    n = len(active)
    # Linear relations matrix R (4 x n): sum_j points[active[j]][coord] * D_j = 0
    # Choose 4 rays whose 4x4 matrix has |det| = 1 (unimodular!) so remaining n-4 rays
    # form an exact Z-basis of Pic(V)_Z!
    elim = None
    best_det = None
    for quad in combinations(range(n), 4):
        d = abs(int(det_q([points[active[q]] for q in quad])))
        if d == 1:
            elim = list(quad)
            best_det = 1
            break
        if d > 0 and (best_det is None or d < best_det):
            elim = list(quad)
            best_det = d
    if elim is None:
        raise ValueError("Could not find 4 independent mirror rays")

    keep = [j for j in range(n) if j not in set(elim)]
    # Express each eliminated ray e in terms of kept rays:
    # sum_{e} v_e D_e = - sum_{k in keep} v_k D_k  =>  D_e = - (V_elim)^{-1} V_keep D_keep
    V_elim_T = [[points[active[e]][coord] for e in elim] for coord in range(4)]
    basis_coords: dict[int, list[Fraction]] = {}
    for pos_k, k in enumerate(keep):
        vec = [Fraction(0)] * len(keep)
        vec[pos_k] = Fraction(1)
        basis_coords[active[k]] = vec
    for idx_e, e in enumerate(elim):
        basis_coords[active[e]] = [Fraction(0)] * len(keep)
    for pos_k, k in enumerate(keep):
        rhs = [-points[active[k]][coord] for coord in range(4)]
        sol = solve_q(V_elim_T, rhs)
        for idx_e, e in enumerate(elim):
            basis_coords[active[e]][pos_k] = sol[idx_e]
    return [active[k] for k in keep], basis_coords, int(best_det)


def extract_mirror_geometry(P: ReflexivePolytope) -> dict[str, object]:
    """Build exact certified mirror threefold X_tilde for Lane B2 PFV flux enumeration."""
    Pm = ReflexivePolytope.from_vertices(P.normals)
    if (Pm.h11, Pm.h21) != (P.h21, P.h11):
        raise ValueError("Mirror Hodge swap failed")
    cones, walls, vol, _h, seed = build_targeted_frst(Pm, target_ray=None)
    ring = IntersectionRing(Pm.points, cones)

    # Verify integrality and Braun on mirror
    for s in Pm.active:
        c3 = ring.kappa(s, s, s)
        c2 = ring.c2_dot(s)
        if c3.denominator != 1 or c2.denominator != 1:
            raise ValueError(f"Non-integral mirror intersection at ray {s}")
        h_b = Pm.braun(s)
        if (2 * c3 + c2) / 12 != h_b[0] - h_b[1] + h_b[2]:
            raise ValueError(f"Mirror Braun mismatch at ray {s}")

    basis_rays, basis_coords, basis_det = _integer_divisor_basis(Pm.active, Pm.points)
    h = len(basis_rays)

    # Exact mirror triple intersection tensor kappa_tilde_{abc}
    kappa_sparse = []
    for a in range(h):
        for b in range(a, h):
            for c in range(b, h):
                val = ring.kappa(basis_rays[a], basis_rays[b], basis_rays[c])
                if val != 0:
                    kappa_sparse.append([a, b, c, str(val)])

    # Exact mirror c2 . J_a
    c2_vec = [str(ring.c2_dot(r)) for r in basis_rays]

    # Exact mirror ambient Mori cone curve vectors: for each wall w, curve C_w has
    # C_w . J_a = sum_{rho} A(rho, *w) * basis_coords[rho][a]?
    # Wait: D_rho = sum_a basis_coords[rho][a] J_a, and C_w . D_rho = A(rho, *w).
    # In the dual Kähler basis J = sum_a t^a J_a, J . C_w = sum_a t^a (sum_rho? NO: J_a = D_{basis_rays[a]}!)
    # So J . C_w = sum_a t^a * (D_{basis_rays[a]} . C_w) = sum_a t^a * A(basis_rays[a], *w)!
    # Wait: check! Since J_a IS literally the toric divisor D_{basis_rays[a]},
    # J_a . C_w = A(basis_rays[a], *w) directly!
    mori_set: set[tuple[str, ...]] = set()
    mori_rows_frac = []
    for w in sorted(walls):
        vec = [ring.A(r, *w) for r in basis_rays]
        if all(x == 0 for x in vec):
            continue
        # Normalize by positive gcd/lcm to primitive integer ray
        den = math.lcm(*(x.denominator for x in vec))
        ints = [int(x * den) for x in vec]
        g = math.gcd(*(abs(x) for x in ints if x != 0))
        prim = tuple(x // g for x in ints)
        key = tuple(str(x) for x in prim)
        if key not in mori_set:
            mori_set.add(key)
            mori_rows_frac.append(list(prim))

    fan_key = json.dumps(sorted(sorted(c) for c in cones), separators=(",", ":"))
    return {
        "mirror_h11": Pm.h11,
        "mirror_h21": Pm.h21,
        "mirror_favorable": Pm.favorable,
        "mirror_active_rays": len(Pm.active),
        "mirror_points": [list(p) for p in Pm.points],
        "mirror_vertices": [list(Pm.points[i]) for i in Pm.vertices],
        "mirror_fan_cones": len(cones),
        "mirror_fan_volume": vol,
        "mirror_fan_seed": seed,
        "mirror_fan_sha256": hashlib.sha256(fan_key.encode()).hexdigest(),
        "divisor_basis_rays": basis_rays,
        "divisor_basis_elim_det": basis_det,
        "kappa_tilde_sparse": kappa_sparse,
        "c2_tilde": c2_vec,
        "ambient_mori_generators": sorted(mori_rows_frac),
    }


# ---------------------------------------------------------------- SNF Lattice Index & Moritz Trilayer Helpers


def canonical_b2_vertex_hash_id(h11: int, h21: int, dual_vertices_M: list[tuple[int, ...]] | list[list[int]]) -> str:
    """Bit-for-bit canonical B2 vertex-hash ID matching ks_fetch.py."""
    sorted_v = sorted(tuple(int(x) for x in v) for v in dual_vertices_M)
    digest = hashlib.sha256(repr(sorted_v).encode("utf-8")).hexdigest()[:12]
    return f"ks_h{int(h11)}_{int(h21)}_{digest}"


def lattice_snf_invariant_factors(points: list[tuple[int, int, int, int]]) -> list[int]:
    """Exact integer Smith Normal Form diagonal of the Z-sublattice generated by nonzero points in Z^4."""
    nz = [list(int(x) for x in p) for p in points if any(p)]
    if not nz:
        return [0, 0, 0, 0]
    A = [row[:] for row in nz]
    m = len(A)
    n = 4
    diag: list[int] = []
    r = 0
    for c in range(n):
        while True:
            # Find smallest nonzero absolute entry in submatrix A[r:, c:]
            best = None
            for i in range(r, m):
                for j in range(c, n):
                    val = abs(A[i][j])
                    if val != 0 and (best is None or val < best[0]):
                        best = (val, i, j)
            if best is None:
                break
            _, bi, bj = best
            if bi != r:
                A[r], A[bi] = A[bi], A[r]
            if bj != c:
                for i in range(m):
                    A[i][c], A[i][bj] = A[i][bj], A[i][c]
            if A[r][c] < 0:
                for j in range(c, n):
                    A[r][j] = -A[r][j]
            piv = A[r][c]
            changed = False
            for i in range(r + 1, m):
                if A[i][c] != 0:
                    q = A[i][c] // piv
                    for j in range(c, n):
                        A[i][j] -= q * A[r][j]
                    if A[i][c] != 0:
                        changed = True
            for j in range(c + 1, n):
                if A[r][j] != 0:
                    q = A[r][j] // piv
                    for i in range(r, m):
                        A[i][j] -= q * A[i][c]
                    if A[r][j] != 0:
                        changed = True
            if changed:
                continue
            # Ensure piv divides every remaining entry in submatrix
            bad_ij = None
            for i in range(r + 1, m):
                for j in range(c + 1, n):
                    if A[i][j] % piv != 0:
                        bad_ij = (i, j)
                        break
                if bad_ij is not None:
                    break
            if bad_ij is not None:
                bi2, _ = bad_ij
                for j in range(c, n):
                    A[r][j] += A[bi2][j]
                continue
            diag.append(piv)
            r += 1
            break
    while len(diag) < 4:
        diag.append(0)
    return diag


def lattice_index_snf(points: list[tuple[int, int, int, int]]) -> int:
    """Exact index [Z^4 : Z-span(points)] via Smith Normal Form (1 iff unimodular / torsion-free)."""
    diag = lattice_snf_invariant_factors(points)
    prod = 1
    for d in diag:
        prod *= int(d)
    return prod


def check_moritz_trilayer_exact(P: ReflexivePolytope) -> dict[str, object]:
    """Certify dual facet-interior points, exact {-1,0,+1} trilayer axes p0, and shifted-layer q0 witnesses."""
    fi_M = sorted(
        u for u, tset in P.dual_tight.items() if tset and rank_q([P.points[v] for v in tset]) == 1
    )
    fi_set = set(fi_M)
    axes: list[dict[str, object]] = []
    pts_M = list(P.dual)
    for i in P.active:
        p0 = P.points[i]
        vals = {dot(m, p0) for m in pts_M}
        if vals == {-1, 0, 1}:
            mid = sorted(m for m in pts_M if dot(m, p0) == 0)
            # Check for a shift vector q0 in M such that mid contains origin and fi_M
            q0_hits = [
                list(q0)
                for q0 in mid
                if q0 != (0, 0, 0, 0)
                and any(tuple(m[k] - q0[k] for k in range(4)) in fi_set for m in mid)
            ]
            axes.append(
                {
                    "ray_idx": i,
                    "p0": list(p0),
                    "mid_layer_count": len(mid),
                    "mid_layer_contains_fi": any(m in fi_set for m in mid),
                    "q0_shift_witnesses": q0_hits[:3],
                }
            )
    snf_M = lattice_snf_invariant_factors(P.dual)
    snf_N = lattice_snf_invariant_factors(P.points)
    idx_M = 1
    for d in snf_M:
        idx_M *= d
    idx_N = 1
    for d in snf_N:
        idx_N *= d
    return {
        "lM_dual_points": len(P.dual),
        "facet_interior_M": [list(u) for u in fi_M],
        "facet_interior_count_M": len(fi_M),
        "trilayer_axes_count": len(axes),
        "trilayer_axes_sample": axes[:5],
        "snf_M": snf_M,
        "snf_N": snf_N,
        "mirror_lattice_index": idx_M,
        "primal_lattice_index": idx_N,
        "mirror_torsion_free": idx_M == 1,
        "primal_torsion_free": idx_N == 1,
        "is_moritz_trilayer": (len(fi_M) >= 1) and (len(axes) >= 1),
    }
