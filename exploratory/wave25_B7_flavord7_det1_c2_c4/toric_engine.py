"""Self-contained exact-rational 4d reflexive polytope, FRST, intersection ring,
point-contraction, 15-parity orientifold, and SNF torsion engine for Lane B7-FlavorD7-C2C4.

Uses floating-point ConvexHull / HiGHS LP strictly as proposal oracles verified
afterwards in exact Python int / Fraction arithmetic. Zero cross-lane imports.
"""

from __future__ import annotations

import math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from typing import Any

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull


# ------------------------------------------------------------------ exact algebra

def dot(a: tuple[int, ...] | list[int], b: tuple[int, ...] | list[int]) -> int:
    return sum(int(x) * int(y) for x, y in zip(a, b))


def _frac_rows(rows: list[Any]) -> list[list[Fraction]]:
    return [[Fraction(x) for x in r] for r in rows]


def rank_q(rows: list[Any]) -> int:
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


def det_q(rows: list[Any]) -> Fraction:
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


def solve_q(a: list[Any], b: list[Any]) -> list[Fraction]:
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


def nullspace_q(rows: list[Any], ncols: int) -> list[list[Fraction]]:
    m = _frac_rows(rows)
    pivots: list[int] = []
    rank = 0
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
    basis: list[list[Fraction]] = []
    for f in free:
        vec = [Fraction(0)] * ncols
        vec[f] = Fraction(1)
        for r, pc in enumerate(pivots):
            vec[pc] = -m[r][f]
        basis.append(vec)
    return basis


def inertia_q(matrix: list[list[Any]]) -> tuple[int, int, int]:
    """Exact Sylvester inertia (n_pos, n_neg, n_zero) of a symmetric rational matrix."""
    n = len(matrix)
    m = _frac_rows(matrix)
    pos = neg = zero = 0
    i = 0
    while i < n:
        piv = next((k for k in range(i, n) if m[k][k] != 0), None)
        if piv is not None:
            if piv != i:
                m[i], m[piv] = m[piv], m[i]
                for r in range(n):
                    m[r][i], m[r][piv] = m[r][piv], m[r][i]
            d = m[i][i]
            if d > 0:
                pos += 1
            else:
                neg += 1
            for r in range(i + 1, n):
                if m[r][i]:
                    f = m[r][i] / d
                    for c in range(i, n):
                        m[r][c] -= f * m[i][c]
                    m[i][r] = Fraction(0)
            i += 1
        else:
            off = next(
                ((a, b) for a in range(i, n) for b in range(a + 1, n) if m[a][b] != 0),
                None,
            )
            if off is None:
                zero += n - i
                break
            a, b = off
            if a != i:
                m[i], m[a] = m[a], m[i]
                for r in range(n):
                    m[r][i], m[r][a] = m[r][a], m[r][i]
            if b != i + 1:
                m[i + 1], m[b] = m[b], m[i + 1]
                for r in range(n):
                    m[r][i + 1], m[r][b] = m[r][b], m[r][i + 1]
            # 2x2 block [[0, t], [t, 0]] has inertia (1, 1, 0)
            t = m[i][i + 1]
            pos += 1
            neg += 1
            for r in range(i + 2, n):
                u, v = m[r][i], m[r][i + 1]
                if u or v:
                    for c in range(i + 2, n):
                        m[r][c] -= (v * m[i][c] + u * m[i + 1][c]) / t
                    m[r][i] = m[r][i + 1] = Fraction(0)
                    m[i][r] = m[i + 1][r] = Fraction(0)
            i += 2
    return pos, neg, zero


def smith_normal_form_diag(rows: list[list[int]]) -> list[int]:
    """Exact integer Smith normal form invariant factors (positive diagonal entries)."""
    a = [[int(x) for x in r] for r in rows]
    m_rows = len(a)
    n_cols = len(a[0]) if m_rows else 0
    diag: list[int] = []
    k = 0
    while k < m_rows and k < n_cols:
        # Find smallest nonzero abs entry in submatrix [k:, k:]
        best = None
        for r in range(k, m_rows):
            for c in range(k, n_cols):
                v = abs(a[r][c])
                if v > 0 and (best is None or v < best[0]):
                    best = (v, r, c)
        if best is None:
            break
        _, pr, pc = best
        a[k], a[pr] = a[pr], a[k]
        for r in range(m_rows):
            a[r][k], a[r][pc] = a[r][pc], a[r][k]
        if a[k][k] < 0:
            a[k] = [-x for x in a[k]]
        changed = True
        while changed:
            changed = False
            piv = a[k][k]
            for r in range(k + 1, m_rows):
                if a[r][k] != 0:
                    q = a[r][k] // piv
                    for c in range(k, n_cols):
                        a[r][c] -= q * a[k][c]
                    if a[r][k] != 0:
                        a[k], a[r] = a[r], a[k]
                        if a[k][k] < 0:
                            a[k] = [-x for x in a[k]]
                        changed = True
                        break
            if changed:
                continue
            piv = a[k][k]
            for c in range(k + 1, n_cols):
                if a[k][c] != 0:
                    q = a[k][c] // piv
                    for r in range(k, m_rows):
                        a[r][c] -= q * a[r][k]
                    if a[k][c] != 0:
                        for r in range(m_rows):
                            a[r][k], a[r][c] = a[r][c], a[r][k]
                        if a[k][k] < 0:
                            a[k] = [-x for x in a[k]]
                        changed = True
                        break
            if changed:
                continue
            # Ensure a[k][k] divides every remaining entry in submatrix [k+1:, k+1:]
            piv = a[k][k]
            for r in range(k + 1, m_rows):
                for c in range(k + 1, n_cols):
                    if a[r][c] % piv != 0:
                        for j in range(k, n_cols):
                            a[k][j] += a[r][j]
                        changed = True
                        break
                if changed:
                    break
        diag.append(abs(a[k][k]))
        k += 1
    return diag


def class_rank(active: list[int], points: list[tuple[int, int, int, int]], subset: list[int]) -> int:
    """Rank of a subset of active toric divisors inside Pic(V)_Q = Q^{|active|} / M_Q."""
    pos = {r: idx for idx, r in enumerate(active)}
    n = len(active)
    rows: list[list[int]] = [
        [points[r][coord] for r in active] for coord in range(4)
    ]
    for r in subset:
        vec = [0] * n
        vec[pos[r]] = 1
        rows.append(vec)
    return rank_q(rows) - 4


# ------------------------------------------------------------------ ReflexivePolytope

def _facet_normals_from_vertices(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    hull = ConvexHull(np.array(verts, dtype=float))
    normals_set: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        pts = [verts[int(i)] for i in simp]
        try:
            sol = solve_q([list(p) for p in pts], [-1, -1, -1, -1])
        except ValueError:
            continue
        if any(x.denominator != 1 for x in sol):
            raise ValueError(f"Non-reflexive facet normal {sol}")
        nrm = tuple(int(x) for x in sol)
        if all(dot(nrm, v) >= -1 for v in verts):
            normals_set.add(nrm)
    return sorted(normals_set)


def _enumerate_points_inside_normals(normals: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    # Exact bounding box via LP on each coordinate, then exact integer-slice pruning on x3
    A_ub = np.array([[-c for c in n] for n in normals], dtype=float)
    b_ub = np.ones(len(normals), dtype=float)
    lo, hi = [], []
    for k in range(4):
        e = np.zeros(4)
        e[k] = 1.0
        rmin = linprog(e, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        rmax = linprog(-e, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        lo.append(math.floor(float(rmin.fun) - 1e-6))
        hi.append(math.ceil(float(-rmax.fun) + 1e-6))
    arr_n = np.array(normals, dtype=np.int64)
    pts: list[tuple[int, int, int, int]] = []
    box_vol = math.prod(hi[d] - lo[d] + 1 for d in range(4))
    if box_vol <= 2_500_000:
        x2_vals = np.arange(lo[2], hi[2] + 1, dtype=np.int64)
        x3_vals = np.arange(lo[3], hi[3] + 1, dtype=np.int64)
        g2, g3 = np.meshgrid(x2_vals, x3_vals, indexing="ij")
        g2f, g3f = g2.ravel(), g3.ravel()
        c23 = g2f[:, None] * arr_n[:, 2][None, :] + g3f[:, None] * arr_n[:, 3][None, :]
        for x0 in range(lo[0], hi[0] + 1):
            c0 = x0 * arr_n[:, 0]
            for x1 in range(lo[1], hi[1] + 1):
                c01 = c0 + x1 * arr_n[:, 1]
                ok = np.all(c23 + c01[None, :] >= -1, axis=1)
                if np.any(ok):
                    for a2, a3 in zip(g2f[ok].tolist(), g3f[ok].tolist()):
                        pts.append((x0, x1, a2, a3))
    else:
        for x0 in range(lo[0], hi[0] + 1):
            for x1 in range(lo[1], hi[1] + 1):
                for x2 in range(lo[2], hi[2] + 1):
                    lb, ub = lo[3], hi[3]
                    ok = True
                    for u0, u1, u2, u3 in normals:
                        rhs = -1 - u0 * x0 - u1 * x1 - u2 * x2
                        if u3 == 0:
                            if rhs > 0:
                                ok = False
                                break
                        elif u3 > 0:
                            val = (rhs + u3 - 1) // u3
                            if val > lb:
                                lb = val
                        else:
                            val = (-rhs) // (-u3)
                            if val < ub:
                                ub = val
                        if lb > ub:
                            ok = False
                            break
                    if ok:
                        for x3 in range(lb, ub + 1):
                            pts.append((x0, x1, x2, x3))
    return pts


class ReflexivePolytope:
    """Exact 4d reflexive polytope with Batyrev Hodge numbers and Braun cohomology."""

    def __init__(self, primal_vertices: list[tuple[int, int, int, int]]):
        verts = [tuple(int(c) for c in v) for v in primal_vertices]
        self.normals = _facet_normals_from_vertices(verts)
        all_pts = _enumerate_points_inside_normals(self.normals)
        # Keep origin at index 0, remaining points sorted deterministically
        others = sorted(p for p in all_pts if p != (0, 0, 0, 0))
        self.points: list[tuple[int, int, int, int]] = [(0, 0, 0, 0)] + others
        self.dual = sorted(_enumerate_points_inside_normals(verts))
        self.dual_vertices = self.normals

        self.tight: dict[int, frozenset[int]] = {}
        self.face_dim: dict[int, int] = {}
        for i, p in enumerate(self.points):
            if i == 0:
                self.tight[0] = frozenset()
                self.face_dim[0] = 4
                continue
            tset = frozenset(u for u, n in enumerate(self.normals) if dot(n, p) == -1)
            self.tight[i] = tset
            self.face_dim[i] = 4 - rank_q([self.normals[u] for u in tset]) if tset else 4

        self.active = [i for i in range(1, len(self.points)) if self.face_dim[i] < 3]

        self.dual_tight: dict[int, frozenset[int]] = {}
        for u_idx, m in enumerate(self.dual):
            if m == (0, 0, 0, 0):
                self.dual_tight[u_idx] = frozenset()
                continue
            tset = frozenset(i for i in range(1, len(self.points)) if dot(m, self.points[i]) == -1)
            self.dual_tight[u_idx] = tset

        self.h11, self.h21 = self._batyrev_hodge()
        self.pure_rigid = [i for i in self.active if self.braun(i) == (1, 0, 0)]

    def dual_interior_count(self, i: int) -> int:
        """Number of strictly interior points of the dual face to the minimal face carrying point i."""
        tset = self.tight[i]
        if not tset:
            return 0
        # Dual face consists of m in self.dual with m.p == -1 for all p in same face as i
        same_face = [j for j in range(1, len(self.points)) if tset <= self.tight[j]]
        dim_dual = 3 - self.face_dim[i]
        if dim_dual <= 0:
            return 0
        cnt = 0
        for m in self.dual:
            if m == (0, 0, 0, 0):
                continue
            if all(dot(m, self.points[j]) == -1 for j in same_face):
                # Strictly interior to dual face iff m.p > -1 for all vertices NOT on this face
                if all(
                    dot(m, self.points[j]) > -1
                    for j in range(1, len(self.points))
                    if self.face_dim[j] == 0 and not (tset <= self.tight[j])
                ):
                    cnt += 1
        return cnt

    def _batyrev_hodge(self) -> tuple[int, int]:
        # Standard Batyrev formula
        facet_int_n = sum(1 for i in range(1, len(self.points)) if self.face_dim[i] == 3)
        two_corr = 0
        faces2: dict[frozenset[int], list[int]] = {}
        for i in self.active:
            if self.face_dim[i] == 2:
                faces2.setdefault(self.tight[i], []).append(i)
        for tset, pts in faces2.items():
            g = self.dual_interior_count(pts[0])
            two_corr += len(pts) * g
        h11 = len(self.points) - 5 - facet_int_n + two_corr

        # Dual side
        dual_fdim: dict[int, int] = {}
        for u_idx, m in enumerate(self.dual):
            if m == (0, 0, 0, 0):
                dual_fdim[u_idx] = 4
            else:
                tset = self.dual_tight[u_idx]
                dual_fdim[u_idx] = 4 - rank_q([self.points[v] for v in tset]) if tset else 4
        facet_int_m = sum(1 for u_idx in range(len(self.dual)) if dual_fdim[u_idx] == 3)
        dtwo = 0
        dfaces2: dict[frozenset[int], list[int]] = {}
        for u_idx, fd in dual_fdim.items():
            if fd == 2:
                dfaces2.setdefault(self.dual_tight[u_idx], []).append(u_idx)
        for tset, us in dfaces2.items():
            # Dual to a 2-face of M is a 1-face (edge) of N
            edge_int = sum(
                1 for i in self.active if self.face_dim[i] == 1 and i in tset
            )
            dtwo += len(us) * edge_int
        h21 = len(self.dual) - 5 - facet_int_m + dtwo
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


# ------------------------------------------------------------------ 2-face star screen

def _orient2d(p: tuple[int, int], q: tuple[int, int], r: tuple[int, int]) -> int:
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def screen_2face_stars(
    P: ReflexivePolytope,
    find_dp1: bool = True,
    find_f0: bool = True,
) -> dict[str, list[dict[str, Any]]]:
    """Enumerate all smooth empty P^2 triangles, dP_1 quads, and F_0 quads on 2-faces."""
    op = sorted(P.pure_rigid)
    faces: dict[frozenset[int], list[int]] = {}
    for i in P.active:
        if P.face_dim[i] == 2:
            faces.setdefault(P.tight[i], []).append(i)

    p2_hits: list[dict[str, Any]] = []
    dp1_hits: list[dict[str, Any]] = []
    f0_hits: list[dict[str, Any]] = []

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
            if P.dual_interior_count(s) > 0:
                continue
            others = [i for i in members if i != s]
            S = xy[s]

            # 1. Empty P^2 triangles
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
                    p2_hits.append(
                        {
                            "type": "P2",
                            "dp_n": 0,
                            "ray": s,
                            "star_verts": [a, b, c],
                            "barycentre": bary,
                            "d_rig": rk,
                            "target_rank": P.h11 - 1,
                            "zero_deficit": rk == P.h11 - 1,
                            "tight_facets": sorted(tight),
                        }
                    )

            # 2. Smooth dP_1 quads (u1 + u3 = 0, u2 + u4 = u1)
            if find_dp1:
                pt_map = {tuple(P.points[i][k] - P.points[s][k] for k in range(4)): i for i in others}
                seen_q: set[frozenset[int]] = set()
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
                        if qset in seen_q or _orient2d(S, xy[a], xy[b]) == 0:
                            continue
                        cyc = [a, b, c, d] if _orient2d(S, xy[a], xy[b]) > 0 else [a, d, c, b]
                        ok_conv = all(
                            _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], xy[cyc[(e + 2) % 4]]) > 0
                            and _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], S) > 0
                            for e in range(4)
                        )
                        if not ok_conv:
                            continue
                        clean = True
                        for q in others:
                            if q in qset:
                                continue
                            Q = xy[q]
                            if all(
                                _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], Q) >= 0
                                for e in range(4)
                            ):
                                clean = False
                                break
                        if clean:
                            seen_q.add(qset)
                            rest = sorted(set(op) - set(cyc) - {s})
                            rk = class_rank(P.active, P.points, rest)
                            dp1_hits.append(
                                {
                                    "type": "dP1",
                                    "dp_n": 1,
                                    "ray": s,
                                    "star_verts": cyc,
                                    "d_rig": rk,
                                    "target_rank": P.h11 - 2,
                                    "zero_deficit": rk == P.h11 - 2,
                                    "tight_facets": sorted(tight),
                                }
                            )

            # 3. Smooth F_0 quads (u1 + u3 = 0, u2 + u4 = 0)
            if find_f0:
                pt_map_f0 = {tuple(P.points[i][k] - P.points[s][k] for k in range(4)): i for i in others}
                seen_f0: set[frozenset[int]] = set()
                antipodes: list[tuple[int, int]] = []
                used: set[int] = set()
                for a in others:
                    if a in used:
                        continue
                    u1 = tuple(P.points[a][k] - P.points[s][k] for k in range(4))
                    neg_u1 = tuple(-x for x in u1)
                    if neg_u1 in pt_map_f0 and pt_map_f0[neg_u1] != a:
                        c = pt_map_f0[neg_u1]
                        antipodes.append((a, c))
                        used.add(a)
                        used.add(c)
                for (a, c), (b, d) in combinations(antipodes, 2):
                    qset = frozenset({a, b, c, d})
                    if qset in seen_f0 or _orient2d(S, xy[a], xy[b]) == 0:
                        continue
                    cyc = [a, b, c, d] if _orient2d(S, xy[a], xy[b]) > 0 else [a, d, c, b]
                    ok_conv = all(
                        _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], xy[cyc[(e + 2) % 4]]) > 0
                        and _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], S) > 0
                        for e in range(4)
                    )
                    if not ok_conv:
                        continue
                    clean = True
                    for q in others:
                        if q in qset:
                            continue
                        Q = xy[q]
                        if all(
                            _orient2d(xy[cyc[e]], xy[cyc[(e + 1) % 4]], Q) >= 0
                            for e in range(4)
                        ):
                            clean = False
                            break
                    if clean:
                        seen_f0.add(qset)
                        rest = sorted(set(op) - set(cyc) - {s})
                        rk = class_rank(P.active, P.points, rest)
                        f0_hits.append(
                            {
                                "type": "F0",
                                "dp_n": 1,
                                "ray": s,
                                "star_verts": cyc,
                                "d_rig": rk,
                                "target_rank": P.h11 - 2,
                                "zero_deficit": rk == P.h11 - 2,
                                "tight_facets": sorted(tight),
                            }
                        )

    return {"p2_hits": p2_hits, "dp1_hits": dp1_hits, "f0_hits": f0_hits}


# ------------------------------------------------------------------ Certified FRST

_HULL_STRATEGIES = (
    ("norm_QbbQcQ12", False, "Qbb Qc Q12"),
    ("plain", False, None),
    ("affine_reduced_Q12", True, "Qbb Qc Q12"),
    ("affine_reduced", True, None),
)


def _lift_certified(
    points: list[tuple[int, int, int, int]],
    F: list[int],
    h: dict[int, Fraction],
    cell: tuple[int, int, int, int],
) -> bool:
    if len(set(cell)) != 4 or det_q([points[i] for i in cell]) == 0:
        return False
    a = solve_q([list(points[i]) for i in cell], [h[i] for i in cell])
    return all(h[q] - sum(a[k] * points[q][k] for k in range(4)) > 0 for q in F if q not in cell)


def _facet_lower_cells(
    points: list[tuple[int, int, int, int]],
    F: list[int],
    h: dict[int, Fraction],
    axes: tuple[int, int, int],
    strategy: int,
) -> set[tuple[int, int, int, int]] | None:
    _, reduce_affine, options = _HULL_STRATEGIES[strategy]
    coords = np.array([[points[i][k] for k in axes] for i in F], dtype=float)
    if reduce_affine:
        hv = [h[i] for i in F]
        idx = [0]
        for k in range(1, len(F)):
            trial = idx + [k]
            if (
                rank_q([[points[F[j]][a] - points[F[idx[0]]][a] for a in axes] for j in trial[1:]])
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
    cells: set[tuple[int, int, int, int]] = set()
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
) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]], int]:
    """Exact certified fine regular star triangulation via per-facet lifting certificates."""
    cones_set: set[tuple[int, int, int, int]] = set()
    for u in normals:
        F = [i for i in active if dot(u, points[i]) == -1]
        if len(F) == 4:
            c = tuple(sorted(F))
            if abs(int(det_q([points[i] for i in c]))) == 0:
                raise ValueError(f"Degenerate 4-point facet {c}")
            cones_set.add(c)
            continue
        base = points[F[0]]
        diffs = [[p - q for p, q in zip(points[i], base)] for i in F]
        axes = next(
            ax for ax in combinations(range(4), 3) if rank_q([[d[k] for k in ax] for d in diffs]) == 3
        )
        facet_vol = round(
            ConvexHull(np.array([[0, 0, 0, 0]] + [points[i] for i in F], dtype=float)).volume * 24
        )
        ok_cells = None
        for strat in range(len(_HULL_STRATEGIES)):
            cells = _facet_lower_cells(points, F, heights, axes, strat)
            if (
                cells is not None
                and sum(abs(det_q([points[i] for i in c])) for c in cells) == facet_vol
                and all(_lift_certified(points, F, heights, c) for c in cells)
            ):
                ok_cells = cells
                break
        if ok_cells is None:
            raise ValueError(f"Could not certify facet lifting for normal {u}")
        cones_set.update(ok_cells)

    cones = sorted(cones_set)
    used_rays: set[int] = set()
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    total_vol = 0
    for cone in cones:
        d = abs(int(det_q([points[i] for i in cone])))
        if d == 0:
            raise ValueError(f"Degenerate cone {cone}")
        total_vol += d
        used_rays.update(cone)
        for f in combinations(cone, 3):
            walls.setdefault(f, []).append(cone)

    if used_rays != set(active):
        raise ValueError(f"Not fine: used {len(used_rays)}/{len(active)} active rays")
    for w, cs in walls.items():
        if len(cs) != 2:
            raise ValueError(f"Broken wall {w}: {len(cs)} incident cones")

    return cones, walls, total_vol


def build_targeted_frst(
    P: ReflexivePolytope,
    target_ray: int,
    star_verts: list[int],
    tight_facets: list[int],
    max_seeds: int = 12,
) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]], int, dict[int, Fraction], int]:
    """Build an exact certified FRST realizing a targeted 2-face star around target_ray."""
    tight = frozenset(tight_facets)
    face_members = {i for i in P.active if tight <= P.tight[i]}
    base = P.points[next(iter(face_members))]
    diffs = [tuple(P.points[i][k] - base[k] for k in range(4)) for i in face_members]
    pair = next(
        (a, b)
        for a, b in combinations(range(4), 2)
        if rank_q([[d[a], d[b]] for d in diffs]) == 2
    )

    def _proj(pt: tuple[int, int, int, int]) -> tuple[int, int]:
        return (pt[pair[0]], pt[pair[1]])

    S = _proj(P.points[target_ray])
    cyc = list(star_verts)
    if len(cyc) == 3 and _orient2d(_proj(P.points[cyc[0]]), _proj(P.points[cyc[1]]), _proj(P.points[cyc[2]])) < 0:
        cyc = [cyc[0], cyc[2], cyc[1]]
    edge_funcs = []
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
            pr = _proj(pt)
            pl_tri = max(
                [Fraction(0)]
                + [Fraction(-_orient2d(p0, p1, pr), val_s) for p0, p1, val_s in edge_funcs]
            )
            h[i] = pl_w * pl_tri + sc / Fraction(100)
        try:
            cones, walls, vol = star_triangulation_certified(P.points, h, P.active, P.normals)
        except ValueError:
            continue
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


# ------------------------------------------------------------------ IntersectionRing & Contraction

class IntersectionRing:
    """Exact ambient and CY3 anticanonical hypersurface triple intersection numbers."""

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

    def neighbours(self, i: int) -> list[int]:
        return sorted(self.link.get(frozenset((i,)), set()))

    def A(self, a: int, b: int, c: int, d: int) -> Fraction:
        return self._A(tuple(sorted((a, b, c, d))))

    def _ambient(self, tup: tuple[int, int, int, int]) -> Fraction:
        s = frozenset(tup)
        if len(s) == 4:
            m = self.mult.get(s)
            return Fraction(1, m) if m else Fraction(0)
        # If distinct indices do not span a cone in the fan, intersection is 0
        if s not in self.link:
            return Fraction(0)
        # Pick a repeated index r and use a linear relation sum_k (u.v_k) D_k = 0 with u.v_r = 1
        # and u.v_q = 0 for other distinct rays in tup!
        counts: dict[int, int] = {}
        for x in tup:
            counts[x] = counts.get(x, 0) + 1
        r = next(x for x, cnt in counts.items() if cnt >= 2)
        others = [x for x in sorted(s) if x != r]
        # Find a 4-cone containing s to build a dual vector u with u.v_r = 1 and u.v_o = 0
        cone = next(c for c in self.cones if s.issubset(c))
        rhs = [1 if x == r else 0 for x in cone]
        u = solve_q([list(self.v[x]) for x in cone], rhs)
        # Replace one copy of r using D_r = - sum_{k != r} (u.v_k) D_k
        rest = list(tup)
        rest.remove(r)
        # Only rays k in link(rest) union rest can give nonzero intersection
        cand = set(self.link.get(frozenset(rest), set())) | set(rest)
        cand.discard(r)
        total = Fraction(0)
        for k in cand:
            coeff = sum(u[j] * self.v[k][j] for j in range(4))
            if coeff:
                total -= coeff * self._A(tuple(sorted(rest + [k])))
        return total

    def kappa(self, i: int, j: int, k: int) -> Fraction:
        key = tuple(sorted((i, j, k)))
        val = self._kappa.get(key)
        if val is not None:
            return val
        s = frozenset(key)
        if s not in self.link and len(s) > 1:
            self._kappa[key] = Fraction(0)
            return Fraction(0)
        # X ~ sum_{all active rays rho} D_rho; nonzero only on link(s) U s
        cand = set(self.link.get(s, set())) | set(s)
        total = sum((self.A(i, j, k, rho) for rho in cand), Fraction(0))
        self._kappa[key] = total
        return total

    def c2_dot(self, i: int) -> Fraction:
        # On CY3 hypersurface X in smooth toric 4-fold, c2(X) = sum_{a < b} D_a D_b - ...
        # Standard exact toric identity: int_X c2(X).D_i = 12 * chi_h(D_i) - 2*D_i^3?
        # No! Directly from adjunction on smooth ambient 4-fold:
        #   c(T_V) = prod_rho (1 + D_rho), c(T_X) = c(T_V) / (1 + sum_rho D_rho)
        #   c2(T_X) = c2(T_V) = sum_{a < b} D_a D_b (since c1(T_V) = sum D_rho = [X] => c1(T_X)=0).
        #   So int_X c2(X).D_i = sum_{a < b} kappa(a, b, i)!
        nbrs = sorted(set(self.neighbours(i)) | {i})
        total = Fraction(0)
        for idx_a, a in enumerate(nbrs):
            for b in nbrs[idx_a + 1 :]:
                total += self.kappa(a, b, i)
        return total


def _lp_max_pos(N: np.ndarray, rows: list[list[Fraction]], lower: list[int], cap_rows: list[int] | None = None):
    A = np.array([[float(x) for x in r] for r in rows], dtype=float)
    B = A @ N
    k = N.shape[1]
    if cap_rows is None:
        return linprog(
            [0.0] * k,
            A_ub=-B,
            b_ub=[-float(x) for x in lower],
            bounds=[(None, None)] * k,
            method="highs",
        )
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
) -> dict[str, Any]:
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
        cone: solve_q([list(P.points[i]) for i in cone], [-psi_of[i] for i in cone])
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
    return {
        "status": "NOT_BIG" if failures else "CERTIFIED",
        "zero_walls": len(zero),
        "total_walls": len(wrows),
        "psi_denominator_digits": len(str(den)),
        "orbits_checked": sum(1 for f in by_face if s not in f),
        "orbits_passed_2face_rule": relaxed,
    }


# ------------------------------------------------------------------ 15-Parity Orientifold Screen

def parity_bits(v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return (int(v[0]) & 1, int(v[1]) & 1, int(v[2]) & 1, int(v[3]) & 1)


def xor_bits(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x ^ y for x, y in zip(a, b))


def enumerate_15_parity_orientifolds(
    P: ReflexivePolytope,
    ring: IntersectionRing,
    target_ray: int,
    meet_S: set[int],
    cubes: dict[int, Fraction],
    c2: dict[int, Fraction],
) -> list[dict[str, Any]]:
    """Evaluate all 15 nonzero F_2^4 single-parity involutions WITHOUT filtering s_is_o7."""
    pbits = {i: parity_bits(P.points[i]) for i in P.active}
    cones2: set[tuple[int, int]] = set()
    cones3: set[tuple[int, int, int]] = set()
    for cone in ring.cones:
        for e in combinations(cone, 2):
            cones2.add(tuple(sorted(e)))
        for f in combinations(cone, 3):
            cones3.add(tuple(sorted(f)))

    cones2_meet_X: set[tuple[int, int]] = set()
    for i, j in cones2:
        nbrs = set(ring.link.get(frozenset((i, j)), set())) | {i, j}
        if any(ring.kappa(i, j, k) != 0 for k in nbrs):
            cones2_meet_X.add((i, j))

    cones3_kappa: dict[tuple[int, int, int], Fraction] = {}
    for tri in cones3:
        kv = ring.kappa(*tri)
        if kv != 0:
            cones3_kappa[tri] = kv

    target_lefschetz_zero = 2 * (2 + P.h11 + P.h21)
    L_naive = Fraction(2 + P.h11 + P.h21, 2)
    disjoint_rigids = sorted(set(P.pure_rigid) - meet_S - {target_ray})
    lM = len(P.dual)
    fi_M = sorted(
        u for u, tset in P.dual_tight.items() if tset and rank_q([P.points[v] for v in tset]) == 1
    )

    out: list[dict[str, Any]] = []
    for mask in range(1, 16):
        t = ((mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1)
        o7 = sorted(i for i in P.active if pbits[i] == t)
        if not o7:
            continue
        o7_set = set(o7)
        odd_monomials = sum(1 for m in P.dual if (dot(m, t) & 1) == 1)
        even_monomials = lM - odd_monomials
        if odd_monomials == 0:
            continue
        odd_fi_M = sum(1 for u in fi_M if (dot(P.dual[u], t) & 1) == 1)
        eq465_match = (even_monomials == odd_fi_M) and (odd_fi_M >= 1)

        o7_intersections = [(i, j) for (i, j) in cones2_meet_X if i in o7_set and j in o7_set]
        o5_curves = [
            (i, j)
            for (i, j) in cones2_meet_X
            if i not in o7_set and j not in o7_set and xor_bits(pbits[i], pbits[j]) == t
        ]

        o3_total = Fraction(0)
        o3_on_S = Fraction(0)
        for (i, j, l), kv in cones3_kappa.items():
            if i in o7_set or j in o7_set or l in o7_set:
                continue
            if xor_bits(xor_bits(pbits[i], pbits[j]), pbits[l]) == t:
                o3_total += kv
                if target_ray in (i, j, l):
                    o3_on_S += kv

        sum_chi_o7 = sum((cubes[i] + c2[i] for i in o7), Fraction(0))
        lefschetz_sum = sum_chi_o7 + o3_total
        lefschetz_int = o3_total.denominator == 1 and o3_total >= 0 and sum_chi_o7.denominator == 1
        diff_lef = int(target_lefschetz_zero - lefschetz_sum) if lefschetz_int else -1
        lefschetz_valid = (
            lefschetz_int and diff_lef >= 0 and (diff_lef % 4 == 0) and (diff_lef // 4 <= P.h21)
        )
        h21_plus = (diff_lef // 4) if lefschetz_valid else None
        h21_minus = (P.h21 - h21_plus) if h21_plus is not None else None
        L_true = (lefschetz_sum / 4) if lefschetz_valid else None

        s_is_o7 = target_ray in o7_set
        o7_meeting_s = sorted(i for i in o7 if i in meet_S)
        so8_condensers = [k for k in disjoint_rigids if k in o7_set]
        e3_condensers = [k for k in disjoint_rigids if k not in o7_set]
        smooth_o3_o7 = (
            len(o5_curves) == 0
            and len(o7_intersections) == 0
            and lefschetz_valid
            and (h21_minus is not None and h21_minus >= 1)
        )
        if smooth_o3_o7 and h21_plus == 0 and eq465_match:
            flux_status = "CERTIFIED_H3_MINUS"
        elif smooth_o3_o7 and h21_plus == 0:
            flux_status = "H21_ZERO_EQ465_MISMATCH"
        elif smooth_o3_o7 and h21_plus is not None and h21_plus >= 1:
            flux_status = "H3_MINUS_SUBLATTICE_REQUIRED"
        else:
            flux_status = "NON_SMOOTH_OR_INVALID"

        out.append(
            {
                "parity_t": list(t),
                "o7_rays": o7,
                "o7_count": len(o7),
                "o7_intersections_count": len(o7_intersections),
                "o5_curves_count": len(o5_curves),
                "even_monomials_in_Delta": even_monomials,
                "odd_monomials_in_Delta": odd_monomials,
                "odd_facet_interior_M": odd_fi_M,
                "eq465_match": eq465_match,
                "sum_chi_O7": int(sum_chi_o7) if sum_chi_o7.denominator == 1 else str(sum_chi_o7),
                "N_O3": int(o3_total) if o3_total.denominator == 1 else str(o3_total),
                "lefschetz_target_h21_zero": target_lefschetz_zero,
                "lefschetz_sum": int(lefschetz_sum) if lefschetz_sum.denominator == 1 else str(lefschetz_sum),
                "lefschetz_valid": lefschetz_valid,
                "h21_plus": h21_plus,
                "h21_minus": h21_minus,
                "L_budget": str(L_true) if L_true is not None else str(L_naive),
                "smooth_o3_o7": smooth_o3_o7,
                "orientifold_flux_lattice_status": flux_status,
                "s_is_o7": s_is_o7,
                "o7_meeting_S": o7_meeting_s,
                "o3_on_S": int(o3_on_S) if o3_on_S.denominator == 1 else str(o3_on_S),
                "e3_condenser_count": len(e3_condensers),
                "so8_condenser_count": len(so8_condensers),
            }
        )
    return out
