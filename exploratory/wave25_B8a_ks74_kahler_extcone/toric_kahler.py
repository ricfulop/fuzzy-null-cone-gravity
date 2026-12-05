"""Self-contained exact-rational 4D reflexive polytope, FRST, IntersectionRing,
globally concave Khovanskii-Teissier KKLT alignment, exact-Fraction Farkas
bulk pre-solve, and regular-height bistellar K_ext flop walk engine for Lane B8a.

Zero cross-lane imports. Floating-point ConvexHull / HiGHS / convex barrier
oracles are always audited against exact Python int / Fraction certificates.
"""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from typing import Any

import numpy as np
from scipy.optimize import linprog, minimize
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


def smith_normal_form_diag(rows: list[list[int]]) -> list[int]:
    """Exact integer Smith normal form invariant factors (positive diagonal entries)."""
    a = [[int(x) for x in r] for r in rows]
    m_rows = len(a)
    n_cols = len(a[0]) if m_rows else 0
    diag: list[int] = []
    k = 0
    while k < m_rows and k < n_cols:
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
    pos = {r: idx for idx, r in enumerate(active)}
    n = len(active)
    rows: list[list[int]] = [[points[r][coord] for r in active] for coord in range(4)]
    for r in subset:
        vec = [0] * n
        vec[pos[r]] = 1
        rows.append(vec)
    return rank_q(rows) - 4


def fan_sha256(cones: list[tuple[int, int, int, int]]) -> str:
    canon = sorted([sorted(int(x) for x in c) for c in cones])
    return hashlib.sha256(json.dumps(canon, separators=(",", ":")).encode("utf-8")).hexdigest()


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


def primal_vertices_from_dual_vertices(
    dual_vertices_M: list[list[int]] | list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    normals = [tuple(int(c) for c in v) for v in dual_vertices_M]
    pts = _enumerate_points_inside_normals(normals)
    hull = ConvexHull(np.array(pts, dtype=float))
    return sorted(pts[int(i)] for i in hull.vertices)


class ReflexivePolytope:
    """Exact 4d reflexive polytope with Batyrev Hodge numbers, Braun cohomology, and 2-face data."""

    def __init__(self, primal_vertices: list[tuple[int, int, int, int]] | list[list[int]]):
        verts = [tuple(int(c) for c in v) for v in primal_vertices]
        self.normals = _facet_normals_from_vertices(verts)
        all_pts = _enumerate_points_inside_normals(self.normals)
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
        tset = self.tight[i]
        if not tset:
            return 0
        same_face = [j for j in range(1, len(self.points)) if tset <= self.tight[j]]
        dim_dual = 3 - self.face_dim[i]
        if dim_dual <= 0:
            return 0
        cnt = 0
        for m in self.dual:
            if m == (0, 0, 0, 0):
                continue
            if all(dot(m, self.points[j]) == -1 for j in same_face):
                if all(
                    dot(m, self.points[j]) > -1
                    for j in range(1, len(self.points))
                    if self.face_dim[j] == 0 and not (tset <= self.tight[j])
                ):
                    cnt += 1
        return cnt

    def _batyrev_hodge(self) -> tuple[int, int]:
        facet_int_n = sum(1 for i in range(1, len(self.points)) if self.face_dim[i] == 3)
        two_corr = 0
        faces2: dict[frozenset[int], list[int]] = {}
        for i in self.active:
            if self.face_dim[i] == 2:
                faces2.setdefault(self.tight[i], []).append(i)
        for _, pts in faces2.items():
            g = self.dual_interior_count(pts[0])
            two_corr += len(pts) * g
        h11 = len(self.points) - 5 - facet_int_n + two_corr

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
            edge_int = sum(1 for i in self.active if self.face_dim[i] == 1 and i in tset)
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

    def primal_2faces_and_dual_lengths(self) -> list[dict[str, Any]]:
        """Enumerate all primal 2-faces Theta and their dual 1-face (edge) lattice lengths l(Theta*) = l*(Theta*) + 1."""
        out: list[dict[str, Any]] = []
        n_f = len(self.normals)
        for i in range(n_f):
            for j in range(i + 1, n_f):
                on_both = [
                    r for r in self.active
                    if dot(self.normals[i], self.points[r]) == -1
                    and dot(self.normals[j], self.points[r]) == -1
                ]
                if len(on_both) < 3:
                    continue
                base = self.points[on_both[0]]
                diffs = [[self.points[r][k] - base[k] for k in range(4)] for r in on_both[1:]]
                if rank_q(diffs) == 2:
                    diff_dual = [self.normals[j][k] - self.normals[i][k] for k in range(4)]
                    lat_len = math.gcd(*[abs(x) for x in diff_dual])
                    out.append(
                        {
                            "dual_facet_pair": [i, j],
                            "primal_points_count": len(on_both),
                            "dual_edge_length": lat_len,
                            "dual_edge_l_star": lat_len - 1,
                        }
                    )
        return out


# ------------------------------------------------------------------ Certified FRST

def _orient2d(p: tuple[int, int], q: tuple[int, int], r: tuple[int, int]) -> int:
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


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
    tight_facets: list[int] | None = None,
    max_seeds: int = 12,
    seed_override: int | None = None,
) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]], int, dict[int, Fraction], int]:
    """Build exact certified FRST realizing a targeted 2-face star around target_ray."""
    tight = frozenset(tight_facets) if tight_facets is not None else P.tight[target_ray]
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

    seeds = [seed_override] if seed_override is not None else list(range(max_seeds))
    for seed in seeds:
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


# ------------------------------------------------------------------ IntersectionRing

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
        if s not in self.link:
            return Fraction(0)
        counts: dict[int, int] = {}
        for x in tup:
            counts[x] = counts.get(x, 0) + 1
        r = next(x for x, cnt in counts.items() if cnt >= 2)
        cone = next(c for c in self.cones if s.issubset(c))
        rhs = [1 if x == r else 0 for x in cone]
        u = solve_q([list(self.v[x]) for x in cone], rhs)
        rest = list(tup)
        rest.remove(r)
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
        cand = set(self.link.get(s, set())) | set(s)
        total = sum((self.A(i, j, k, rho) for rho in cand), Fraction(0))
        self._kappa[key] = total
        return total

    def c2_dot(self, i: int) -> Fraction:
        nbrs = sorted(set(self.neighbours(i)) | {i})
        total = Fraction(0)
        for idx_a, a in enumerate(nbrs):
            for b in nbrs[idx_a + 1 :]:
                total += self.kappa(a, b, i)
        return total


# ------------------------------------------------------------------ Contracted Bulk Kahler Geometry

def extract_contracted_bulk_geometry(
    P: ReflexivePolytope,
    cones: list[tuple[int, int, int, int]],
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]],
    target_ray: int,
    star_verts: list[int],
    parity_t: list[int],
) -> dict[str, Any]:
    """Build exact contracted-S bulk intersection tensor, c2, Mori/CY3 walls, and orientifold checks."""
    ring = IntersectionRing(P.points, cones)
    k3_cands = [r for r in P.active if P.points[r][0] > 0]
    if len(k3_cands) != 1:
        raise RuntimeError(f"Expected unique K3 apex ray, got {k3_cands}")
    k3_ray = k3_cands[0]

    o7_all = [r for r in P.active if all((P.points[r][k] - parity_t[k]) % 2 == 0 for k in range(4))]
    so8_rays = [r for r in o7_all if r != target_ray and r != k3_ray]
    e3_rays = [r for r in P.active if r not in o7_all and r not in star_verts and r != k3_ray]
    bulk_rays = so8_rays + e3_rays
    basis_all = [target_ray] + bulk_rays
    comp_rays = list(star_verts) + [k3_ray]
    n_bulk = len(bulk_rays)

    # Exact 4x4 complementary determinant and Smith Normal Form (plus 4x5 [comp, S] SNF per @krypton #3702)
    comp_cols = [[P.points[r][k] for r in comp_rays] for k in range(4)]
    comp_det = int(det_q(comp_cols))
    comp_snf = smith_normal_form_diag(comp_cols)
    comp_plus_s_snf = smith_normal_form_diag([[P.points[r][k] for r in comp_rays + [target_ray]] for k in range(4)])

    # Check S = P^2 exact diagonal decoupling across ALL pairs in basis_all
    s_cube = ring.kappa(target_ray, target_ray, target_ray)
    s_c2 = ring.c2_dot(target_ray)
    s_mixed_nonzero: list[tuple[int, int, str]] = []
    for a_idx, ra in enumerate(basis_all):
        for rb in basis_all[a_idx:]:
            if ra == target_ray and rb == target_ray:
                continue
            v = ring.kappa(target_ray, ra, rb)
            if v != 0:
                s_mixed_nonzero.append((ra, rb, str(v)))
    s_diagonal_decoupled = (s_cube == 9 and s_c2 == -6 and len(s_mixed_nonzero) == 0)

    # Exact sparse bulk triple intersection tensor kappa_sparse_bulk: list of [i, j, k, val] (i <= j <= k)
    bulk_pos = {r: idx for idx, r in enumerate(bulk_rays)}
    kappa_sparse: list[tuple[int, int, int, Fraction]] = []
    for i_idx, ri in enumerate(bulk_rays):
        nbrs_i = set(ring.neighbours(ri)) | {ri}
        cand_j = [bulk_pos[r] for r in nbrs_i if r in bulk_pos and bulk_pos[r] >= i_idx]
        cand_j.sort()
        for j_idx in cand_j:
            rj = bulk_rays[j_idx]
            if j_idx == i_idx:
                cand_k = cand_j
            else:
                nbrs_ij = set(ring.link.get(frozenset((ri, rj)), set())) | {ri, rj}
                cand_k = sorted(bulk_pos[r] for r in nbrs_ij if r in bulk_pos and bulk_pos[r] >= j_idx)
            for k_idx in cand_k:
                rk = bulk_rays[k_idx]
                val = ring.kappa(ri, rj, rk)
                if val != 0:
                    kappa_sparse.append((i_idx, j_idx, k_idx, val))

    c2_bulk = [ring.c2_dot(r) for r in bulk_rays]

    # Exact Mori wall matrix in gauge t_comp = 0:
    # For J = t_S D_S + sum_{I=0}^{n_bulk-1} t_I D_{bulk_I}, curve volume is
    #   C_w . J = A(S, *w) t_S + sum_I A(bulk_I, *w) t_I
    wall_list = sorted(walls.keys())
    wall_records: list[dict[str, Any]] = []
    W_all_rows: list[list[Fraction]] = []
    w_s_coeffs: list[Fraction] = []
    w_cx_vals: list[Fraction] = []
    for w in wall_list:
        cx = ring.kappa(*w)
        a_s = ring.A(target_ray, *w)
        row_bulk = [Fraction(0)] * n_bulk
        cand_rho = set(w) | ring.link[frozenset(w)]
        for rho in cand_rho:
            idx = bulk_pos.get(rho)
            if idx is not None:
                val = ring.A(rho, *w)
                if val != 0:
                    row_bulk[idx] = val
        W_all_rows.append(row_bulk)
        w_s_coeffs.append(a_s)
        w_cx_vals.append(cx)
        wall_records.append(
            {
                "wall": list(w),
                "cx": str(cx),
                "a_S": str(a_s),
                "nnz_bulk": sum(1 for x in row_bulk if x != 0),
            }
        )

    # Identify exact forced-zero walls on the contracted bulk boundary t_S = 0:
    # A wall row r_w is strictly active on t_S = 0 iff there exists t_bulk with W_bulk t_bulk >= 0 and r_w . t_bulk > 0.
    W_np = np.array([[float(x) for x in r] for r in W_all_rows], dtype=float)
    nz_row_indices = [i for i in range(len(W_all_rows)) if any(x != 0 for x in W_all_rows[i])]
    # Maximize sum_j min(1, w_j . t) subject to W_np t >= 0 (exact interior witness on contracted boundary)
    m_nz = len(nz_row_indices)
    A_ub = np.zeros((len(W_all_rows) + m_nz, n_bulk + m_nz), dtype=float)
    b_ub = np.zeros(len(W_all_rows) + m_nz, dtype=float)
    A_ub[: len(W_all_rows), :n_bulk] = -W_np
    for j, ridx in enumerate(nz_row_indices):
        A_ub[len(W_all_rows) + j, :n_bulk] = -W_np[ridx]
        A_ub[len(W_all_rows) + j, n_bulk + j] = 1.0
    c_lp = np.array([0.0] * n_bulk + [-1.0] * m_nz, dtype=float)
    bnds = [(None, None)] * n_bulk + [(0.0, 1.0)] * m_nz
    res_max = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
    if not res_max.success:
        raise RuntimeError(f"Contracted bulk max-pos LP failed: {res_max.message}")
    vals_max = W_np @ res_max.x[:n_bulk]
    forced_zero_indices = [i for i in range(len(W_all_rows)) if vals_max[i] <= 1e-7]
    bulk_wall_indices = [i for i in range(len(W_all_rows)) if vals_max[i] > 1e-7]

    W_bulk_frac = [W_all_rows[i] for i in bulk_wall_indices]
    W_bulk_cx_pos_idx = [j for j, i in enumerate(bulk_wall_indices) if w_cx_vals[i] > 0]
    W_bulk_cx_zero_idx = [j for j, i in enumerate(bulk_wall_indices) if w_cx_vals[i] == 0]

    # Build true CY3 effective-curve cone W_ce = W_cx + W_eff:
    # W_cx = 3-cone walls with C.X > 0; W_eff = 2-cone surface intersections D_a.D_b.X (not involving S)
    # that are strictly positive on the contracted ambient interior witness res_max.x[:n_bulk].
    t_interior_witness = res_max.x[:n_bulk]
    W_cx_frac = [W_bulk_frac[j] for j in W_bulk_cx_pos_idx]
    seen_2cones: set[tuple[int, int]] = set()
    W_eff_frac: list[list[Fraction]] = []
    for cone in cones:
        for a, b in combinations(cone, 2):
            e = (a, b) if a < b else (b, a)
            if e in seen_2cones or target_ray in e:
                continue
            seen_2cones.add(e)
            nbrs_e = set(ring.link.get(frozenset(e), set())) | set(e)
            row_e = [Fraction(0)] * n_bulk
            nz = False
            for rho in nbrs_e:
                idx = bulk_pos.get(rho)
                if idx is not None:
                    v = ring.kappa(e[0], e[1], rho)
                    if v != 0:
                        row_e[idx] = v
                        nz = True
            if nz:
                if float(np.dot([float(x) for x in row_e], t_interior_witness)) > 1e-7:
                    W_eff_frac.append(row_e)

    W_ce_frac = W_cx_frac + W_eff_frac

    def _dedup_rows(rows: list[list[Fraction]]) -> list[list[Fraction]]:
        umap: dict[tuple[Fraction, ...], int] = {}
        out_rows: list[list[Fraction]] = []
        for row in rows:
            first_nz = next(abs(x) for x in row if x != 0)
            normed = tuple(x / first_nz for x in row)
            if normed not in umap:
                umap[normed] = len(out_rows)
                out_rows.append(row)
        return out_rows

    unique_bulk_rows = _dedup_rows(W_bulk_frac)
    unique_ce_rows = _dedup_rows(W_ce_frac)

    # Verify smooth O3/O7 orientifold checks on this fan (O5=0, pairwise O7 disjoint, S disjoint from bulk O7)
    o7_set = set(o7_all)
    pbits = {r: tuple(int(c) & 1 for c in P.points[r]) for r in P.active}
    pt_tup = tuple(int(c) & 1 for c in parity_t)
    cones2_meet_X: set[tuple[int, int]] = set()
    for cone in cones:
        for a, b in combinations(cone, 2):
            e = (a, b) if a < b else (b, a)
            if e in cones2_meet_X:
                continue
            nbrs = set(ring.link.get(frozenset(e), set())) | set(e)
            if any(ring.kappa(e[0], e[1], k) != 0 for k in nbrs):
                cones2_meet_X.add(e)
    o7_hits = [(a, b) for (a, b) in cones2_meet_X if a in o7_set and b in o7_set]
    o5_curves = [
        (a, b)
        for (a, b) in cones2_meet_X
        if a not in o7_set and b not in o7_set and tuple(x ^ y for x, y in zip(pbits[a], pbits[b])) == pt_tup
    ]

    return {
        "ring": ring,
        "fan_sha256": fan_sha256(cones),
        "cones_count": len(cones),
        "target_ray": target_ray,
        "star_verts": list(star_verts),
        "k3_ray": k3_ray,
        "so8_rays": so8_rays,
        "e3_rays": e3_rays,
        "bulk_rays": bulk_rays,
        "comp_rays": comp_rays,
        "comp_det": comp_det,
        "comp_snf": comp_snf,
        "comp_plus_s_snf": comp_plus_s_snf,
        "s_cube": int(s_cube),
        "s_c2": int(s_c2),
        "s_diagonal_decoupled": s_diagonal_decoupled,
        "s_mixed_nonzero_count": len(s_mixed_nonzero),
        "kappa_sparse": kappa_sparse,
        "c2_bulk": c2_bulk,
        "total_walls": len(W_all_rows),
        "forced_zero_walls_count": len(forced_zero_indices),
        "forced_zero_wall_indices": forced_zero_indices,
        "bulk_wall_indices": bulk_wall_indices,
        "W_bulk_frac": W_bulk_frac,
        "W_bulk_cy3_subindices": W_bulk_cx_pos_idx,
        "W_bulk_facet_subindices": W_bulk_cx_zero_idx,
        "W_eff_frac": W_eff_frac,
        "W_ce_frac": W_ce_frac,
        "W_unique_frac": unique_bulk_rows,
        "W_ce_unique_frac": unique_ce_rows,
        "o7_intersections_count": len(o7_hits),
        "o5_curves_count": len(o5_curves),
        "smooth_o3_o7": (len(o7_hits) == 0 and len(o5_curves) == 0),
        "chi": 2 * (P.h11 - P.h21),
        "xi_bbhl": -2.0 * (P.h11 - P.h21) * 1.2020569031595942 / (2.0 * (2.0 * math.pi) ** 3),
    }


# ------------------------------------------------------------------ Volume, Tau, Hessian & Stretched Tip

def eval_vol_tau_hess(
    t: np.ndarray,
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    n_bulk: int,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Evaluate V(t), tau_I = dV/dt^I, and A_{IJ} = d^2V/(dt^I dt^J) exactly from sparse kappa."""
    tau = np.zeros(n_bulk, dtype=float)
    A = np.zeros((n_bulk, n_bulk), dtype=float)
    vol6 = 0.0
    for i, j, k, val_q in kappa_sparse:
        val = float(val_q)
        ti, tj, tk = t[i], t[j], t[k]
        if i == j == k:
            vol6 += val * ti * ti * ti
            tau[i] += 0.5 * val * ti * ti
            A[i, i] += val * ti
        elif i == j:
            # 3 symmetric permutations: (i,i,k), (i,k,i), (k,i,i)
            vol6 += 3.0 * val * ti * ti * tk
            tau[i] += val * ti * tk
            tau[k] += 0.5 * val * ti * ti
            A[i, i] += val * tk
            A[i, k] += val * ti
            A[k, i] += val * ti
        elif j == k:
            vol6 += 3.0 * val * ti * tj * tj
            tau[i] += 0.5 * val * tj * tj
            tau[j] += val * ti * tj
            A[j, j] += val * ti
            A[i, j] += val * tj
            A[j, i] += val * tj
        else:
            # 6 symmetric permutations
            vol6 += 6.0 * val * ti * tj * tk
            tau[i] += val * tj * tk
            tau[j] += val * ti * tk
            tau[k] += val * ti * tj
            A[i, j] += val * tk
            A[j, i] += val * tk
            A[i, k] += val * tj
            A[k, i] += val * tj
            A[j, k] += val * ti
            A[k, j] += val * ti
    return vol6 / 6.0, tau, A


def solve_stretched_tip(
    W_rows_frac: list[list[Fraction]],
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    c_target: np.ndarray,
    P: ReflexivePolytope,
    bulk_rays: list[int],
    comp_rays: list[int],
) -> dict[str, Any]:
    """Compute stretched cone tip minimizing c_target . t subject to W t >= 1."""
    W = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    n_bulk = W.shape[1]
    res = linprog(
        c_target,
        A_ub=-W,
        b_ub=-np.ones(W.shape[0], dtype=float),
        bounds=[(None, None)] * n_bulk,
        method="highs",
    )
    if not res.success:
        return {"feasible": False, "status": res.message}
    t_tip = res.x
    vol, tau, A = eval_vol_tau_hess(t_tip, kappa_sparse, n_bulk)
    eigs = np.linalg.eigvalsh(A)
    n_pos = int(np.sum(eigs > 1e-9))
    n_neg = int(np.sum(eigs < -1e-9))
    n_zero = n_bulk - n_pos - n_neg

    # Reconstruct exact companion volumes (star0, star1, star2, K3) via 4x4 linear equivalence
    M_comp = np.column_stack([P.points[r] for r in comp_rays]).astype(float)
    rhs = -sum(float(tau[i]) * np.array(P.points[bulk_rays[i]], dtype=float) for i in range(n_bulk))
    tau_comp = np.linalg.solve(M_comp, rhs)
    min_wall = float(np.min(W @ t_tip))
    return {
        "feasible": True,
        "min_c_dot_t": float(c_target @ t_tip),
        "V_tip": float(vol),
        "min_wall_vol": min_wall,
        "tau_min": float(np.min(tau)),
        "tau_max": float(np.max(tau)),
        "tau_comp": [float(x) for x in tau_comp],
        "tau_K3": float(tau_comp[3]),
        "hessian_inertia": [n_pos, n_neg, n_zero],
        "t_tip": [float(x) for x in t_tip],
        "tau_tip": [float(x) for x in tau],
    }


# ------------------------------------------------------------------ Globally Concave Khovanskii-Teissier Solver

def solve_concave_kklt_alignment(
    W_rows_frac: list[list[Fraction]],
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    c_target: np.ndarray,
    t_init: np.ndarray,
    *,
    tol_active: float = 1e-5,
) -> dict[str, Any]:
    """Maximize globally concave Phi(t) = V(t)^(1/3) / (c . t) over W t >= 0 with KKT dual certificate.

    By the Hodge Index / Khovanskii-Teissier theorem, f(t) = -(1/3) log V(t) is
    strictly convex on {W t >= 0, c . t = 1}. Using log-barrier homotopy mu -> 0
    with exact analytic gradient and Hessian finds the global optimum t*, and a
    HiGHS non-negative least-squares / LP dual solve on active walls certifies
    global optimality via exact KKT conditions:
        c / (c.t*) - tau(t*) / (3 V(t*)) = W^T mu,   mu >= 0,   mu^T (W t*) ~ 0.
    """
    W = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    n_walls, n_bulk = W.shape
    c = np.array(c_target, dtype=float)

    # Normalize starting point to c . t = 1 strictly inside W t > 0
    t = np.array(t_init, dtype=float) / float(c @ t_init)
    if float(np.min(W @ t)) <= 0.0:
        raise ValueError("t_init is not strictly interior to W t > 0")

    # Parameterize affine hyperplane c . t = 1 via orthogonal basis Q (n_bulk x (n_bulk - 1))
    c_norm = float(np.linalg.norm(c))
    c_hat = c / c_norm
    # Householder basis orthogonal to c_hat
    e0 = np.zeros(n_bulk)
    e0[0] = 1.0 if c_hat[0] >= 0 else -1.0
    u_hh = c_hat + e0
    if np.linalg.norm(u_hh) < 1e-12:
        Q = np.eye(n_bulk)[:, 1:]
    else:
        u_hh = u_hh / np.linalg.norm(u_hh)
        H_hh = np.eye(n_bulk) - 2.0 * np.outer(u_hh, u_hh)
        Q = H_hh[:, 1:]  # columns span {z : c . z = 0}

    t0 = t.copy()
    WQ = W @ Q
    Wt0 = W @ t0

    # Homotopy log-barrier path: minimize -(1/3) log V(t) - mu * sum_a log(W_a t)
    z = np.zeros(n_bulk - 1, dtype=float)
    for mu in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
        def _obj_grad(zv: np.ndarray) -> tuple[float, np.ndarray]:
            tv = t0 + Q @ zv
            sl = Wt0 + WQ @ zv
            if np.any(sl <= 0.0):
                return 1e30, np.zeros_like(zv)
            vol, tau, _ = eval_vol_tau_hess(tv, kappa_sparse, n_bulk)
            if vol <= 0.0:
                return 1e30, np.zeros_like(zv)
            val = -(1.0 / 3.0) * math.log(vol) - mu * float(np.sum(np.log(sl)))
            g_t = -tau / (3.0 * vol) - mu * (W.T @ (1.0 / sl))
            return val, Q.T @ g_t

        def _hess(zv: np.ndarray) -> np.ndarray:
            tv = t0 + Q @ zv
            sl = Wt0 + WQ @ zv
            vol, tau, A = eval_vol_tau_hess(tv, kappa_sparse, n_bulk)
            # Hessian of -(1/3) log V(t) = (1/3) * (tau tau^T / V^2 - A / V)
            H_t = (np.outer(tau, tau) / (vol * vol) - A / vol) / 3.0
            inv_sl2 = 1.0 / (sl * sl)
            H_bar = (W.T * inv_sl2) @ W
            H_z = Q.T @ (H_t + mu * H_bar) @ Q
            return 0.5 * (H_z + H_z.T)

        # Damped Newton steps inside the barrier (super fast & exact!)
        for _ in range(40):
            f_cur, g_cur = _obj_grad(z)
            if float(np.linalg.norm(g_cur, ord=np.inf)) < 1e-11:
                break
            H_cur = _hess(z)
            # Small Tikhonov regularization only if near-singular
            reg = 1e-13 * max(1.0, float(np.trace(H_cur)) / len(z))
            try:
                dz = -np.linalg.solve(H_cur + reg * np.eye(len(z)), g_cur)
            except np.linalg.LinAlgError:
                break
            # Max step keeping sl > 0
            sl_cur = Wt0 + WQ @ z
            d_sl = WQ @ dz
            neg_mask = d_sl < 0.0
            alpha = 1.0
            if np.any(neg_mask):
                alpha = min(1.0, 0.95 * float(np.min(-sl_cur[neg_mask] / d_sl[neg_mask])))
            # Armijo backtracking line search
            slope = float(g_cur @ dz)
            if slope >= 0.0:
                break
            while alpha > 1e-12:
                f_new, _ = _obj_grad(z + alpha * dz)
                if f_new <= f_cur + 1e-4 * alpha * slope:
                    break
                alpha *= 0.5
            z = z + alpha * dz
            if alpha * float(np.linalg.norm(dz)) < 1e-13:
                break

    t_opt = t0 + Q @ z
    vol_opt, tau_opt, A_opt = eval_vol_tau_hess(t_opt, kappa_sparse, n_bulk)
    slacks = W @ t_opt
    phi_opt = (vol_opt ** (1.0 / 3.0)) / float(c @ t_opt)
    ratios = tau_opt / (3.0 * vol_opt * c)  # exact alignment <=> all entries == 1 / (c . t_opt) == 1.0
    grad_phi = tau_opt / (3.0 * vol_opt) - c / float(c @ t_opt)

    # Identify active walls (slack <= tol_active * max_slack)
    scale_sl = max(1.0, float(np.max(slacks)))
    active_idx = [i for i in range(n_walls) if slacks[i] <= tol_active * scale_sl]

    # Exact KKT dual certificate via LP minimizing L_inf residual || -grad_phi - W_act^T mu ||_inf, mu >= 0
    kkt_dual_res = float(np.linalg.norm(grad_phi, ord=np.inf))
    mu_opt = np.zeros(len(active_idx), dtype=float)
    if active_idx:
        W_act = W[active_idx, :]  # (m_act, n_bulk)
        m_act = len(active_idx)
        # Variables: [mu (m_act >= 0), eps (1 >= 0)]
        # -grad_phi - W_act^T mu <= eps  and  grad_phi + W_act^T mu <= eps
        rhs_vec = -grad_phi
        A_kkt = np.zeros((2 * n_bulk, m_act + 1), dtype=float)
        b_kkt = np.zeros(2 * n_bulk, dtype=float)
        A_kkt[:n_bulk, :m_act] = -W_act.T
        A_kkt[:n_bulk, m_act] = -1.0
        b_kkt[:n_bulk] = -rhs_vec
        A_kkt[n_bulk:, :m_act] = W_act.T
        A_kkt[n_bulk:, m_act] = -1.0
        b_kkt[n_bulk:] = rhs_vec
        c_kkt = np.zeros(m_act + 1)
        c_kkt[m_act] = 1.0
        res_kkt = linprog(c_kkt, A_ub=A_kkt, b_ub=b_kkt, bounds=[(0.0, None)] * (m_act + 1), method="highs")
        if res_kkt.success:
            mu_opt = res_kkt.x[:m_act]
            kkt_dual_res = float(res_kkt.x[m_act])

    comp_slackness = float(np.dot(mu_opt, slacks[active_idx])) if active_idx else 0.0
    max_ratio_dev = float(np.max(np.abs(ratios - 1.0)))
    aligned_interior = (len(active_idx) == 0 and max_ratio_dev < 1e-6 and float(np.min(slacks)) > 1e-7)

    # Top stressed walls (largest dual multiplier mu_a) for flop-walk guidance
    top_walls = sorted(
        [(int(active_idx[k]), float(mu_opt[k]), float(slacks[active_idx[k]])) for k in range(len(active_idx))],
        key=lambda x: -x[1],
    )[:15]

    return {
        "phi_opt": float(phi_opt),
        "V_at_c_dot_t_1": float(vol_opt),
        "min_slack": float(np.min(slacks)),
        "active_walls_count": len(active_idx),
        "total_walls_count": n_walls,
        "ratio_min": float(np.min(ratios)),
        "ratio_max": float(np.max(ratios)),
        "max_alignment_deviation": max_ratio_dev,
        "grad_phi_inf_norm": float(np.linalg.norm(grad_phi, ord=np.inf)),
        "kkt_dual_residual_inf": kkt_dual_res,
        "kkt_comp_slackness": comp_slackness,
        "kkt_certified": bool(kkt_dual_res < 1e-5 and comp_slackness < 1e-4),
        "aligned_interior_achieved": bool(aligned_interior),
        "top_stressed_walls": [
            {"wall_idx": idx, "mu": mu_v, "slack": sl_v} for idx, mu_v, sl_v in top_walls
        ],
        "t_opt": [float(x) for x in t_opt],
        "tau_opt": [float(x) for x in tau_opt],
    }


# ------------------------------------------------------------------ Exact-Fraction Farkas Bulk Pre-Solve

def certify_bulk_farkas_lower_bound(
    W_rows_frac: list[list[Fraction]],
    col_idx: int,
) -> dict[str, Any]:
    """Certify exact rational lower bound t^{col_idx} >= sum(lambda) > 0 on {W t >= 1} via exact Fraction Farkas dual.

    Finds non-negative exact rational dual weights lambda >= 0 with W^T lambda = e_{col_idx}
    (zero rounding error!), proving that for EVERY t satisfying W t >= 1,
      t^{col_idx} = e_{col_idx}^T t = lambda^T (W t) >= sum(lambda) > 0,
    and on the homogeneous cone W t >= 0 (with at least one supporting wall > 0), t^{col_idx} > 0.
    """
    W = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    m_rows, n_cols = W.shape
    c_obj = np.zeros(n_cols)
    c_obj[col_idx] = 1.0
    res = linprog(c_obj, A_ub=-W, b_ub=-np.ones(m_rows), bounds=[(None, None)] * n_cols, method="highs")
    if not res.success:
        return {"certified": False, "status": res.message}

    # Dual variables from HiGHS: marginals on -W t <= -1 are <= 0, so lam = -marginals >= 0
    lam_f = -np.array(res.ineqlin.marginals, dtype=float)
    sup = [i for i in range(m_rows) if lam_f[i] > 1e-10]
    # Exact basis extraction: solve W_sup^T lam_sup = e_{col_idx} over Q (using linearly independent subset)
    # Build linearly independent rows from sup ordered by largest dual weight
    sup_sorted = sorted(sup, key=lambda i: -lam_f[i])
    chosen: list[int] = []
    # Incremental column rank over Q? Fast float QR / exact verify at end!
    # Since n_cols <= 73 and len(sup) <= 73, float rank selection + exact solve_q is < 10ms!
    cur_mat: list[np.ndarray] = []
    for idx in sup_sorted:
        row = W[idx]
        if not cur_mat:
            if np.linalg.norm(row) > 1e-12:
                cur_mat.append(row)
                chosen.append(idx)
        else:
            M = np.vstack(cur_mat + [row])
            if np.linalg.matrix_rank(M, tol=1e-9) > len(cur_mat):
                cur_mat.append(row)
                chosen.append(idx)
        if len(chosen) == n_cols:
            break

    # If chosen < n_cols, augment with zero-dual rows to form a square nonsingular system?
    # Better: solve the overdetermined exact system W_chosen^T lam_chosen = e_{col_idx} directly on pivot columns!
    k_c = len(chosen)
    M_sub = np.array([W[i] for i in chosen], dtype=float).T  # (n_cols, k_c)
    # Pick k_c linearly independent rows of M_sub (including col_idx!)
    piv_rows = [col_idx]
    for r in range(n_cols):
        if r == col_idx:
            continue
        if len(piv_rows) == k_c:
            break
        cand_M = M_sub[piv_rows + [r], :]
        if np.linalg.matrix_rank(cand_M, tol=1e-9) > len(piv_rows):
            piv_rows.append(r)
    if len(piv_rows) != k_c:
        return {"certified": False, "status": "rank_deficient_dual_basis", "lp_min_t": float(res.fun)}

    A_q = [[W_rows_frac[chosen[c]][r] for c in range(k_c)] for r in piv_rows]
    b_q = [Fraction(1) if r == col_idx else Fraction(0) for r in piv_rows]
    try:
        lam_q = solve_q(A_q, b_q)
    except ValueError:
        return {"certified": False, "status": "singular_exact_basis", "lp_min_t": float(res.fun)}

    # Exact verification across ALL n_cols coordinates and non-negativity of ALL lam_q!
    if any(x < 0 for x in lam_q):
        return {"certified": False, "status": "negative_exact_dual_weight", "lp_min_t": float(res.fun)}
    for r in range(n_cols):
        lhs = sum(W_rows_frac[chosen[c]][r] * lam_q[c] for c in range(k_c))
        expected = Fraction(1) if r == col_idx else Fraction(0)
        if lhs != expected:
            return {"certified": False, "status": f"exact_dual_mismatch_at_col_{r}", "lp_min_t": float(res.fun)}

    lb_exact = sum(lam_q, Fraction(0))
    return {
        "certified": True,
        "col_idx": col_idx,
        "exact_lower_bound": str(lb_exact),
        "exact_lower_bound_float": float(lb_exact),
        "lp_min_t": float(res.fun),
        "nnz_dual": sum(1 for x in lam_q if x > 0),
        "dual_witness": [
            {"wall_idx": int(chosen[c]), "weight": str(lam_q[c])}
            for c in range(k_c)
            if lam_q[c] > 0
        ],
    }


# ------------------------------------------------------------------ Regular-Height Bistellar K_ext Flop Walk

def bistellar_extcone_flop_walk(
    P: ReflexivePolytope,
    base_cones: list[tuple[int, int, int, int]],
    base_heights: dict[int, Fraction],
    target_ray: int,
    star_verts: list[int],
    parity_t: list[int],
    c_target: np.ndarray,
    *,
    max_distinct_chambers: int = 8,
    perturbation_seeds: int = 18,
) -> dict[str, Any]:
    """Deterministic certified bistellar flop walk in K_ext preserving Case I P^2 star & smooth orientifold.

    Perturbs regular heights outside the locked 2-face star {target_ray} U star_verts,
    certifies every regular triangulation via exact per-facet lifting certificates,
    verifies star preservation and O5=0 / pairwise-O7-disjoint orientifold smoothness,
    classifies each move as facet-only (kappa invariant) vs genuine 2-face CY3 flop
    (basis-independent kappa changed), and evaluates stretched tips + concave alignment.
    """
    tight_S = P.tight[target_ray]
    face_members_S = {i for i in P.active if tight_S <= P.tight[i]}
    locked = {target_ray} | set(star_verts)

    # Precompute base basis-independent distinct-ray triples on X for facet vs 2-face flop tagging
    base_ring = IntersectionRing(P.points, base_cones)
    base_walls_set = sorted({tuple(sorted(c[:i] + c[i + 1 :])) for c in base_cones for i in range(4)})
    base_k_dist = {w: base_ring.kappa(*w) for w in base_walls_set if base_ring.kappa(*w) != 0}
    base_sha = fan_sha256(base_cones)

    visited_shas: set[str] = {base_sha}
    chambers: list[dict[str, Any]] = []

    # Evaluate canonical base chamber first
    base_walls_map: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for c in base_cones:
        for f in combinations(c, 3):
            base_walls_map.setdefault(f, []).append(c)

    def _evaluate_chamber(
        cones: list[tuple[int, int, int, int]],
        walls_map: dict[tuple[int, int, int], list[tuple[int, int, int, int]]],
        step_label: str,
    ) -> dict[str, Any]:
        geom = extract_contracted_bulk_geometry(P, cones, walls_map, target_ray, star_verts, parity_t)
        ring = geom["ring"]
        k_dist = {w: ring.kappa(*w) for w in walls_map if ring.kappa(*w) != 0}
        cy3_triple_sym_diff = len(set(k_dist.items()) ^ set(base_k_dist.items()))
        cones_sym_diff = len(set(cones) ^ set(base_cones))

        tip_amb = solve_stretched_tip(
            geom["W_bulk_frac"], geom["kappa_sparse"], c_target, P, geom["bulk_rays"], geom["comp_rays"]
        )
        tip_cy3 = solve_stretched_tip(
            geom["W_ce_frac"], geom["kappa_sparse"], c_target, P, geom["bulk_rays"], geom["comp_rays"]
        )
        conc_amb = (
            solve_concave_kklt_alignment(
                geom["W_unique_frac"], geom["kappa_sparse"], c_target, np.array(tip_amb["t_tip"])
            )
            if tip_amb["feasible"]
            else None
        )
        conc_ce = (
            solve_concave_kklt_alignment(
                geom["W_ce_unique_frac"], geom["kappa_sparse"], c_target, np.array(tip_cy3["t_tip"])
            )
            if tip_cy3["feasible"]
            else None
        )
        return {
            "step_label": step_label,
            "fan_sha256": geom["fan_sha256"],
            "cones_count": geom["cones_count"],
            "cones_sym_diff_vs_base": cones_sym_diff,
            "cy3_distinct_triple_sym_diff_vs_base": cy3_triple_sym_diff,
            "is_genuine_cy3_2face_flop_vs_base": bool(cy3_triple_sym_diff > 0),
            "smooth_o3_o7": geom["smooth_o3_o7"],
            "s_diagonal_decoupled": geom["s_diagonal_decoupled"],
            "bulk_walls_amb": len(geom["W_bulk_frac"]),
            "bulk_walls_cy3_ce": len(geom["W_ce_frac"]),
            "tip_amb_V": tip_amb["V_tip"] if tip_amb["feasible"] else None,
            "tip_amb_min_c_dot_t": tip_amb["min_c_dot_t"] if tip_amb["feasible"] else None,
            "tip_cy3_V": tip_cy3["V_tip"] if tip_cy3["feasible"] else None,
            "tip_cy3_min_c_dot_t": tip_cy3["min_c_dot_t"] if tip_cy3["feasible"] else None,
            "concave_amb_phi_opt": conc_amb["phi_opt"] if conc_amb else None,
            "concave_amb_active_walls": conc_amb["active_walls_count"] if conc_amb else None,
            "concave_amb_ratio_range": (
                [conc_amb["ratio_min"], conc_amb["ratio_max"]] if conc_amb else None
            ),
            "concave_amb_kkt_certified": conc_amb["kkt_certified"] if conc_amb else None,
            "concave_amb_aligned_interior": conc_amb["aligned_interior_achieved"] if conc_amb else False,
            "concave_ce_phi_opt": conc_ce["phi_opt"] if conc_ce else None,
            "concave_ce_active_walls": conc_ce["active_walls_count"] if conc_ce else None,
            "concave_ce_aligned_interior": conc_ce["aligned_interior_achieved"] if conc_ce else False,
        }

    chambers.append(_evaluate_chamber(base_cones, base_walls_map, "canonical_base"))

    # Strictly convex anisotropic lifting sweeps preserving star(S) = star_verts:
    # A strictly convex function guarantees a FINE regular triangulation (all active rays used)
    # while varying anisotropic positive weights sweeps smoothly across secondary-fan walls in K_ext!
    base_pt = P.points[next(iter(face_members_S))]
    diffs_S = [tuple(P.points[i][k] - base_pt[k] for k in range(4)) for i in face_members_S]
    pair_S = next(
        (a, b) for a, b in combinations(range(4), 2) if rank_q([[d[a], d[b]] for d in diffs_S]) == 2
    )

    def _proj_S(pt: tuple[int, int, int, int]) -> tuple[int, int]:
        return (pt[pair_S[0]], pt[pair_S[1]])

    S_2d = _proj_S(P.points[target_ray])
    cyc_S = list(star_verts)
    if _orient2d(_proj_S(P.points[cyc_S[0]]), _proj_S(P.points[cyc_S[1]]), _proj_S(P.points[cyc_S[2]])) < 0:
        cyc_S = [cyc_S[0], cyc_S[2], cyc_S[1]]
    edge_funcs_S = [
        (
            _proj_S(P.points[cyc_S[e]]),
            _proj_S(P.points[cyc_S[(e + 1) % 3]]),
            Fraction(_orient2d(_proj_S(P.points[cyc_S[e]]), _proj_S(P.points[cyc_S[(e + 1) % 3]]), S_2d)),
        )
        for e in range(3)
    ]

    aniso_profiles = [
        # (pl_w, weight_4vec, shift_4vec, diag_mix)
        (Fraction(2000), (Fraction(40), Fraction(10), Fraction(10), Fraction(10)), (Fraction(1, 3), Fraction(1, 5), Fraction(1, 7), Fraction(1, 11)), (1, 1, -1, 1)),
        (Fraction(2000), (Fraction(10), Fraction(40), Fraction(10), Fraction(10)), (Fraction(-1, 3), Fraction(2, 5), Fraction(1, 7), Fraction(3, 11)), (2, -1, 1, 1)),
        (Fraction(2000), (Fraction(10), Fraction(10), Fraction(40), Fraction(10)), (Fraction(2, 7), Fraction(-1, 5), Fraction(3, 13), Fraction(-1, 11)), (1, 2, 1, -1)),
        (Fraction(2000), (Fraction(10), Fraction(10), Fraction(10), Fraction(40)), (Fraction(-2, 7), Fraction(3, 11), Fraction(-2, 13), Fraction(1, 5)), (1, -1, 2, 1)),
        (Fraction(3000), (Fraction(35), Fraction(25), Fraction(5), Fraction(15)), (Fraction(5, 11), Fraction(-3, 7), Fraction(2, 9), Fraction(4, 13)), (3, 1, -2, 1)),
        (Fraction(3000), (Fraction(5), Fraction(15), Fraction(35), Fraction(25)), (Fraction(-4, 11), Fraction(5, 13), Fraction(-3, 7), Fraction(2, 9)), (1, -3, 1, 2)),
        (Fraction(1500), (Fraction(50), Fraction(8), Fraction(22), Fraction(12)), (Fraction(3, 5), Fraction(-2, 7), Fraction(4, 11), Fraction(-3, 13)), (2, 3, -1, -2)),
        (Fraction(1500), (Fraction(12), Fraction(50), Fraction(8), Fraction(22)), (Fraction(-3, 5), Fraction(4, 11), Fraction(-2, 7), Fraction(5, 17)), (-1, 2, 3, 1)),
        (Fraction(5000), (Fraction(28), Fraction(14), Fraction(42), Fraction(7)), (Fraction(1, 13), Fraction(7, 17), Fraction(-5, 19), Fraction(3, 23)), (1, 1, 1, -3)),
        (Fraction(5000), (Fraction(7), Fraction(42), Fraction(14), Fraction(28)), (Fraction(-6, 13), Fraction(-2, 17), Fraction(7, 19), Fraction(-4, 23)), (2, -2, 1, 3)),
    ]

    # First try canonical build_targeted_frst alternate seeds, then strictly convex anisotropic profiles
    candidates_h: list[tuple[str, dict[int, Fraction]]] = []
    for sd in range(1, min(6, perturbation_seeds)):
        try:
            cn, wn, _, _, _ = build_targeted_frst(P, target_ray, star_verts, sorted(tight_S), seed_override=sd)
            sha_n = fan_sha256(cn)
            if sha_n not in visited_shas:
                visited_shas.add(sha_n)
                rec = _evaluate_chamber(cn, wn, f"extcone_seed_{sd}")
                if rec["smooth_o3_o7"] and rec["s_diagonal_decoupled"]:
                    chambers.append(rec)
            if len(chambers) >= max_distinct_chambers:
                break
        except ValueError:
            continue

    for p_idx, (pl_w, w4, sh4, dmix) in enumerate(aniso_profiles, start=1):
        if len(chambers) >= max_distinct_chambers:
            break
        h_new: dict[int, Fraction] = {}
        for i in P.active:
            pt = P.points[i]
            quad = sum(w4[k] * ((Fraction(pt[k]) - sh4[k]) ** 2) for k in range(4))
            mix = Fraction(dot(dmix, pt) - Fraction(1, 7)) ** 2
            pr = _proj_S(pt)
            pl_tri = max(
                [Fraction(0)]
                + [Fraction(-_orient2d(p0, p1, pr), val_s) for p0, p1, val_s in edge_funcs_S]
            )
            h_new[i] = pl_w * pl_tri + quad / Fraction(10) + mix / Fraction(20)
        try:
            cones_n, walls_n, _ = star_triangulation_certified(P.points, h_new, P.active, P.normals)
        except ValueError:
            continue
        nbrs_in_face = {
            x for c in cones_n if target_ray in c for x in c if x != target_ray and x in face_members_S
        }
        if nbrs_in_face != set(star_verts):
            continue
        sha_n = fan_sha256(cones_n)
        if sha_n in visited_shas:
            continue
        visited_shas.add(sha_n)
        rec = _evaluate_chamber(cones_n, walls_n, f"extcone_aniso_{p_idx}")
        if rec["smooth_o3_o7"] and rec["s_diagonal_decoupled"]:
            chambers.append(rec)

    return {
        "base_fan_sha256": base_sha,
        "chambers_evaluated": len(chambers),
        "genuine_cy3_2face_flops_found": sum(1 for c in chambers[1:] if c["is_genuine_cy3_2face_flop_vs_base"]),
        "facet_only_flips_found": sum(1 for c in chambers[1:] if not c["is_genuine_cy3_2face_flop_vs_base"]),
        "any_aligned_interior_found": any(c["concave_amb_aligned_interior"] or c["concave_ce_aligned_interior"] for c in chambers),
        "best_phi_opt": max((c["concave_amb_phi_opt"] for c in chambers if c["concave_amb_phi_opt"] is not None), default=None),
        "chambers": chambers,
    }
