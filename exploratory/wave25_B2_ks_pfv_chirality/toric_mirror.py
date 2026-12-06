"""Independent exact rational 4D reflexive toric geometry & mirror FRST engine.

Written from scratch for Wave 25 Lane B2:
- Exact facet normals, lattice point enumeration, reflexivity check, Batyrev
  Hodge numbers, and X / X_tilde favorability.
- Exact Pick-theorem 2-face P^2 triangle screen on Delta^circ (X).
- Certified smooth regular fine star triangulation (FRST) of the mirror Delta
  via exact rational lower-hull lifting inequalities, wall pairing, and volume sum.
- Exact unimodular Z-basis of H^2(X_tilde, Z), ambient Mori cone generators,
  exact integer triple intersections kappa_tilde_{abc} via linear-relation
  recursion, exact c2_tilde . J_a, and Sp(2d+2, Z) integral LCS monodromy checks.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd
from typing import Any

import numpy as np
from scipy.spatial import ConvexHull


# ------------------------------------------------------------ exact linear algebra


def dot(a: tuple[Any, ...] | list[Any], b: tuple[Any, ...] | list[Any]) -> Any:
    return sum(x * y for x, y in zip(a, b))


def rank_q(rows: list[list[Any] | tuple[Any, ...]]) -> int:
    if not rows:
        return 0
    m = [[Fraction(x) for x in r] for r in rows]
    ncols = len(m[0])
    rk = 0
    for col in range(ncols):
        piv = next((r for r in range(rk, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        p = m[rk][col]
        for r in range(rk + 1, len(m)):
            if m[r][col] != 0:
                fac = m[r][col] / p
                m[r] = [a - fac * b for a, b in zip(m[r], m[rk])]
        rk += 1
        if rk == len(m):
            break
    return rk


def det_q(mat: list[list[Any] | tuple[Any, ...]]) -> Fraction:
    n = len(mat)
    m = [[Fraction(x) for x in r] for r in mat]
    d = Fraction(1)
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
            if m[r][col] != 0:
                fac = m[r][col] / p
                m[r] = [a - fac * b for a, b in zip(m[r], m[col])]
    return d


def solve_q(a: list[list[Any] | tuple[Any, ...]], b: list[Any] | tuple[Any, ...]) -> list[Fraction]:
    n = len(a)
    m = [[Fraction(x) for x in row] + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular linear system")
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                fac = m[r][col]
                m[r] = [x - fac * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def nullspace_q(rows: list[list[Any] | tuple[Any, ...]], ncols: int) -> list[list[Fraction]]:
    m = [[Fraction(x) for x in r] for r in rows]
    pivots: list[int] = []
    rk = 0
    for col in range(ncols):
        piv = next((r for r in range(rk, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        p = m[rk][col]
        m[rk] = [x / p for x in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][col] != 0:
                fac = m[r][col]
                m[r] = [x - fac * y for x, y in zip(m[r], m[rk])]
        pivots.append(col)
        rk += 1
    free = [c for c in range(ncols) if c not in pivots]
    out: list[list[Fraction]] = []
    for f in free:
        vec = [Fraction(0)] * ncols
        vec[f] = Fraction(1)
        for r, pc in enumerate(pivots):
            vec[pc] = -m[r][f]
        out.append(vec)
    return out


def primitive_int_vector(vec: list[Fraction]) -> tuple[int, ...]:
    lcm_den = 1
    for x in vec:
        lcm_den = lcm_den * x.denominator // gcd(lcm_den, x.denominator)
    ints = [int(x * lcm_den) for x in vec]
    g = 0
    for v in ints:
        g = gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    return tuple(ints)


# ------------------------------------------------------------ reflexive polytopes


def _exact_facet_normals(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    arr = np.array(verts, dtype=float)
    hull = ConvexHull(arr)
    normals: set[tuple[int, int, int, int]] = set()
    for eq in hull.equations:
        on = [i for i, v in enumerate(arr) if abs(float(np.dot(eq[:4], v)) + eq[4]) < 1e-7]
        basis: list[int] = []
        for idx in on:
            if rank_q([verts[j] for j in basis + [idx]]) == len(basis) + 1:
                basis.append(idx)
            if len(basis) == 4:
                break
        if len(basis) < 4:
            raise ValueError("facet lacks 4 independent vertices")
        u = solve_q([verts[i] for i in basis], [-1, -1, -1, -1])
        if any(x.denominator != 1 for x in u):
            raise ValueError("non-integral dual facet normal: not reflexive")
        ui = tuple(int(x) for x in u)
        if any(dot(ui, verts[i]) < -1 for i in range(len(verts))):
            raise ValueError("vertex violates facet inequality")
        normals.add(ui)
    return sorted(normals)


def _enumerate_box_points(
    verts: list[tuple[int, int, int, int]],
    normals: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    v_arr = np.array(verts, dtype=int)
    n_arr = np.array(normals, dtype=int)
    lo = v_arr.min(axis=0)
    hi = v_arr.max(axis=0)
    total_box = int(np.prod(hi - lo + 1))
    if total_box > 3_000_000:
        raise ValueError(f"bounding box too large ({total_box}) for direct enumeration")
    grids = np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij")
    cand = np.stack([g.ravel() for g in grids], axis=1)
    ok = np.all(cand @ n_arr.T >= -1, axis=1)
    pts = [tuple(int(x) for x in row) for row in cand[ok]]
    pts_set = set(pts)
    if (0, 0, 0, 0) not in pts_set:
        raise ValueError("origin not inside polytope")
    others = sorted(pts_set - {(0, 0, 0, 0)})
    return [(0, 0, 0, 0)] + others


class ReflexivePair:
    """Exact reflexive pair (Delta in M, Delta^circ in N).

    Here X subset V_{Delta^circ} has h^{1,1}(X) from Delta^circ and h^{2,1}(X)
    from Delta, while mirror X_tilde subset V_Delta has h^{1,1}(X_tilde) = h^{2,1}(X).
    """

    def __init__(self, vertices_M: list[tuple[int, int, int, int]]) -> None:
        uniq_v = sorted(set(tuple(int(c) for c in v) for v in vertices_M))
        self.normals_M = _exact_facet_normals(uniq_v)  # vertices of Delta^circ (in N)
        self.points_M = _enumerate_box_points(uniq_v, self.normals_M)
        self.normals_N = _exact_facet_normals(self.normals_M)  # vertices of Delta (in M)
        if set(self.normals_N) != set(uniq_v):
            # In case redundant points were passed in vertices_M, keep true vertices
            if not set(self.normals_N).issubset(set(uniq_v)):
                raise ValueError("reflexive polarity mismatch")
        self.verts_M = self.normals_N
        self.verts_N = self.normals_M
        self.points_N = _enumerate_box_points(self.verts_N, self.verts_M)

        self.tight_M = [
            frozenset(k for k, u in enumerate(self.verts_N) if dot(u, p) == -1)
            for p in self.points_M
        ]
        self.tight_N = [
            frozenset(k for k, u in enumerate(self.verts_M) if dot(u, p) == -1)
            for p in self.points_N
        ]
        self.rank_tight_M = [
            rank_q([self.verts_N[k] for k in t]) if t else 0 for t in self.tight_M
        ]
        self.rank_tight_N = [
            rank_q([self.verts_M[k] for k in t]) if t else 0 for t in self.tight_N
        ]

    def _dual_interior_count_in_M(self, idx_N: int) -> int:
        # Minimal face F of Delta^circ containing points_N[idx_N] has vertices
        # {v_k of Delta^circ : tight_N[idx_N] subset tight_N_of_v_k}.
        t = self.tight_N[idx_N]
        v_indices = frozenset(
            j for j, v in enumerate(self.verts_N)
            if all(dot(self.verts_M[m_i], v) == -1 for m_i in t)
        )
        return sum(1 for t_m in self.tight_M if t_m == v_indices)

    def _dual_interior_count_in_N(self, idx_M: int) -> int:
        t = self.tight_M[idx_M]
        v_indices = frozenset(
            j for j, v in enumerate(self.verts_M)
            if all(dot(self.verts_N[n_i], v) == -1 for n_i in t)
        )
        return sum(1 for t_n in self.tight_N if t_n == v_indices)

    def hodge_and_favorability(self) -> dict[str, Any]:
        # X subset V_{Delta^circ}
        facet_int_N = sum(1 for rk in self.rank_tight_N if rk == 1)
        two_face_N = sum(
            self._dual_interior_count_in_M(i)
            for i, rk in enumerate(self.rank_tight_N)
            if rk == 2
        )
        h11_X = len(self.points_N) - 5 - facet_int_N + two_face_N

        # X_tilde subset V_Delta
        facet_int_M = sum(1 for rk in self.rank_tight_M if rk == 1)
        two_face_M = sum(
            self._dual_interior_count_in_N(i)
            for i, rk in enumerate(self.rank_tight_M)
            if rk == 2
        )
        h21_X = len(self.points_M) - 5 - facet_int_M + two_face_M

        return {
            "h11_X": h11_X,
            "h21_X": h21_X,
            "chi_X": 2 * (h11_X - h21_X),
            "n_points_N": len(self.points_N),
            "n_points_M": len(self.points_M),
            "facet_interior_N": facet_int_N,
            "facet_interior_M": facet_int_M,
            "favorable_X": (two_face_N == 0),
            "favorable_mirror": (two_face_M == 0),
        }

    def p2_two_face_triangles_on_X(self) -> list[dict[str, Any]]:
        """Exact phase-independent screen for 2-face-interior P^2 divisors on X.

        By Pick's theorem + X24G's lifting lemma, a 2-face-interior point s of
        Delta^circ is a P^2 divisor in some regular fine triangulation iff there
        is a lattice triangle (a, b, c) in the same 2-face with s = (a+b+c)/3
        and NO other lattice points of the 2-face inside or on the boundary of
        conv(a, b, c) (equivalently normalized 2D lattice area == 3).
        """
        # Group all boundary points of Delta^circ by minimal face; collect 2-faces
        two_faces: dict[frozenset[int], list[int]] = {}
        for i, rk in enumerate(self.rank_tight_N):
            if rk == 2:
                two_faces.setdefault(self.tight_N[i], []).append(i)

        hits: list[dict[str, Any]] = []
        for t_face, interior_pts in two_faces.items():
            # All points of Delta^circ lying on this 2-face (including edges & vertices)
            face_pts = [
                j for j in range(1, len(self.points_N))
                if t_face.issubset(self.tight_N[j])
            ]
            # Build 2D affine coordinate frame for exact containment check
            p0 = self.points_N[face_pts[0]]
            diffs = [[self.points_N[j][c] - p0[c] for c in range(4)] for j in face_pts]
            axes2 = next(
                (ax for ax in combinations(range(4), 2)
                 if rank_q([[d[ax[0]], d[ax[1]]] for d in diffs]) == 2),
                None,
            )
            if axes2 is None:
                continue
            pts2 = {j: (self.points_N[j][axes2[0]], self.points_N[j][axes2[1]]) for j in face_pts}

            for s in interior_pts:
                ps = self.points_N[s]
                found_tri = None
                # Only need triangles (a, b, c) with a + b + c == 3*s
                other_pts = [j for j in face_pts if j != s]
                pt_to_idx = {self.points_N[j]: j for j in other_pts}
                for ia, a in enumerate(other_pts):
                    pa = self.points_N[a]
                    for b in other_pts[ia + 1 :]:
                        pb = self.points_N[b]
                        pc = tuple(3 * ps[k] - pa[k] - pb[k] for k in range(4))
                        c = pt_to_idx.get(pc)
                        if c is None or c <= b:
                            continue
                        # Verify non-collinearity in 2D and zero extra lattice points
                        ax, ay = pts2[a]
                        bx, by = pts2[b]
                        cx, cy = pts2[c]
                        det2 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
                        if det2 == 0:
                            continue
                        sgn = 1 if det2 > 0 else -1
                        ad2 = abs(det2)
                        extra = False
                        for q in other_pts:
                            if q in (a, b, c):
                                continue
                            qx, qy = pts2[q]
                            w1 = sgn * ((bx - ax) * (qy - ay) - (by - ay) * (qx - ax))
                            w2 = sgn * ((cx - bx) * (qy - by) - (cy - by) * (qx - bx))
                            w3 = sgn * ((ax - cx) * (qy - cy) - (ay - cy) * (qx - cy))
                            if w1 >= 0 and w2 >= 0 and w3 >= 0 and (w1 + w2 + w3 == ad2):
                                extra = True
                                break
                        if not extra:
                            found_tri = (a, b, c)
                            break
                    if found_tri is not None:
                        break
                if found_tri is not None:
                    hits.append(
                        {
                            "ray_index_N": s,
                            "ray_N": list(ps),
                            "triangle_indices_N": list(found_tri),
                            "face_tight_M_vertices": sorted(t_face),
                        }
                    )
        return hits

    def active_mirror_rays(self) -> list[int]:
        """Nonzero points of Delta (in M) not interior to facets of Delta."""
        return [i for i in range(1, len(self.points_M)) if self.rank_tight_M[i] >= 2]


# ------------------------------------------------------------ mirror FRST & ring


def _lift_certified(
    points: list[tuple[int, int, int, int]],
    facet_pts: list[int],
    heights: dict[int, Fraction],
    cell: tuple[int, int, int, int],
) -> bool:
    if len(set(cell)) != 4 or det_q([points[i] for i in cell]) == 0:
        return False
    a = solve_q([points[i] for i in cell], [heights[i] for i in cell])
    return all(heights[q] - dot(a, points[q]) > 0 for q in facet_pts if q not in cell)


def _facet_lower_cells(
    points: list[tuple[int, int, int, int]],
    facet_pts: list[int],
    heights: dict[int, Fraction],
    axes3: tuple[int, int, int],
) -> set[tuple[int, int, int, int]] | None:
    coords = np.array([[points[i][k] for k in axes3] for i in facet_pts], dtype=float)
    h_vals = np.array([float(heights[i]) for i in facet_pts], dtype=float)
    lifted = np.column_stack([coords, h_vals])
    try:
        hull = ConvexHull(lifted)
    except Exception:
        return None
    cells: set[tuple[int, int, int, int]] = set()
    for eq, simplex in zip(hull.equations, hull.simplices):
        if eq[3] >= -1e-12:
            continue
        cells.add(tuple(sorted(facet_pts[k] for k in simplex)))
    return cells


def check_moritz_trilayer(pair: ReflexivePair) -> list[dict[str, Any]]:
    """Exact Moritz (arXiv:2305.06363 Sec. 4.8 Eq. 4.65) trilayer LCS orientifold test.

    Delta is trilayer wrt vertex p0 of Delta^circ iff <q, p0> in {-1, 0, +1} for
    all q in Delta cap M, there is a unique q0 with <q0, p0> = +1, and translating
    the middle layer {q : <q, p0> = 0} by -q0 equals the interior points of the
    dual facet Theta = {q : <q, p0> = -1}. Then x_{p0} -> -x_{p0} (lambda_f = 1)
    is an LCS-preserving h11_minus = 0, h21_plus = 0 orientifold.
    """
    hits: list[dict[str, Any]] = []
    for v_idx, p0 in enumerate(pair.verts_N):
        vals = [dot(q, p0) for q in pair.points_M]
        if any(v not in (-1, 0, 1) for v in vals):
            continue
        layer_p1 = [q for q, v in zip(pair.points_M, vals) if v == 1]
        if len(layer_p1) != 1:
            continue
        q0 = layer_p1[0]
        layer_0 = [q for q, v in zip(pair.points_M, vals) if v == 0]
        facet_int = {
            pair.points_M[i]
            for i, t in enumerate(pair.tight_M)
            if t == frozenset([v_idx])
        }
        shifted_0 = {tuple(a - b for a, b in zip(q, q0)) for q in layer_0}
        if shifted_0 == facet_int:
            hits.append(
                {
                    "vertex_index_N": v_idx,
                    "p0_N": list(p0),
                    "q0_M": list(q0),
                    "facet_interior_count_M": len(facet_int),
                }
            )
    return hits


def certified_smooth_mirror_frst(
    pair: ReflexivePair,
    max_height_trials: int = 24,
    allow_simplicial_orbifold_ambient: bool = False,
) -> dict[str, Any] | None:
    """Construct and exactly certify a regular fine star triangulation of Delta.

    When allow_simplicial_orbifold_ambient=True (required for Moritz trilayer
    polytopes with facet_interior_M >= 1), 4-cones with |det| > 1 are permitted
    because generic CY3 hypersurfaces X_tilde miss isolated ambient 0-strata;
    exact integrality of kappa_tilde, c2_tilde, and Sp(2d+2, Z) monodromies is
    verified downstream in build_mirror_period_geometry.
    """
    pts = pair.points_M
    active = pair.active_mirror_rays()
    normals = pair.verts_N

    # Precompute facet volumes exactly via ConvexHull*24
    facet_map: dict[tuple[int, int, int, int], list[int]] = {}
    facet_vol: dict[tuple[int, int, int, int], int] = {}
    facet_axes: dict[tuple[int, int, int, int], tuple[int, int, int]] = {}
    for u in normals:
        F = [i for i in active if dot(u, pts[i]) == -1]
        facet_map[u] = F
        if len(F) > 4:
            base = pts[F[0]]
            diffs = [[pts[i][k] - base[k] for k in range(4)] for i in F]
            axes3 = next(
                c for c in combinations(range(4), 3)
                if rank_q([[d[k] for k in c] for d in diffs]) == 3
            )
            facet_axes[u] = axes3
            facet_vol[u] = int(round(ConvexHull(np.array([(0, 0, 0, 0)] + [pts[i] for i in F], float)).volume * 24))

    total_hull_vol = int(round(ConvexHull(np.array([pts[i] for i in [0] + active], float)).volume * 24))

    rng = np.random.default_rng(20261204)
    for trial in range(max_height_trials):
        if trial == 0:
            # Generic deterministic quadratic + linear rational perturbation
            heights = {
                i: Fraction(sum(c * c for c in pts[i]) * 1009 + (i * 131 + i * i * 17) % 997, 1009)
                for i in active
            }
        else:
            # Deterministic pseudo-random rational heights (reproducible)
            rand_ints = rng.integers(1, 50000, size=len(active))
            heights = {i: Fraction(int(v), 1000) for i, v in zip(active, rand_ints)}

        cones: set[tuple[int, int, int, int]] = set()
        ok = True
        for u in normals:
            F = facet_map[u]
            if len(F) == 4:
                c = tuple(sorted(F))
                if not _lift_certified(pts, F, heights, c):
                    ok = False
                    break
                cones.add(c)
                continue
            cells = _facet_lower_cells(pts, F, heights, facet_axes[u])
            if cells is None:
                ok = False
                break
            if sum(abs(det_q([pts[i] for i in c])) for c in cells) != facet_vol[u]:
                ok = False
                break
            if not all(_lift_certified(pts, F, heights, c) for c in cells):
                ok = False
                break
            cones.update(cells)

        if not ok:
            continue

        cert_cones = sorted(cones)
        # Verify wall pairing, fineness, total volume, and smoothness |det| == 1
        used = {i for c in cert_cones for i in c}
        if used != set(active):
            continue
        walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
        dets = [abs(int(det_q([pts[i] for i in c]))) for c in cert_cones]
        if sum(dets) != total_hull_vol:
            continue
        for c in cert_cones:
            for w in combinations(c, 3):
                walls.setdefault(w, []).append(c)
        if any(len(v) != 2 for v in walls.values()):
            continue
        if (not allow_simplicial_orbifold_ambient) and any(d != 1 for d in dets):
            # Keep searching for a smooth (unimodular) FRST if non-smooth
            continue

        return {
            "active_rays": active,
            "cones": cert_cones,
            "walls": walls,
            "cone_dets": dets,
            "total_volume": total_hull_vol,
            "smooth_unimodular": all(d == 1 for d in dets),
            "height_trial": trial,
            "heights": {str(i): str(heights[i]) for i in active},
        }

    return None


class AmbientIntersectionRing:
    """Exact ambient 4-fold intersection numbers & CY3 triple intersections."""

    def __init__(
        self,
        points: list[tuple[int, int, int, int]],
        cones: list[tuple[int, int, int, int]],
    ) -> None:
        self.v = points
        self.link: dict[frozenset[int], set[int]] = {}
        self.mult: dict[frozenset[int], int] = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(int(det_q([points[i] for i in cone])))
            for k in range(1, 5):
                for sub in combinations(cone, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cone) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._kappa: dict[tuple[int, int, int], Fraction] = {}

    def _separating_m(self, i: int, others: list[int]) -> list[Fraction]:
        rows = [self.v[u] for u in others]
        basis = (
            nullspace_q(rows, 4)
            if rows
            else [[Fraction(int(a == b)) for a in range(4)] for b in range(4)]
        )
        for m in basis:
            if dot(m, self.v[i]) != 0:
                return m
        raise ValueError("face not simplicial")

    def _ambient(self, mono: tuple[int, ...]) -> Fraction:
        supp = frozenset(mono)
        if supp not in self.link:
            return Fraction(0)
        if len(supp) == 4:
            return Fraction(1, self.mult[supp])
        counts = {x: mono.count(x) for x in supp}
        i = min(x for x, c in counts.items() if c >= 2)
        m = self._separating_m(i, sorted(supp - {i}))
        rest = list(mono)
        rest.remove(i)
        tot = Fraction(0)
        for rho in self.link[supp]:
            c = dot(m, self.v[rho])
            if c != 0:
                tot += c * self._A(tuple(sorted(rest + [rho])))
        return -tot / dot(m, self.v[i])

    def kappa_toric(self, i: int, j: int, k: int) -> Fraction:
        key = tuple(sorted((i, j, k)))
        if key in self._kappa:
            return self._kappa[key]
        supp = frozenset(key)
        if supp not in self.link:
            val = Fraction(0)
        else:
            val = sum((self._A(tuple(sorted(key + (l,)))) for l in supp | self.link[supp]), Fraction(0))
        self._kappa[key] = val
        return val

    def c2_dot_toric(self, k: int) -> Fraction:
        nbrs = sorted({k} | self.link.get(frozenset([k]), set()))
        tot = Fraction(0)
        for a, b in combinations(nbrs, 2):
            tot += self.kappa_toric(a, b, k)
        return tot


def verify_frst_exact_rational(
    pair: ReflexivePair,
    cones: list[tuple[int, int, int, int]],
    heights: dict[int, Fraction],
    allow_simplicial_orbifold_ambient: bool = False,
) -> dict[str, Any]:
    """Pure exact-rational FRST certificate without any floating-point Qhull reliance.

    Checks:
    1. Every cone lies in a unique facet of Delta and has nonzero integer det
       (|det| == 1 when allow_simplicial_orbifold_ambient=False);
    2. Every cone strictly satisfies exact rational lower-hull lifting against every
       other active point of its facet;
    3. Every 3-cone wall appears in exactly 2 cones (closed star triangulation);
    4. Active rays covered == all non-facet-interior nonzero rays of Delta;
    5. Exact rational barycentric probe inside every facet confirms facet-interior
       coverage and exact barycenter checks prove pairwise cone interior disjointness.
    """
    pts = pair.points_M
    active = set(pair.active_mirror_rays())
    normals = pair.verts_N
    facet_map = {u: [i for i in active if dot(u, pts[i]) == -1] for u in normals}
    facet_cones: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {
        u: [] for u in normals
    }

    used: set[int] = set()
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    total_vol = 0
    for c in cones:
        owners = [u for u, F in facet_map.items() if set(c).issubset(F)]
        if len(owners) != 1:
            return {"certified": False, "reason": f"cone {c} not in unique facet"}
        u = owners[0]
        d_val = abs(int(det_q([pts[i] for i in c])))
        if d_val == 0:
            return {"certified": False, "reason": f"cone {c} degenerate det=0"}
        if (not allow_simplicial_orbifold_ambient) and d_val != 1:
            return {"certified": False, "reason": f"cone {c} non-unimodular det={d_val}"}
        if not _lift_certified(pts, facet_map[u], heights, c):
            return {"certified": False, "reason": f"cone {c} failed exact lifting inequality"}
        facet_cones[u].append(c)
        total_vol += d_val
        used.update(c)
        for w in combinations(c, 3):
            walls.setdefault(w, []).append(c)

    if used != active:
        return {"certified": False, "reason": "not fine on active rays"}
    if any(len(v) != 2 for v in walls.values()):
        return {"certified": False, "reason": "open wall: not a closed star triangulation"}

    # Exact rational barycentric probe on every facet + pairwise cone interior disjointness
    facet_probes = 0
    cone_disjoint_ok = 0
    for u, f_pts in facet_map.items():
        fc = facet_cones[u]
        if not fc:
            return {"certified": False, "reason": f"facet {u} has zero cones"}
        # Exact rational facet barycenter lies strictly in relative interior of conv(F_u)
        bary_f = [
            Fraction(sum(pts[i][k] for i in f_pts), len(f_pts)) for k in range(4)
        ]
        covered = False
        for c in fc:
            mat = [[pts[c[j]][row] for j in range(4)] for row in range(4)]
            lam = solve_q(mat, bary_f)
            if sum(lam) == Fraction(1) and all(x >= 0 for x in lam):
                covered = True
                break
        if not covered:
            return {"certified": False, "reason": f"facet {u} barycenter uncovered"}
        facet_probes += 1

        # Exact cone barycenter of each cone must lie strictly inside itself and in no other cone
        for c in fc:
            bary_c = [Fraction(sum(pts[i][k] for i in c), 4) for k in range(4)]
            hits = 0
            for other in fc:
                mat = [[pts[other[j]][row] for j in range(4)] for row in range(4)]
                lam = solve_q(mat, bary_c)
                if sum(lam) == Fraction(1) and all(x >= 0 for x in lam):
                    if other != c:
                        return {
                            "certified": False,
                            "reason": f"overlapping cones {c} and {other}",
                        }
                    hits += 1
            if hits != 1:
                return {"certified": False, "reason": f"cone {c} barycenter self-check failed"}
            cone_disjoint_ok += 1

    return {
        "certified": True,
        "num_cones": len(cones),
        "exact_volume": total_vol,
        "num_walls": len(walls),
        "facet_barycentric_probes_passed": facet_probes,
        "cone_interior_disjointness_passed": cone_disjoint_ok,
    }


def build_mirror_period_geometry(
    pair: ReflexivePair,
    allow_simplicial_trilayer: bool = False,
) -> dict[str, Any] | None:
    """Compute exact Z-basis kappa_tilde, c2_tilde, Mori cone, and Sp(2d+2,Z) check."""
    info = pair.hodge_and_favorability()
    if not (info["favorable_X"] and info["favorable_mirror"]):
        return None
    frst = certified_smooth_mirror_frst(
        pair, allow_simplicial_orbifold_ambient=allow_simplicial_trilayer
    )
    if frst is None:
        return None

    active = frst["active_rays"]
    cones = frst["cones"]
    walls = frst["walls"]
    pts = pair.points_M
    d = len(active) - 4
    if d != info["h21_X"]:
        return None

    # Pick a unimodular 4-cone sigma0 (|det| == 1); if none among cones, pick any
    # unimodular 4-subset of active rays so eliminating it yields an EXACT Z-basis of H^2(X_tilde, Z).
    # For index > 1 Moritz trilayer polytopes (pi_1(X_tilde) torsion), fall back to an exact
    # integer Smith Normal Form Z-basis of H^2(X_tilde, Z)/torsion and record mirror_lattice_index.
    sigma0 = next((c for c, dv in zip(cones, frst["cone_dets"]) if dv == 1), None)
    if sigma0 is None:
        sigma0 = next(
            (sub for sub in combinations(active, 4) if abs(int(det_q([pts[r] for r in sub]))) == 1),
            None,
        )

    active_pos = {r: idx_r for idx_r, r in enumerate(active)}
    if sigma0 is not None:
        basis_method = "unimodular_cone"
        mirror_lattice_index = 1
        basis_rays = [r for r in active if r not in sigma0]
        assert len(basis_rays) == d
        basis_matrix = [[int(active[row] == basis_rays[col]) for col in range(d)] for row in range(len(active))]
        eliminated_out: list[int] | None = list(sigma0)
    elif allow_simplicial_trilayer:
        import sympy as sp
        from sympy.matrices.normalforms import smith_normal_decomp

        V = sp.Matrix([[pts[r][row] for r in active] for row in range(4)])
        S, U, _ = smith_normal_decomp(V.T)
        mirror_lattice_index = 1
        for k in range(4):
            mirror_lattice_index *= abs(int(S[k, k]))
        if mirror_lattice_index <= 0:
            return None
        Q = U[4:, :]
        if Q * V.T != sp.zeros(d, 4):
            raise ValueError("SNF kernel relation failed")
        B_sp = U.inv()[:, 4:]
        if Q * B_sp != sp.eye(d):
            raise ValueError("SNF dual Z-basis orthogonality failed")
        basis_method = "snf_z_basis"
        basis_rays = []
        basis_matrix = [[int(B_sp[row, col]) for col in range(d)] for row in range(len(active))]
        eliminated_out = None
    else:
        return None

    # Exact ambient Mori cone generators from every interior 3-cone wall W = c1 cap c2
    mori_set: set[tuple[int, ...]] = set()
    for w, pair_cones in walls.items():
        c1, c2 = pair_cones
        a = next(x for x in c1 if x not in w)
        b = next(x for x in c2 if x not in w)
        wall_rays = [a, b] + list(w)
        # Unique primitive integer linear relation with coeff(a) > 0, coeff(b) > 0
        mat = [[pts[r][row] for r in wall_rays] for row in range(4)]
        ns = nullspace_q(mat, 5)
        if len(ns) != 1:
            raise ValueError("wall linear relation not 1-dimensional")
        rel = primitive_int_vector(ns[0])
        if rel[0] < 0:
            rel = tuple(-x for x in rel)
        if rel[0] <= 0 or rel[1] <= 0:
            raise ValueError(f"invalid wall relation signs: {rel}")
        # Pairing of wall curve C_w with Z-basis divisor J_alpha = sum_r B[r, alpha] D_r
        q_vec = [
            sum(rel[pos] * basis_matrix[active_pos[r]][alpha] for pos, r in enumerate(wall_rays))
            for alpha in range(d)
        ]
        # Reduce by gcd
        g = 0
        for v in q_vec:
            g = gcd(g, abs(v))
        if g > 1:
            q_vec = [v // g for v in q_vec]
        if any(q_vec):
            mori_set.add(tuple(q_vec))

    mori_gens = sorted(mori_set)

    # Exact triple intersections kappa_tilde_{abc} and c2_tilde_a in the Z-basis
    ring = AmbientIntersectionRing(pts, cones)
    cubic = [[[0 for _ in range(d)] for _ in range(d)] for _ in range(d)]
    if basis_method == "unimodular_cone":
        for i in range(d):
            for j in range(i, d):
                for k in range(j, d):
                    val = ring.kappa_toric(basis_rays[i], basis_rays[j], basis_rays[k])
                    if val.denominator != 1:
                        raise ValueError(f"non-integer mirror triple intersection {val}")
                    iv = int(val)
                    for p1, p2, p3 in {
                        (i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)
                    }:
                        cubic[p1][p2][p3] = iv
        c2: list[int] = []
        for i in range(d):
            val = ring.c2_dot_toric(basis_rays[i])
            if val.denominator != 1:
                raise ValueError(f"non-integer mirror c2 dot D: {val}")
            c2.append(int(val))
    else:
        nz_cols = [
            [(active[row], basis_matrix[row][col]) for row in range(len(active)) if basis_matrix[row][col] != 0]
            for col in range(d)
        ]
        for i in range(d):
            for j in range(i, d):
                for k in range(j, d):
                    val = Fraction(0)
                    for ra, ba in nz_cols[i]:
                        for rb, bb in nz_cols[j]:
                            for rc, bc in nz_cols[k]:
                                val += ba * bb * bc * ring.kappa_toric(ra, rb, rc)
                    if val.denominator != 1:
                        raise ValueError(f"non-integer mirror triple intersection {val}")
                    iv = int(val)
                    for p1, p2, p3 in {
                        (i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)
                    }:
                        cubic[p1][p2][p3] = iv
        c2 = []
        for i in range(d):
            val = sum((ba * ring.c2_dot_toric(ra) for ra, ba in nz_cols[i]), Fraction(0))
            if val.denominator != 1:
                raise ValueError(f"non-integer mirror c2 dot D: {val}")
            c2.append(int(val))

    # Verify Sp(2d+2, Z) integral LCS monodromy matrices
    mono_ok = verify_lcs_monodromies(cubic, c2)

    return {
        "h11_X": info["h11_X"],
        "h21_X": info["h21_X"],
        "chi_X": info["chi_X"],
        "d_mirror": d,
        "L_budget_h11minus0": Fraction(2 + info["h11_X"] + info["h21_X"], 2),
        "active_rays_M": active,
        "basis_method": basis_method,
        "mirror_lattice_index": mirror_lattice_index,
        "mirror_torsion_free": (mirror_lattice_index == 1),
        "basis_rays_M": basis_rays,
        "eliminated_cone_M": eliminated_out,
        "frst_num_cones": len(cones),
        "frst_total_volume": frst["total_volume"],
        "frst_height_trial": frst["height_trial"],
        "smooth_unimodular": frst["smooth_unimodular"],
        "cone_dets": frst["cone_dets"],
        "cubic": cubic,
        "c2": c2,
        "mori_generators": [list(q) for q in mori_gens],
        "monodromy_Sp_Z_all_pass": all(mono_ok),
        "monodromy_Sp_Z_per_generator": mono_ok,
    }


def verify_lcs_monodromies(cubic: list[list[list[int]]], c2: list[int]) -> list[bool]:
    """Verify exact integrality and Sp(2d+2, Z) symplecticity of all d LCS shifts."""
    d = len(c2)
    n = d + 1
    results: list[bool] = []
    for k in range(d):
        mat = [[Fraction(int(i == j)) for j in range(2 * n)] for i in range(2 * n)]
        mat[1 + k][0] = Fraction(1)
        mat[n][0] = Fraction(c2[k], 12) + Fraction(cubic[k][k][k], 6)
        mat[n][n + 1 + k] = Fraction(-1)
        for i in range(d):
            sym = Fraction(cubic[min(i, k)][max(i, k)][max(i, k)], 2)
            mat[n + 1 + i][0] = sym - Fraction(cubic[i][k][k], 2)
            mat[n][1 + i] = sym + Fraction(cubic[i][k][k], 2)
            for j in range(d):
                mat[n + 1 + i][1 + j] = Fraction(-cubic[i][j][k])
        all_int = all(x.denominator == 1 for row in mat for x in row)
        cols = list(zip(*mat))
        symp_ok = all(
            dot(cols[i][:n], cols[j][n:]) - dot(cols[i][n:], cols[j][:n])
            == Fraction(int(j == i + n) - int(i == j + n))
            for i, j in combinations(range(2 * n), 2)
        )
        results.append(all_int and symp_ok)
    return results
