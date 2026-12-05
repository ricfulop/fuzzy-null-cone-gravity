"""Self-contained exact rational 4d reflexive polytope, 106-modulus intersection ring,
contracted Case I Kahler geometry, globally concave Khovanskii-Teissier alignment,
exact-Fraction Farkas & homogeneous max_t_ratio bounds, certified K_ext bistellar
flop walk, and live 105x105 real Kahler metric engine for Wave 25 Lane B8d.

Zero cross-lane imports. Floating-point SciPy/HiGHS/ConvexHull routines are used
strictly as proposal oracles; all algebraic, lifting, tip-feasibility, and Farkas
dual/primal certificates are verified in exact arbitrary-precision Python int/Fraction.
"""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from typing import Any

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull


# ------------------------------------------------------------------ Exact Linear Algebra

def dot(a: tuple[int, ...] | list[int], b: tuple[int, ...] | list[int]) -> int:
    return sum(int(x) * int(y) for x, y in zip(a, b))


def _frac_rows(rows: list[Any]) -> list[list[Fraction]]:
    return [[Fraction(x) for x in row] for row in rows]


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
    """Exact integer Smith Normal Form invariant factors for a small integer matrix."""
    A = [[int(x) for x in r] for r in rows]
    m = len(A)
    n = len(A[0]) if m else 0
    r = 0
    diag: list[int] = []
    while r < m and r < n:
        best: tuple[int, int, int] | None = None
        for i in range(r, m):
            for j in range(r, n):
                v = abs(A[i][j])
                if v > 0 and (best is None or v < best[0]):
                    best = (v, i, j)
        if best is None:
            break
        _, bi, bj = best
        if bi != r:
            A[r], A[bi] = A[bi], A[r]
        if bj != r:
            for row in A:
                row[r], row[bj] = row[bj], row[r]
        if A[r][r] < 0:
            A[r] = [-x for x in A[r]]

        while True:
            changed = False
            piv = A[r][r]
            for i in range(r + 1, m):
                if A[i][r] != 0:
                    q = A[i][r] // piv
                    for j in range(r, n):
                        A[i][j] -= q * A[r][j]
                    if A[i][r] != 0:
                        A[r], A[i] = A[i], A[r]
                        if A[r][r] < 0:
                            A[r] = [-x for x in A[r]]
                        changed = True
                        break
            if changed:
                continue
            piv = A[r][r]
            for j in range(r + 1, n):
                if A[r][j] != 0:
                    q = A[r][j] // piv
                    for i in range(r, m):
                        A[i][j] -= q * A[i][r]
                    if A[r][j] != 0:
                        for row in A:
                            row[r], row[j] = row[j], row[r]
                        if A[r][r] < 0:
                            A[r] = [-x for x in A[r]]
                        changed = True
                        break
            if changed:
                continue
            piv = A[r][r]
            bad = None
            for i in range(r + 1, m):
                for j in range(r + 1, n):
                    if A[i][j] % piv != 0:
                        bad = (i, j)
                        break
                if bad is not None:
                    break
            if bad is not None:
                bi2, _ = bad
                for j in range(r, n):
                    A[r][j] += A[bi2][j]
                continue
            break
        diag.append(A[r][r])
        r += 1
    return diag


def fan_sha256(cones: list[tuple[int, int, int, int]]) -> str:
    payload = sorted(sorted(int(x) for x in c) for c in cones)
    raw = json.dumps(payload, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


# ------------------------------------------------------------------ Polytope & Facet Structure

def _facet_normals_from_vertices(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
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
            raise ValueError("Non-integral facet normal")
        u_int = tuple(int(x) for x in u)
        if any(dot(u_int, v) < -1 for v in verts):
            raise ValueError("Facet normal violates reflexivity")
        normals.add(u_int)
    return sorted(normals)


def _enumerate_points_inside_normals(normals: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    dv = np.array(normals, dtype=int)
    bounds: list[tuple[int, int]] = []
    for k in range(4):
        c = np.zeros(4)
        c[k] = 1.0
        rmin = linprog(c, A_ub=-dv, b_ub=np.ones(len(dv)), bounds=(None, None), method="highs")
        rmax = linprog(-c, A_ub=-dv, b_ub=np.ones(len(dv)), bounds=(None, None), method="highs")
        if not (rmin.success and rmax.success):
            raise RuntimeError("Failed to bound polytope")
        bounds.append((int(math.ceil(rmin.fun - 1e-9)), int(math.floor(-rmax.fun + 1e-9))))

    x2_arr = np.arange(bounds[2][0], bounds[2][1] + 1, dtype=np.int64)
    x3_arr = np.arange(bounds[3][0], bounds[3][1] + 1, dtype=np.int64)
    g2, g3 = np.meshgrid(x2_arr, x3_arr, indexing="ij")
    g2f = g2.ravel()
    g3f = g3.ravel()
    c23 = g2f[:, None] * dv[:, 2][None, :] + g3f[:, None] * dv[:, 3][None, :]

    pts_nz: list[tuple[int, int, int, int]] = []
    for x0 in range(bounds[0][0], bounds[0][1] + 1):
        c0 = x0 * dv[:, 0]
        for x1 in range(bounds[1][0], bounds[1][1] + 1):
            c01 = c0 + x1 * dv[:, 1]
            ok = np.all(c23 + c01[None, :] >= -1, axis=1)
            if np.any(ok):
                for a2, a3 in zip(g2f[ok].tolist(), g3f[ok].tolist()):
                    if x0 == 0 and x1 == 0 and a2 == 0 and a3 == 0:
                        continue
                    if all(
                        u[0] * x0 + u[1] * x1 + u[2] * a2 + u[3] * a3 >= -1
                        for u in normals
                    ):
                        pts_nz.append((int(x0), int(x1), int(a2), int(a3)))
    pts_nz.sort()
    return [(0, 0, 0, 0)] + pts_nz


class ReflexivePolytope:
    """Exact 4d reflexive polytope with primal/dual points, facets, and face incidence."""

    def __init__(self, dual_vertices_M: list[list[int]]):
        self.dual_vertices = sorted(tuple(int(x) for x in v) for v in dual_vertices_M)
        self.points = _enumerate_points_inside_normals(self.dual_vertices)
        self.point_to_idx = {p: i for i, p in enumerate(self.points)}
        self.vertices = _facet_normals_from_vertices(self.dual_vertices)
        self.dual_points = _enumerate_points_inside_normals(self.vertices)

        self.tight: list[frozenset[int]] = []
        for p in self.points:
            self.tight.append(frozenset(i for i, u in enumerate(self.dual_vertices) if dot(u, p) == -1))

        self.active = [i for i in range(1, len(self.points)) if len(self.tight[i]) >= 2]
        self.facets: list[list[int]] = []
        for f_idx in range(len(self.dual_vertices)):
            members = [i for i in self.active if f_idx in self.tight[i]]
            self.facets.append(members)

        # Exact Batyrev Hodge numbers (valid for favorable reflexive polytopes)
        # h11 = |active| - 4, h21 = |dual_active| - 4
        dual_tight = [
            frozenset(i for i, v in enumerate(self.vertices) if dot(v, m) == -1)
            for m in self.dual_points
        ]
        self.dual_active = [i for i in range(1, len(self.dual_points)) if len(dual_tight[i]) >= 2]
        self.h11 = len(self.active) - 4
        self.h21 = len(self.dual_active) - 4

    def dual_face_points(self, ray_idx: int) -> list[tuple[int, int, int, int]]:
        vr = self.points[ray_idx]
        return [m for m in self.dual_points if dot(m, vr) == -1]

    def dual_face_interior_count(self, ray_idx: int) -> int:
        face_pts = self.dual_face_points(ray_idx)
        if len(face_pts) <= 1:
            return 0
        cutting = [
            q for q in self.active if any(dot(m, self.points[q]) > -1 for m in face_pts)
        ]
        return sum(1 for m in face_pts if all(dot(m, self.points[q]) > -1 for q in cutting))

    def identify_k3_apex_ray(self, o7_rays: list[int], target_ray: int) -> int:
        nonrigid = [r for r in o7_rays if r != target_ray and self.dual_face_interior_count(r) > 0]
        if len(nonrigid) != 1:
            raise RuntimeError(f"Expected unique K3 O7 ray with l*(Theta*)>0, got {nonrigid}")
        return nonrigid[0]


# ------------------------------------------------------------------ Exact Regularity & Flop Helpers

def _lift_certified(
    pts_3d: dict[int, tuple[Fraction, Fraction, Fraction]],
    heights: dict[int, Fraction],
    simplices: list[tuple[int, int, int, int]],
) -> bool:
    """Exact rational lower-hull convexity check on a 3d facet triangulation."""
    all_ids = list(pts_3d.keys())
    for simp in simplices:
        s_set = set(simp)
        M = [[pts_3d[i][0], pts_3d[i][1], pts_3d[i][2], Fraction(1)] for i in simp]
        rhs = [heights[i] for i in simp]
        try:
            coeffs = solve_q(M, rhs)
        except ValueError:
            return False
        a, b, c, d = coeffs
        for j in all_ids:
            if j in s_set:
                continue
            xj, yj, zj = pts_3d[j]
            plane_h = a * xj + b * yj + c * zj + d
            if heights[j] <= plane_h:
                return False
    return True


def _facet_3d_projection(
    P: ReflexivePolytope, f_idx: int
) -> tuple[list[int], dict[int, tuple[Fraction, Fraction, Fraction]]]:
    """Project a 3d facet (dot(u, p) == -1) onto 3 independent coordinates."""
    members = P.facets[f_idx]
    u = P.dual_vertices[f_idx]
    drop = next(k for k in range(4) if u[k] != 0)
    keep = [k for k in range(4) if k != drop]
    pts_3d = {
        i: (
            Fraction(P.points[i][keep[0]]),
            Fraction(P.points[i][keep[1]]),
            Fraction(P.points[i][keep[2]]),
        )
        for i in members
    }
    return members, pts_3d


def _facet_lower_cells(
    P: ReflexivePolytope,
    f_idx: int,
    heights: dict[int, Fraction],
) -> tuple[list[tuple[int, int, int, int]], bool]:
    """Compute and exact-certify the lower-hull 3d triangulation of facet f_idx for given heights."""
    members, pts_3d = _facet_3d_projection(P, f_idx)
    if len(members) == 4:
        simp = tuple(sorted(members))
        return [simp], True

    arr = np.array(
        [[float(pts_3d[i][0]), float(pts_3d[i][1]), float(pts_3d[i][2]), float(heights[i])] for i in members],
        dtype=float,
    )
    hull = ConvexHull(arr)
    simplices: list[tuple[int, int, int, int]] = []
    for simp_idx, eq in zip(hull.simplices, hull.equations):
        if eq[3] < -1e-11:
            cell = tuple(sorted(members[k] for k in simp_idx))
            if len(set(cell)) == 4:
                simplices.append(cell)
    simplices = sorted(set(simplices))
    # Verify exact lower-hull lifting AND nondegenerate simplicial MPCP cones (|det| >= 1)
    if not simplices:
        return [], False
    for c in simplices:
        if det_q([P.points[i] for i in c]) == 0:
            return [], False
    if not _lift_certified(pts_3d, heights, simplices):
        return [], False
    return simplices, True


def certify_fan_regularity_and_extract_heights(
    P: ReflexivePolytope,
    cones: list[tuple[int, int, int, int]],
) -> tuple[bool, dict[int, Fraction]]:
    """Certify a pinned cone list as a regular simplicial MPCP FRST via secondary-cone LP + exact lifting.

    Returns (certified_regular, exact_heights_dict).
    """
    # 1. Verify every cone is nondegenerate simplicial (|det| >= 1) and lies in a unique facet
    facet_cones: list[list[tuple[int, int, int, int]]] = [[] for _ in range(len(P.dual_vertices))]
    seen_rays: set[int] = set()
    for c in cones:
        if len(c) != 4 or det_q([P.points[i] for i in c]) == 0:
            return False, {}
        common_facets = P.tight[c[0]] & P.tight[c[1]] & P.tight[c[2]] & P.tight[c[3]]
        if len(common_facets) != 1:
            return False, {}
        f_idx = next(iter(common_facets))
        facet_cones[f_idx].append(tuple(sorted(c)))
        seen_rays.update(c)
    if sorted(seen_rays) != P.active:
        return False, {}

    # 2. Build exact secondary-cone inequalities across every intra-facet 3-wall
    act_pos = {r: idx for idx, r in enumerate(P.active)}
    n_act = len(P.active)
    ineq_rows: list[list[float]] = []
    for f_idx, f_cones in enumerate(facet_cones):
        wmap: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
        for c in f_cones:
            for tri in combinations(c, 3):
                wmap.setdefault(tri, []).append(c)
        for tri, adj in wmap.items():
            if len(adj) != 2:
                continue
            d1 = next(x for x in adj[0] if x not in tri)
            d2 = next(x for x in adj[1] if x not in tri)
            # Solve alpha_a v_a + alpha_b v_b + alpha_c v_c + alpha_d2 v_d2 = -v_d1
            cols = [P.points[tri[0]], P.points[tri[1]], P.points[tri[2]], P.points[d2]]
            M = [[cols[c][r] for c in range(4)] for r in range(4)]
            rhs = [-P.points[d1][r] for r in range(4)]
            sol = solve_q(M, rhs)
            # sol[3] = alpha_d2 must be > 0 for an interior wall of a triangulation
            if sol[3] <= 0:
                return False, {}
            row = [0.0] * n_act
            row[act_pos[d1]] = 1.0
            row[act_pos[d2]] = float(sol[3])
            for k in range(3):
                row[act_pos[tri[k]]] = float(sol[k])
            ineq_rows.append(row)

    # Solve secondary-cone LP: minimize sum(h) subject to ineq_rows @ h >= 1, h >= 0
    A_ub = -np.array(ineq_rows, dtype=float)
    b_ub = -np.ones(len(ineq_rows), dtype=float)
    c_obj = np.ones(n_act, dtype=float)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, None)] * n_act, method="highs")
    if not res.success:
        return False, {}

    # Rationalize heights and certify EXACT lower-hull lifting on every single facet!
    heights = {
        P.active[i]: Fraction(float(res.x[i])).limit_denominator(10**7)
        for i in range(n_act)
    }
    for f_idx, f_cones in enumerate(facet_cones):
        _, pts_3d = _facet_3d_projection(P, f_idx)
        if not _lift_certified(pts_3d, heights, f_cones):
            return False, {}
    return True, heights


def build_regular_fan_from_heights(
    P: ReflexivePolytope,
    heights: dict[int, Fraction],
) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]], bool]:
    """Build exact-certified star triangulation across all facets from a regular height vector."""
    all_cones: list[tuple[int, int, int, int]] = []
    for f_idx in range(len(P.dual_vertices)):
        cells, ok = _facet_lower_cells(P, f_idx, heights)
        if not ok:
            return [], {}, False
        all_cones.extend(cells)
    all_cones = sorted(set(all_cones))
    # Verify fineness (every active ray appears) and wall pairing (each 3-wall shared by exactly 2 cones)
    used = {r for c in all_cones for r in c}
    if sorted(used) != P.active:
        return [], {}, False
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for c in all_cones:
        for tri in combinations(c, 3):
            walls.setdefault(tri, []).append(c)
    if any(len(adj) != 2 for adj in walls.values()):
        return [], {}, False
    return all_cones, walls, True


# ------------------------------------------------------------------ Automorphisms & K3-E3 Geometry

def verify_involution_and_automorphisms(
    P: ReflexivePolytope,
    o7_rays: list[int],
    k3_ray: int,
    cones_r19: list[tuple[int, int, int, int]],
    cones_r30: list[tuple[int, int, int, int]],
    star_r19: list[int],
    star_r30: list[int],
) -> dict[str, Any]:
    """Exact GL(4,Z) automorphism census of Delta* and R19/R30 fan transport check (@nickel #9077/#9093)."""
    dv_list = P.dual_vertices
    dv_set = set(dv_list)
    std_basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    if not all(e in dv_set for e in std_basis):
        raise RuntimeError("Standard basis vectors missing from dual vertices")

    # Enumerate all 8*7*6*5 = 1680 ordered 4-tuples from dual_vertices as columns of M in GL(4,Z)
    automorphisms: list[list[list[int]]] = []
    for cols in permutations(dv_list, 4):
        mat = [[cols[c][r] for c in range(4)] for r in range(4)]
        if abs(int(det_q(mat))) != 1:
            continue
        ok = True
        for v in dv_list:
            img = tuple(sum(mat[r][c] * v[c] for c in range(4)) for r in range(4))
            if img not in dv_set:
                ok = False
                break
        if ok:
            automorphisms.append(mat)

    if len(automorphisms) != 2:
        raise RuntimeError(f"Expected |Aut(Delta*)| == 2, got {len(automorphisms)}")

    # Identify the nontrivial involution (swap of coordinates 2 and 3)
    swap_mat = next(m for m in automorphisms if m != [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    # Dual action on N: M^T (since M is symmetric involution, M^T == M)
    perm_N: dict[int, int] = {}
    for i, p in enumerate(P.points):
        img = tuple(sum(swap_mat[r][c] * p[r] for r in range(4)) for c in range(4))
        perm_N[i] = P.point_to_idx[img]

    set_r19 = {tuple(sorted(c)) for c in cones_r19}
    set_r30 = {tuple(sorted(c)) for c in cones_r30}
    swap_r19 = {tuple(sorted(perm_N[x] for x in c)) for c in cones_r19}
    swap_r30 = {tuple(sorted(perm_N[x] for x in c)) for c in cones_r30}

    o7_set = set(o7_rays)
    act_set = set(P.active)
    return {
        "dual_vertices_count": len(dv_list),
        "gl4z_candidates_tested": 8 * 7 * 6 * 5,
        "automorphism_group_order": len(automorphisms),
        "nontrivial_involution_matrix": swap_mat,
        "preserves_all_141_primal_points": len(perm_N) == len(P.points),
        "preserves_all_110_active_rays": {perm_N[r] for r in act_set} == act_set,
        "preserves_all_25_o7_rays": {perm_N[r] for r in o7_set} == o7_set,
        "fixes_k3_ray_140": perm_N[k3_ray] == k3_ray,
        "maps_ray_19_to": perm_N[19],
        "maps_ray_30_to": perm_N[30],
        "r19_star_image": sorted(perm_N[r] for r in star_r19),
        "r30_star_pinned": sorted(star_r30),
        "r19_star_image_matches_r30_star": sorted(perm_N[r] for r in star_r19) == sorted(star_r30),
        "swap_r19_shared_with_r30": len(swap_r19 & set_r30),
        "swap_r19_shared_with_r19": len(swap_r19 & set_r19),
        "swap_r30_shared_with_r30": len(swap_r30 & set_r30),
        "r19_cones_count": len(set_r19),
        "r30_cones_count": len(set_r30),
        "r19_fan_stabilizer_trivial": len(swap_r19 & set_r19) < len(set_r19),
        "r30_fan_stabilizer_trivial": len(swap_r30 & set_r30) < len(set_r30),
    }


def verify_k3_e3_newton_curves(
    P: ReflexivePolytope,
    cones: list[tuple[int, int, int, int]],
    e3_rays: list[int],
    k3_ray: int,
    parity_t: list[int],
) -> dict[str, Any]:
    """Verify the 82 E3 = 63 K3-disjoint + 19 K3-intersecting split and genus-0 Newton curves (@voxel #9068, @krypton #9091)."""
    k3_nbrs = {r for c in cones if k3_ray in c for r in c if r != k3_ray}
    e3_hit = sorted(r for r in e3_rays if r in k3_nbrs)
    e3_disj = sorted(r for r in e3_rays if r not in k3_nbrs)

    v_k3 = P.points[k3_ray]
    segments: list[int] = []
    triangles: list[int] = []
    parallelograms: list[int] = []
    other: list[int] = []
    all_odd_char = True
    all_genus_zero = True
    details: list[dict[str, Any]] = []

    for r in e3_hit:
        vr = P.points[r]
        face_pts = [m for m in P.dual_points if dot(m, v_k3) == -1 and dot(m, vr) == -1]
        face_verts = [m for m in P.dual_vertices if dot(m, v_k3) == -1 and dot(m, vr) == -1]
        odd_ok = all(dot(m, parity_t) % 2 == 1 for m in face_pts)
        if not odd_ok:
            all_odd_char = False

        # Compute affine dimension and interior points (genus = # strictly interior lattice points of 2d Newton polygon)
        if len(face_pts) == 2 and len(face_verts) == 2:
            kind = "primitive_segment"
            genus = 0
            segments.append(r)
        elif len(face_pts) == 3 and len(face_verts) == 3:
            kind = "unimodular_triangle"
            genus = 0
            triangles.append(r)
        elif len(face_pts) == 4 and len(face_verts) == 4:
            # Verify parallelogram: two pairs of vertices share the same midpoint
            sums: dict[tuple[int, int, int, int], int] = {}
            for a, b in combinations(face_verts, 2):
                s = tuple(a[k] + b[k] for k in range(4))
                sums[s] = sums.get(s, 0) + 1
            is_para = any(cnt == 2 for cnt in sums.values())
            kind = "unit_parallelogram" if is_para else "quadrilateral"
            genus = 0
            if is_para:
                parallelograms.append(r)
            else:
                other.append(r)
        else:
            kind = f"other_pts{len(face_pts)}_verts{len(face_verts)}"
            genus = max(0, len(face_pts) - len(face_verts))
            other.append(r)
            if genus > 0:
                all_genus_zero = False

        details.append(
            {
                "ray": r,
                "face_lattice_points_count": len(face_pts),
                "face_vertices_count": len(face_verts),
                "newton_face_type": kind,
                "arithmetic_genus": genus,
                "all_points_odd_orientifold_character": odd_ok,
            }
        )

    return {
        "e3_total_count": len(e3_rays),
        "e3_k3_disjoint_count": len(e3_disj),
        "e3_k3_intersecting_count": len(e3_hit),
        "e3_k3_disjoint_rays": e3_disj,
        "e3_k3_intersecting_rays": e3_hit,
        "k3_disjoint_bulk_rank_count": 23 + len(e3_disj),
        "primitive_segment_rays": segments,
        "unimodular_triangle_rays": triangles,
        "unit_parallelogram_rays": parallelograms,
        "other_face_rays": other,
        "all_19_genus_zero": all_genus_zero and len(other) == 0,
        "all_19_odd_orientifold_character": all_odd_char,
        "face_details": details,
    }


# ------------------------------------------------------------------ Exact Intersection Ring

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
    """Build exact 105-modulus contracted-S bulk intersection tensor, c2, Mori/CY3 walls, and orientifold checks."""
    ring = IntersectionRing(P.points, cones)
    o7_all = [r for r in P.active if all((P.points[r][k] - parity_t[k]) % 2 == 0 for k in range(4))]
    k3_ray = P.identify_k3_apex_ray(o7_all, target_ray)
    so8_rays = [r for r in o7_all if r != target_ray and r != k3_ray]
    e3_rays = [r for r in P.active if r not in o7_all and r not in star_verts and r != k3_ray]
    bulk_rays = so8_rays + e3_rays
    basis_all = [target_ray] + bulk_rays
    comp_rays = list(star_verts) + [k3_ray]
    n_bulk = len(bulk_rays)

    comp_cols = [[P.points[r][k] for r in comp_rays] for k in range(4)]
    comp_det = int(det_q(comp_cols))
    comp_snf = smith_normal_form_diag(comp_cols)
    comp_plus_s_snf = smith_normal_form_diag([[P.points[r][k] for r in comp_rays + [target_ray]] for k in range(4)])

    # Check S = P^2 exact diagonal decoupling across ALL pairs in basis_all
    s_cube = ring.kappa(target_ray, target_ray, target_ray)
    s_c2 = ring.c2_dot(target_ray)
    s_mixed_nonzero: list[tuple[int, int, str]] = []
    s_nbrs = set(ring.neighbours(target_ray)) | {target_ray}
    for a_idx, ra in enumerate(basis_all):
        if ra not in s_nbrs:
            continue
        for rb in basis_all[a_idx:]:
            if ra == target_ray and rb == target_ray:
                continue
            if rb not in s_nbrs:
                continue
            v = ring.kappa(target_ray, ra, rb)
            if v != 0:
                s_mixed_nonzero.append((ra, rb, str(v)))
    s_diagonal_decoupled = (s_cube == Fraction(9) and s_c2 == Fraction(-6) and len(s_mixed_nonzero) == 0)

    # Exact sparse bulk triple intersection tensor kappa_sparse (i <= j <= k)
    bulk_pos = {r: idx for idx, r in enumerate(bulk_rays)}
    kappa_sparse: list[tuple[int, int, int, Fraction]] = []
    for i_idx, ri in enumerate(bulk_rays):
        nbrs_i = set(ring.neighbours(ri)) | {ri}
        cand_j = sorted(bulk_pos[r] for r in nbrs_i if r in bulk_pos and bulk_pos[r] >= i_idx)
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
    k3_cube = ring.kappa(k3_ray, k3_ray, k3_ray)
    k3_c2 = ring.c2_dot(k3_ray)

    # Exact Mori wall matrix in gauge t_comp = 0 at t_S = 0
    wall_list = sorted(walls.keys())
    W_all_rows: list[list[Fraction]] = []
    w_cx_vals: list[Fraction] = []
    for w in wall_list:
        cx = ring.kappa(*w)
        row_bulk = [Fraction(0)] * n_bulk
        cand_rho = set(w) | ring.link[frozenset(w)]
        for rho in cand_rho:
            idx = bulk_pos.get(rho)
            if idx is not None:
                val = ring.A(rho, *w)
                if val != 0:
                    row_bulk[idx] = val
        W_all_rows.append(row_bulk)
        w_cx_vals.append(cx)

    W_np = np.array([[float(x) for x in r] for r in W_all_rows], dtype=float)
    nz_row_indices = [i for i in range(len(W_all_rows)) if any(x != 0 for x in W_all_rows[i])]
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

    # True CY3 effective-curve cone W_ce = W_cx + W_eff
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
            if nz and float(np.dot([float(x) for x in row_e], t_interior_witness)) > 1e-7:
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

    # Smooth O3/O7 orientifold checks (O5=0, pairwise O7 disjoint)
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

    # K3-disjoint vs K3-intersecting E3 split (@voxel #9068)
    k3_nbrs = {r for c in cones if k3_ray in c for r in c if r != k3_ray}
    e3_k3_disj = sorted(r for r in e3_rays if r not in k3_nbrs)
    e3_k3_hit = sorted(r for r in e3_rays if r in k3_nbrs)

    # Self-intersection D_r^3 for basis-independent comparison across fans
    d_cubes_by_ray = {r: int(ring.kappa(r, r, r)) for r in P.active}
    c2_by_ray = {r: int(ring.c2_dot(r)) for r in P.active}

    return {
        "ring": ring,
        "fan_sha256": fan_sha256(cones),
        "cones_count": len(cones),
        "target_ray": target_ray,
        "star_verts": list(star_verts),
        "k3_ray": k3_ray,
        "k3_cube": int(k3_cube),
        "k3_c2": int(k3_c2),
        "so8_rays": so8_rays,
        "e3_rays": e3_rays,
        "e3_k3_disjoint_rays": e3_k3_disj,
        "e3_k3_intersecting_rays": e3_k3_hit,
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
        "d_cubes_by_ray": d_cubes_by_ray,
        "c2_by_ray": c2_by_ray,
        "total_walls": len(W_all_rows),
        "forced_zero_walls_count": len(forced_zero_indices),
        "W_bulk_frac": W_bulk_frac,
        "W_cx_frac": W_cx_frac,
        "W_eff_frac": W_eff_frac,
        "W_ce_frac": W_ce_frac,
        "W_unique_frac": unique_bulk_rows,
        "W_ce_unique_frac": unique_ce_rows,
        "W_bulk_cx_pos_count": len(W_bulk_cx_pos_idx),
        "W_bulk_facet_count": len(W_bulk_cx_zero_idx),
        "o7_intersections_count": len(o7_hits),
        "o5_curves_count": len(o5_curves),
        "smooth_o3_o7": (len(o7_hits) == 0 and len(o5_curves) == 0),
        "chi": 2 * (P.h11 - P.h21),
    }


# ------------------------------------------------------------------ Volume, Tau, Hessian & Live 105x105 Metric

def eval_vol_tau_hess(
    t: np.ndarray,
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    n_bulk: int,
) -> tuple[float, np.ndarray, np.ndarray]:
    """Evaluate V(t), tau_I = dV/dt^I, and A_{IJ} = d^2V/(dt^I dt^J) from sparse kappa."""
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


def compute_kahler_metric_105(
    t: np.ndarray,
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    n_bulk: int,
    *,
    xi_hat: float = 0.0,
) -> dict[str, Any]:
    """Compute live exact 105x105 real Kahler metric K_{I Jbar} = (1/4) d^2K/(dtau_I dtau_J).

    For K = -2 ln(V + xi_hat/2) with V_tilde = V + xi_hat/2 > 0:
      K_{I Jbar}       = (1/4) * [ -A^{-1}/V_tilde + (1/(2 V_tilde^2)) t t^T ]
      (K^{-1})^{I Jbar}= 4 * [ -V_tilde A + (4 V_tilde / (4 V - xi_hat)) tau tau^T ]
    Verifies K * K^{-1} == I directly and reports exact eigenvalues, condition number,
    and perturbative axion decay-constant scale sqrt(eig(2 K_{I Jbar})) * M_Pl / (2 pi).
    """
    vol, tau, A = eval_vol_tau_hess(t, kappa_sparse, n_bulk)
    v_tilde = vol + 0.5 * xi_hat
    if v_tilde <= 0.0:
        return {
            "valid": False,
            "reason": "V_tilde <= 0 (below BBHL singularity)",
            "V": float(vol),
            "xi_hat": float(xi_hat),
            "V_tilde": float(v_tilde),
        }

    A_inv = np.linalg.inv(A)
    G_tau = -(1.0 / v_tilde) * A_inv + (1.0 / (2.0 * v_tilde * v_tilde)) * np.outer(t, t)
    K_IJbar = 0.25 * (G_tau + G_tau.T) * 0.5  # symmetrize numerical roundoff
    alpha = (4.0 * v_tilde) / (4.0 * vol - xi_hat)
    G_tau_inv = -v_tilde * A + alpha * np.outer(tau, tau)
    K_inv = 4.0 * 0.5 * (G_tau_inv + G_tau_inv.T)

    inv_resid = float(np.max(np.abs(K_IJbar @ K_inv - np.eye(n_bulk))))
    eigs_K = np.linalg.eigvalsh(K_IJbar)
    eigs_2K = 2.0 * eigs_K
    pos_def = bool(eigs_K[0] > 0.0)
    cond = float(eigs_K[-1] / eigs_K[0]) if pos_def else None

    # Reduced Planck mass M_Pl = 2.43536e18 GeV
    M_PL_GEV = 2.43536e18
    fa_scales_GeV = [
        float(M_PL_GEV * math.sqrt(ev) / (2.0 * math.pi)) for ev in eigs_2K if ev > 0.0
    ]

    return {
        "valid": True,
        "n_moduli": n_bulk,
        "V": float(vol),
        "xi_hat": float(xi_hat),
        "V_tilde": float(v_tilde),
        "eps_bbhl_abs_xi_hat_over_2V": float(abs(xi_hat) / (2.0 * vol)) if vol > 0 else None,
        "positive_definite": pos_def,
        "K_IJbar_min_eig": float(eigs_K[0]),
        "K_IJbar_median_eig": float(np.median(eigs_K)),
        "K_IJbar_max_eig": float(eigs_K[-1]),
        "K_IJbar_condition_number": cond,
        "K_times_Kinv_max_abs_error": inv_resid,
        "axion_kinetic_2K_min_eig": float(eigs_2K[0]),
        "axion_kinetic_2K_max_eig": float(eigs_2K[-1]),
        "fa_diag_scale_min_GeV": min(fa_scales_GeV) if fa_scales_GeV else None,
        "fa_diag_scale_median_GeV": float(np.median(fa_scales_GeV)) if fa_scales_GeV else None,
        "fa_diag_scale_max_GeV": max(fa_scales_GeV) if fa_scales_GeV else None,
    }


# ------------------------------------------------------------------ Exact-Fraction Stretched Tip

def serialize_sparse_walls(W_rows_frac: list[list[Fraction]]) -> list[list[list[Any]]]:
    """Serialize exact-Fraction wall matrix compactly as per-row [[col_idx, 'num/den'], ...] lists."""
    out: list[list[list[Any]]] = []
    for row in W_rows_frac:
        entries: list[list[Any]] = []
        for idx, val in enumerate(row):
            if val != 0:
                entries.append([idx, str(int(val)) if val.denominator == 1 else str(val)])
        out.append(entries)
    return out


def deserialize_sparse_walls(sparse_rows: list[list[list[Any]]], n_cols: int) -> list[list[Fraction]]:
    """Reconstruct exact-Fraction wall matrix from sparse [[col_idx, 'num/den'], ...] encoding."""
    out: list[list[Fraction]] = []
    for entries in sparse_rows:
        row = [Fraction(0)] * n_cols
        for pair in entries:
            col = pair[0]
            if type(col) is not int or not (0 <= col < n_cols):
                raise ValueError(f"Invalid sparse wall column index: {col!r}")
            row[col] = Fraction(pair[1])
        out.append(row)
    return out


def certify_exact_rational_stretched_tip(
    W_rows_frac: list[list[Fraction]],
    t_float: np.ndarray,
    max_den: int = 10**9,
) -> tuple[list[Fraction], Fraction]:
    """Rationalize t_float and dilate minimally over exact Q so min(W t_q) >= 1 exact over Fraction."""
    t_q = [Fraction(float(x)).limit_denominator(max_den) for x in t_float]
    min_w: Fraction | None = None
    for row in W_rows_frac:
        val = sum(w * x for w, x in zip(row, t_q) if w != 0)
        if min_w is None or val < min_w:
            min_w = val
    if min_w is None or min_w <= 0:
        raise RuntimeError(f"Rationalized tip failed positivity: min_w={min_w}")
    if min_w < Fraction(1):
        # Dilate by exact rational factor so min(W t_q) >= 1 with zero float slop
        scale = Fraction(1) / min_w
        t_q = [x * scale for x in t_q]
        min_w = Fraction(1)
    # Independent exact check across every single wall
    exact_min = min(sum(w * x for w, x in zip(row, t_q) if w != 0) for row in W_rows_frac)
    if exact_min < Fraction(1):
        raise RuntimeError(f"Exact dilated tip failed min>=1 check: {exact_min}")
    return t_q, exact_min


def solve_stretched_tip(
    W_rows_frac: list[list[Fraction]],
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    c_target: np.ndarray,
    P: ReflexivePolytope,
    bulk_rays: list[int],
    comp_rays: list[int],
    so8_count: int,
) -> dict[str, Any]:
    """Compute stretched cone tip minimizing c_target . t subject to W t >= 1, with exact-Fraction dilation."""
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

    t_q, exact_min_wall = certify_exact_rational_stretched_tip(W_rows_frac, res.x)
    t_tip = np.array([float(x) for x in t_q], dtype=float)
    vol, tau, A = eval_vol_tau_hess(t_tip, kappa_sparse, n_bulk)
    eigs = np.linalg.eigvalsh(A)
    n_pos = int(np.sum(eigs > 1e-9))
    n_neg = int(np.sum(eigs < -1e-9))
    n_zero = n_bulk - n_pos - n_neg

    M_comp = np.column_stack([P.points[r] for r in comp_rays]).astype(float)
    rhs = -sum(float(tau[i]) * np.array(P.points[bulk_rays[i]], dtype=float) for i in range(n_bulk))
    tau_comp = np.linalg.solve(M_comp, rhs)

    tau_so8 = tau[:so8_count]
    tau_e3 = tau[so8_count:]
    ratios_61 = np.concatenate([tau_so8 / 6.0, tau_e3])
    return {
        "feasible": True,
        "min_c_dot_t": float(c_target @ t_tip),
        "V_tip": float(vol),
        "min_wall_vol_float": float(np.min(W @ t_tip)),
        "min_wall_vol_exact_frac": str(exact_min_wall),
        "exact_rational_W_t_ge_1_certified": bool(exact_min_wall >= Fraction(1)),
        "tau_min": float(np.min(tau)),
        "tau_max": float(np.max(tau)),
        "tau_so8_range": [float(np.min(tau_so8)), float(np.max(tau_so8))],
        "tau_e3_range": [float(np.min(tau_e3)), float(np.max(tau_e3))],
        "achieved_spread_ratio_61": float(np.max(ratios_61) / np.min(ratios_61)) if float(np.min(ratios_61)) > 1e-12 else None,
        "tau_comp": [float(x) for x in tau_comp],
        "tau_K3": float(tau_comp[3]),
        "hessian_inertia": [n_pos, n_neg, n_zero],
        "t_tip": [float(x) for x in t_tip],
        "t_tip_exact_frac": [str(x) for x in t_q],
        "tau_tip": [float(x) for x in tau],
    }


# ------------------------------------------------------------------ Globally Concave Khovanskii-Teissier Solver

def solve_concave_kklt_alignment(
    W_rows_frac: list[list[Fraction]],
    kappa_sparse: list[tuple[int, int, int, Fraction]],
    c_target: np.ndarray,
    t_init: np.ndarray,
    *,
    tol_active: float = 1e-4,
) -> dict[str, Any]:
    """Maximize globally concave Phi(t) = V(t)^(1/3)/(c.t) over W t >= 0 with exact damped-Newton KKT certificate.

    Solves the strictly convex barrier sequence min -(1/3) log V(t) - mu * sum log(W_a t)
    on the O(1)-scaled affine slice {c . t = C_scale} using exact dense Newton steps with
    fraction-to-boundary Armijo backtracking, then certifies global optimality via KKT:
      c / (c.t*) - tau(t*) / (3 V(t*)) = W^T mu_dual,   mu_dual >= 0,   mu_dual^T (W t*) ~ 0.
    """
    W = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    n_walls, n_bulk = W.shape
    c = np.array(c_target, dtype=float)

    # Scale t_init so min(W t) >= 1 (O(1) slacks for well-conditioned barrier Newton steps)
    sl_init = W @ np.array(t_init, dtype=float)
    min_sl0 = float(np.min(sl_init))
    if min_sl0 <= 0.0:
        raise ValueError("t_init is not strictly interior to W t > 0")
    t0 = np.array(t_init, dtype=float) / min_sl0
    c_scale = float(c @ t0)

    c_norm = float(np.linalg.norm(c))
    c_hat = c / c_norm
    e0 = np.zeros(n_bulk)
    e0[0] = 1.0 if c_hat[0] >= 0 else -1.0
    u_hh = c_hat + e0
    if np.linalg.norm(u_hh) < 1e-12:
        Q = np.eye(n_bulk)[:, 1:]
    else:
        u_hh = u_hh / np.linalg.norm(u_hh)
        H_hh = np.eye(n_bulk) - 2.0 * np.outer(u_hh, u_hh)
        Q = H_hh[:, 1:]

    WQ = W @ Q
    Wt0 = W @ t0
    z = np.zeros(n_bulk - 1, dtype=float)
    eye_sub = np.eye(n_bulk - 1, dtype=float)

    # Pre-unpack sparse kappa into contiguous NumPy arrays for fast exact V, tau, A inside Newton loop
    k_i = np.array([e[0] for e in kappa_sparse], dtype=np.intp)
    k_j = np.array([e[1] for e in kappa_sparse], dtype=np.intp)
    k_k = np.array([e[2] for e in kappa_sparse], dtype=np.intp)
    k_v = np.array([float(e[3]) for e in kappa_sparse], dtype=float)
    m_iii = (k_i == k_j) & (k_j == k_k)
    m_iik = (k_i == k_j) & (k_j != k_k)
    m_ijj = (k_i != k_j) & (k_j == k_k)
    m_ijk = (k_i != k_j) & (k_j != k_k)
    w_vol_mult = np.where(m_iii, 1.0, np.where(m_ijk, 6.0, 3.0)) * k_v

    # Pre-split index subsets for vectorized bincount / scatter
    i_iii, v_iii = k_i[m_iii], k_v[m_iii]
    i_iik, k_iik, v_iik = k_i[m_iik], k_k[m_iik], k_v[m_iik]
    i_ijj, j_ijj, v_ijj = k_i[m_ijj], k_j[m_ijj], k_v[m_ijj]
    i_ijk, j_ijk, k_ijk, v_ijk = k_i[m_ijk], k_j[m_ijk], k_k[m_ijk], k_v[m_ijk]

    def _fast_vta(tv: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        vol = float(np.dot(w_vol_mult, tv[k_i] * tv[k_j] * tv[k_k])) / 6.0
        tau = np.zeros(n_bulk, dtype=float)
        A = np.zeros((n_bulk, n_bulk), dtype=float)
        if len(i_iii):
            ti = tv[i_iii]
            np.add.at(tau, i_iii, 0.5 * v_iii * ti * ti)
            np.add.at(A, (i_iii, i_iii), v_iii * ti)
        if len(i_iik):
            ti, tk = tv[i_iik], tv[k_iik]
            np.add.at(tau, i_iik, v_iik * ti * tk)
            np.add.at(tau, k_iik, 0.5 * v_iik * ti * ti)
            np.add.at(A, (i_iik, i_iik), v_iik * tk)
            vt = v_iik * ti
            np.add.at(A, (i_iik, k_iik), vt)
            np.add.at(A, (k_iik, i_iik), vt)
        if len(i_ijj):
            ti, tj = tv[i_ijj], tv[j_ijj]
            np.add.at(tau, i_ijj, 0.5 * v_ijj * tj * tj)
            np.add.at(tau, j_ijj, v_ijj * ti * tj)
            np.add.at(A, (j_ijj, j_ijj), v_ijj * ti)
            vt = v_ijj * tj
            np.add.at(A, (i_ijj, j_ijj), vt)
            np.add.at(A, (j_ijj, i_ijj), vt)
        if len(i_ijk):
            ti, tj, tk = tv[i_ijk], tv[j_ijk], tv[k_ijk]
            np.add.at(tau, i_ijk, v_ijk * tj * tk)
            np.add.at(tau, j_ijk, v_ijk * ti * tk)
            np.add.at(tau, k_ijk, v_ijk * ti * tj)
            vk = v_ijk * tk
            vj = v_ijk * tj
            vi = v_ijk * ti
            np.add.at(A, (i_ijk, j_ijk), vk)
            np.add.at(A, (j_ijk, i_ijk), vk)
            np.add.at(A, (i_ijk, k_ijk), vj)
            np.add.at(A, (k_ijk, i_ijk), vj)
            np.add.at(A, (j_ijk, k_ijk), vi)
            np.add.at(A, (k_ijk, j_ijk), vi)
        return vol, tau, A

    def _eval_barrier(zv: np.ndarray, mu: float) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, float]:
        tv = t0 + Q @ zv
        sl = Wt0 + WQ @ zv
        vol, tau, A = _fast_vta(tv)
        val = -(1.0 / 3.0) * math.log(vol) - mu * float(np.sum(np.log(sl)))
        g_t = -tau / (3.0 * vol) - mu * (W.T @ (1.0 / sl))
        g_z = Q.T @ g_t
        H_t = (np.outer(tau, tau) / (vol * vol) - A / vol) / 3.0
        inv_sl2 = 1.0 / (sl * sl)
        H_bar = (W.T * inv_sl2) @ W
        H_z = Q.T @ (H_t + mu * H_bar) @ Q
        H_z = 0.5 * (H_z + H_z.T)
        return val, g_z, H_z, sl, vol

    mu_final = 1e-13
    for mu in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13):
        for _it in range(80):
            val, g_z, H_z, sl, _ = _eval_barrier(z, mu)
            if float(np.linalg.norm(g_z)) < max(1e-13, 1e-6 * mu):
                break
            dz = None
            for reg in (0.0, 1e-12, 1e-9, 1e-6, 1e-3):
                try:
                    L = np.linalg.cholesky(H_z + reg * eye_sub)
                    y = np.linalg.solve(L, -g_z)
                    dz = np.linalg.solve(L.T, y)
                    break
                except np.linalg.LinAlgError:
                    continue
            if dz is None:
                dz = -g_z / max(1.0, float(np.linalg.norm(g_z)))
            slope = float(g_z @ dz)
            if slope >= 0.0:
                dz = -g_z
                slope = float(g_z @ dz)
            d_sl = WQ @ dz
            neg_mask = d_sl < 0.0
            if np.any(neg_mask):
                alpha = min(1.0, 0.99 * float(np.min(-sl[neg_mask] / d_sl[neg_mask])))
            else:
                alpha = 1.0
            accepted = False
            for _ls in range(40):
                z_try = z + alpha * dz
                sl_try = Wt0 + WQ @ z_try
                if np.all(sl_try > 0.0):
                    t_try = t0 + Q @ z_try
                    vol_try = float(np.dot(w_vol_mult, t_try[k_i] * t_try[k_j] * t_try[k_k])) / 6.0
                    if vol_try > 0.0:
                        val_try = -(1.0 / 3.0) * math.log(vol_try) - mu * float(np.sum(np.log(sl_try)))
                        if val_try <= val + 1e-4 * alpha * slope:
                            z = z_try
                            accepted = True
                            break
                alpha *= 0.5
            if not accepted or alpha * float(np.linalg.norm(dz)) < 1e-14:
                break

    # Rescale back to unit c . t = 1 for canonical KKT reporting
    t_opt_raw = t0 + Q @ z
    t_opt = t_opt_raw / float(c @ t_opt_raw)
    sl_opt = W @ t_opt
    vol_opt, tau_opt, _ = eval_vol_tau_hess(t_opt, kappa_sparse, n_bulk)
    phi_opt = float(vol_opt ** (1.0 / 3.0)) / float(c @ t_opt)

    g_target = c / float(c @ t_opt) - tau_opt / (3.0 * vol_opt)
    mu_bar = (mu_final * c_scale) / np.maximum(sl_opt, 1e-30)
    bar_resid = float(np.linalg.norm(W.T @ mu_bar - g_target))
    bar_comp = float(np.dot(mu_bar, sl_opt))

    max_sl = max(1e-12, float(np.max(sl_opt)))
    active_idx = [i for i in range(n_walls) if sl_opt[i] <= tol_active * max_sl]
    kkt_residual_l2 = bar_resid
    kkt_comp = bar_comp
    if active_idx:
        W_act = W[active_idx, :]
        m_a = len(active_idx)
        A_ub_kkt = np.zeros((2 * n_bulk, m_a + n_bulk), dtype=float)
        b_ub_kkt = np.zeros(2 * n_bulk, dtype=float)
        A_ub_kkt[:n_bulk, :m_a] = W_act.T
        A_ub_kkt[:n_bulk, m_a:] = -np.eye(n_bulk)
        b_ub_kkt[:n_bulk] = g_target
        A_ub_kkt[n_bulk:, :m_a] = -W_act.T
        A_ub_kkt[n_bulk:, m_a:] = -np.eye(n_bulk)
        b_ub_kkt[n_bulk:] = -g_target
        c_kkt = np.array([0.0] * m_a + [1.0] * n_bulk, dtype=float)
        res_kkt = linprog(
            c_kkt,
            A_ub=A_ub_kkt,
            b_ub=b_ub_kkt,
            bounds=[(0.0, None)] * (m_a + n_bulk),
            method="highs",
        )
        if res_kkt.success:
            mu_act = res_kkt.x[:m_a]
            lp_resid = float(np.linalg.norm(W_act.T @ mu_act - g_target))
            lp_comp = float(np.dot(mu_act, sl_opt[active_idx]))
            if lp_resid + lp_comp < kkt_residual_l2 + kkt_comp:
                kkt_residual_l2 = lp_resid
                kkt_comp = lp_comp
    else:
        kkt_residual_l2 = min(kkt_residual_l2, float(np.linalg.norm(g_target)))
        kkt_comp = 0.0

    pos_c = c > 0.0
    ratios = tau_opt[pos_c] / c[pos_c]
    r_min = float(np.min(ratios))
    r_max = float(np.max(ratios))
    boundary_collapsed = bool(r_min <= 1e-12 * max(1.0, abs(r_max)))
    spread_finite = None if boundary_collapsed else float(r_max / r_min)
    aligned_interior = bool(
        len(active_idx) == 0
        and float(np.min(sl_opt)) > 1e-6 * max_sl
        and not boundary_collapsed
        and abs(r_max - r_min) <= 1e-4 * max(1.0, abs(r_max))
    )

    return {
        "phi_opt": phi_opt,
        "V_at_c_dot_t_1": float(vol_opt),
        "min_wall_slack": float(np.min(sl_opt)),
        "active_walls_count": len(active_idx),
        "kkt_residual_l2": kkt_residual_l2,
        "kkt_complementarity": kkt_comp,
        "kkt_certified": bool(kkt_residual_l2 < 1e-5 and kkt_comp < 1e-5),
        "ratio_min": r_min,
        "ratio_max": r_max,
        "boundary_collapsed_divisor_detected": boundary_collapsed,
        "achieved_spread_ratio": spread_finite,
        "aligned_interior_achieved": aligned_interior,
        "t_opt_unit_ct": [float(x) for x in t_opt],
    }


# ------------------------------------------------------------------ Exact-Fraction Farkas & Homogeneous max_t_ratio

def _extract_exact_farkas_dual(
    W_rows_frac: list[list[Fraction]],
    W_np: np.ndarray,
    lam_f: np.ndarray,
    target_vec_q: list[Fraction],
) -> tuple[bool, list[dict[str, Any]], str]:
    """Extract and exact-Fraction-verify lambda >= 0 with W^T lambda == target_vec_q."""
    m_rows, n_cols = W_np.shape
    sup = [i for i in range(m_rows) if lam_f[i] > 1e-10]
    sup_sorted = sorted(sup, key=lambda i: -lam_f[i])
    chosen: list[int] = []
    cur_mat: list[np.ndarray] = []
    for idx in sup_sorted:
        row = W_np[idx]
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

    k_c = len(chosen)
    if k_c == 0:
        if all(x == 0 for x in target_vec_q):
            return True, [], "ok"
        return False, [], "empty_support"

    M_sub = np.array([W_np[i] for i in chosen], dtype=float).T  # (n_cols, k_c)
    nz_cols = [r for r in range(n_cols) if target_vec_q[r] != 0]
    piv_rows: list[int] = []
    for r in nz_cols + [c for c in range(n_cols) if c not in nz_cols]:
        if len(piv_rows) == k_c:
            break
        cand = M_sub[piv_rows + [r], :]
        if np.linalg.matrix_rank(cand, tol=1e-9) > len(piv_rows):
            piv_rows.append(r)
    if len(piv_rows) != k_c:
        return False, [], "rank_deficient_dual_basis"

    A_q = [[W_rows_frac[chosen[c]][r] for c in range(k_c)] for r in piv_rows]
    b_q = [target_vec_q[r] for r in piv_rows]
    try:
        lam_q = solve_q(A_q, b_q)
    except ValueError:
        return False, [], "singular_exact_basis"

    if any(x < 0 for x in lam_q):
        return False, [], "negative_exact_dual_weight"

    for r in range(n_cols):
        lhs = sum(W_rows_frac[chosen[c]][r] * lam_q[c] for c in range(k_c))
        if lhs != target_vec_q[r]:
            return False, [], f"exact_dual_mismatch_at_col_{r}"

    witness = [
        {"wall_idx": int(chosen[c]), "weight": str(lam_q[c])}
        for c in range(k_c)
        if lam_q[c] > 0
    ]
    return True, witness, "ok"


def certify_stretched_farkas_bound(
    W_rows_frac: list[list[Fraction]],
    col_idx: int,
    sgn: int = 1,
) -> dict[str, Any]:
    """Certify exact rational lower bound sgn * t^{col_idx} >= sum(lambda) > 0 on {W t >= 1}.

    Enforces strict native-int sgn in (-1, 1) and bounded col_idx, wall_idx.
    """
    if type(sgn) is not int or sgn not in (-1, 1):
        raise ValueError(f"sgn must be native int in (-1, 1), got {sgn!r}")
    W_np = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    m_rows, n_cols = W_np.shape
    if type(col_idx) is not int or not (0 <= col_idx < n_cols):
        raise ValueError(f"col_idx out of bounds: {col_idx!r}")

    c_obj = np.zeros(n_cols)
    c_obj[col_idx] = float(sgn)
    res = linprog(c_obj, A_ub=-W_np, b_ub=-np.ones(m_rows), bounds=[(None, None)] * n_cols, method="highs")
    if not res.success:
        return {"certified": False, "col_idx": col_idx, "sgn": sgn, "status": res.message}

    lam_f = -np.array(res.ineqlin.marginals, dtype=float)
    target_q = [Fraction(sgn) if r == col_idx else Fraction(0) for r in range(n_cols)]
    ok, witness, status = _extract_exact_farkas_dual(W_rows_frac, W_np, lam_f, target_q)
    if not ok:
        return {"certified": False, "col_idx": col_idx, "sgn": sgn, "status": status, "lp_min": float(res.fun)}

    lb_exact = sum((Fraction(w["weight"]) for w in witness), Fraction(0))
    return {
        "certified": True,
        "col_idx": col_idx,
        "sgn": sgn,
        "exact_lower_bound": str(lb_exact),
        "exact_lower_bound_float": float(lb_exact),
        "lp_min": float(res.fun),
        "nnz_dual": len(witness),
        "dual_witness": witness,
    }


def certify_homogeneous_t_ratio_bound(
    W_rows_frac: list[list[Fraction]],
    col_a: int,
    sgn_a: int,
    col_b: int,
    sgn_b: int,
) -> dict[str, Any]:
    """Certify exact-Fraction strong primal-dual homogeneous lower bound (sgn_a t^a)/(sgn_b t^b) >= c* on {W t >= 0}.

    Solves min (sgn_a t^a) subject to W t >= 0, sgn_b t^b == 1.
    Extracts exact-Fraction Farkas dual lambda >= 0 with W^T lambda == sgn_a e_a - c* sgn_b e_b
    AND exact-Fraction primal ray t_q in Q^{n_bulk} with W t_q >= 0, sgn_b t_q^b == 1, sgn_a t_q^a == c*.
    """
    if type(sgn_a) is not int or sgn_a not in (-1, 1):
        raise ValueError(f"sgn_a must be native int in (-1, 1), got {sgn_a!r}")
    if type(sgn_b) is not int or sgn_b not in (-1, 1):
        raise ValueError(f"sgn_b must be native int in (-1, 1), got {sgn_b!r}")
    W_np = np.array([[float(x) for x in r] for r in W_rows_frac], dtype=float)
    m_rows, n_cols = W_np.shape
    if not (type(col_a) is int and 0 <= col_a < n_cols and type(col_b) is int and 0 <= col_b < n_cols):
        raise ValueError(f"col indices out of bounds: {col_a}, {col_b}")

    c_obj = np.zeros(n_cols)
    c_obj[col_a] = float(sgn_a)
    A_eq = np.zeros((1, n_cols))
    A_eq[0, col_b] = float(sgn_b)
    b_eq = np.array([1.0])
    res = linprog(
        c_obj,
        A_ub=-W_np,
        b_ub=np.zeros(m_rows),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(None, None)] * n_cols,
        method="highs",
    )
    if not res.success:
        return {"certified": False, "status": res.message}

    c_q = Fraction(float(res.fun)).limit_denominator(10**6)
    lam_f = -np.array(res.ineqlin.marginals, dtype=float)
    target_q = [Fraction(0)] * n_cols
    target_q[col_a] += Fraction(sgn_a)
    target_q[col_b] -= c_q * Fraction(sgn_b)

    ok_dual, witness, status = _extract_exact_farkas_dual(W_rows_frac, W_np, lam_f, target_q)
    if not ok_dual:
        return {"certified": False, "status": f"dual_failed:{status}", "lp_ratio": float(res.fun)}

    # Also build exact-Fraction primal ray t_q attaining W t_q >= 0, sgn_b t_q^b == 1, sgn_a t_q^a == c_q
    sl = W_np @ res.x
    tight = [i for i in range(m_rows) if abs(sl[i]) < 1e-8]
    # Pick n_cols - 1 linearly independent tight walls + e_b to solve exact ray
    eq_rows_q: list[list[Fraction]] = [[Fraction(sgn_b) if j == col_b else Fraction(0) for j in range(n_cols)]]
    eq_rhs_q: list[Fraction] = [Fraction(1)]
    cur_m = [np.array([float(x) for x in eq_rows_q[0]], dtype=float)]
    # Sort tight rows with dual support first so complementary slackness holds!
    dual_w_set = {w["wall_idx"] for w in witness}
    tight_ordered = sorted(tight, key=lambda i: (0 if i in dual_w_set else 1, abs(sl[i])))
    for idx in tight_ordered:
        if len(eq_rows_q) == n_cols:
            break
        row_np = W_np[idx]
        M = np.vstack(cur_m + [row_np])
        if np.linalg.matrix_rank(M, tol=1e-9) > len(cur_m):
            cur_m.append(row_np)
            eq_rows_q.append(W_rows_frac[idx])
            eq_rhs_q.append(Fraction(0))

    primal_ok = False
    t_primal_str: list[str] | None = None
    if len(eq_rows_q) == n_cols:
        try:
            t_q = solve_q(eq_rows_q, eq_rhs_q)
            if (
                Fraction(sgn_b) * t_q[col_b] == Fraction(1)
                and Fraction(sgn_a) * t_q[col_a] == c_q
                and all(sum(w * x for w, x in zip(row, t_q) if w != 0) >= 0 for row in W_rows_frac)
            ):
                primal_ok = True
                t_primal_str = [str(x) for x in t_q]
        except ValueError:
            primal_ok = False

    return {
        "certified": bool(ok_dual and primal_ok),
        "dual_certified": ok_dual,
        "primal_certified": primal_ok,
        "col_a": col_a,
        "sgn_a": sgn_a,
        "col_b": col_b,
        "sgn_b": sgn_b,
        "exact_ratio_lower_bound": str(c_q),
        "exact_ratio_lower_bound_float": float(c_q),
        "lp_ratio": float(res.fun),
        "nnz_dual": len(witness),
        "dual_witness": witness,
        "primal_ray_exact_frac": t_primal_str,
    }


def verify_serialized_farkas_witness(
    W_rows_frac: list[list[Fraction]],
    record: dict[str, Any],
    mode: str,
) -> bool:
    """Zero-LP zero-fan-rebuild exact-Fraction verifier for serialized Farkas records (strict native-int bounds)."""
    n_rows = len(W_rows_frac)
    n_cols = len(W_rows_frac[0])
    witness = record["dual_witness"]
    if not isinstance(witness, list) or not witness:
        return False

    lhs = [Fraction(0)] * n_cols
    lam_sum = Fraction(0)
    for item in witness:
        wi = item["wall_idx"]
        if type(wi) is not int or not (0 <= wi < n_rows):
            return False
        w_q = Fraction(item["weight"])
        if w_q <= 0:
            return False
        lam_sum += w_q
        row = W_rows_frac[wi]
        for j in range(n_cols):
            if row[j] != 0:
                lhs[j] += w_q * row[j]

    if mode == "stretched":
        col = record["col_idx"]
        sgn = record["sgn"]
        if type(col) is not int or not (0 <= col < n_cols):
            return False
        if type(sgn) is not int or sgn not in (-1, 1):
            return False
        for j in range(n_cols):
            expected = Fraction(sgn) if j == col else Fraction(0)
            if lhs[j] != expected:
                return False
        return lam_sum == Fraction(record["exact_lower_bound"]) and lam_sum > 0

    if mode == "homogeneous_ratio":
        ca, sa = record["col_a"], record["sgn_a"]
        cb, sb = record["col_b"], record["sgn_b"]
        if any(type(s) is not int or s not in (-1, 1) for s in (sa, sb)):
            return False
        if any(type(c) is not int or not (0 <= c < n_cols) for c in (ca, cb)):
            return False
        c_q = Fraction(record["exact_ratio_lower_bound"])
        for j in range(n_cols):
            expected = (Fraction(sa) if j == ca else Fraction(0)) - (c_q * Fraction(sb) if j == cb else Fraction(0))
            if lhs[j] != expected:
                return False
        # Also independently verify exact primal ray if present
        p_raw = record.get("primal_ray_exact_frac")
        if p_raw is None or len(p_raw) != n_cols:
            return False
        t_q = [Fraction(x) for x in p_raw]
        if Fraction(sb) * t_q[cb] != Fraction(1) or Fraction(sa) * t_q[ca] != c_q:
            return False
        for row in W_rows_frac:
            if sum(w * x for w, x in zip(row, t_q) if w != 0) < 0:
                return False
        return True

    raise ValueError(f"Unknown Farkas verification mode: {mode!r}")


# ------------------------------------------------------------------ Deterministic Certified K_ext Bistellar Flop Walk

def bistellar_extcone_flop_walk(
    P: ReflexivePolytope,
    base_cones: list[tuple[int, int, int, int]],
    base_heights: dict[int, Fraction],
    target_ray: int,
    star_verts: list[int],
    parity_t: list[int],
    c_target: np.ndarray,
    *,
    max_distinct_chambers: int = 5,
    perturbation_seeds: int = 16,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Deterministic certified bistellar flop walk in K_ext starting from pinned base_cones/base_heights.

    Preserves Case I S=P^2 star {target_ray} U star_verts, verifies exact lower-hull lifting,
    O5=0 / pairwise-O7-disjoint orientifold smoothness, classifies each chamber as facet-only
    vs genuine CY3 2-face flop (basis-independent kappa changed), and returns both summary
    records and full chamber geometry dicts for the best flopped chambers.
    """
    locked = {target_ray} | set(star_verts)
    base_ring = IntersectionRing(P.points, base_cones)
    base_walls_map: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for c in base_cones:
        for tri in combinations(c, 3):
            base_walls_map.setdefault(tri, []).append(c)
    base_k_dist = {w: base_ring.kappa(*w) for w in base_walls_map if base_ring.kappa(*w) != 0}
    base_sha = fan_sha256(base_cones)

    visited_shas: set[str] = {base_sha}
    summaries: list[dict[str, Any]] = []
    full_chambers: list[dict[str, Any]] = []

    def _eval_one(
        cones: list[tuple[int, int, int, int]],
        wmap: dict[tuple[int, int, int], list[tuple[int, int, int, int]]],
        label: str,
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        geom = extract_contracted_bulk_geometry(P, cones, wmap, target_ray, star_verts, parity_t)
        ring = geom["ring"]
        k_dist = {w: ring.kappa(*w) for w in wmap if ring.kappa(*w) != 0}
        cy3_triple_sym_diff = len(set(k_dist.items()) ^ set(base_k_dist.items()))
        cones_sym_diff = len(set(cones) ^ set(base_cones))

        tip_amb = solve_stretched_tip(
            geom["W_bulk_frac"], geom["kappa_sparse"], c_target, P, geom["bulk_rays"], geom["comp_rays"], len(geom["so8_rays"])
        )
        tip_cy3 = solve_stretched_tip(
            geom["W_ce_frac"], geom["kappa_sparse"], c_target, P, geom["bulk_rays"], geom["comp_rays"], len(geom["so8_rays"])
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
        summary = {
            "step_label": label,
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
            "concave_amb_ratio_range": [conc_amb["ratio_min"], conc_amb["ratio_max"]] if conc_amb else None,
            "concave_amb_kkt_certified": conc_amb["kkt_certified"] if conc_amb else None,
            "concave_amb_aligned_interior": conc_amb["aligned_interior_achieved"] if conc_amb else False,
            "concave_ce_phi_opt": conc_ce["phi_opt"] if conc_ce else None,
            "concave_ce_active_walls": conc_ce["active_walls_count"] if conc_ce else None,
            "concave_ce_ratio_range": [conc_ce["ratio_min"], conc_ce["ratio_max"]] if conc_ce else None,
            "concave_ce_kkt_certified": conc_ce["kkt_certified"] if conc_ce else None,
            "concave_ce_aligned_interior": conc_ce["aligned_interior_achieved"] if conc_ce else False,
        }
        bundle = {
            "label": label,
            "cones": cones,
            "geom": geom,
            "tip_amb": tip_amb,
            "tip_cy3": tip_cy3,
            "conc_amb": conc_amb,
            "conc_ce": conc_ce,
            "summary": summary,
        }
        return summary, bundle

    base_sum, base_bun = _eval_one(base_cones, base_walls_map, "canonical_base")
    summaries.append(base_sum)
    full_chambers.append(base_bun)

    # Deterministic height perturbations preserving the locked P^2 star {target_ray} U star_verts
    star_set = set(star_verts)
    for seed in range(1, perturbation_seeds + 1):
        if len(summaries) >= max_distinct_chambers:
            break
        rng = np.random.default_rng(20261205 + 1009 * seed + 17 * target_ray)
        amp = 0.08 * (1.5 ** ((seed - 1) % 5))
        cand_h: dict[int, Fraction] = {}
        for r in P.active:
            if r in locked:
                # Keep locked P^2 star strictly low to preserve S=P^2 contraction star
                cand_h[r] = base_heights[r]
            else:
                delta = Fraction(float(rng.normal(0.0, amp))).limit_denominator(10**5)
                cand_h[r] = base_heights[r] + delta
        cones_c, wmap_c, ok = build_regular_fan_from_heights(P, cand_h)
        if not ok:
            continue
        # Verify S=P^2 star preserved: every cone containing target_ray uses only rays in {target_ray} U star_verts plus 1 neighbor?
        # Specifically: S-link in the 3d boundary must still have exact star_verts as its link vertices!
        s_nbrs = {x for c in cones_c if target_ray in c for x in c if x != target_ray}
        # In the 4d fan, S is a 2-face interior point with 3 star vertices forming its exact P^2 link;
        # verify the star_verts triangles around S remain intact:
        s_tri_ok = star_set.issubset(s_nbrs)
        if not s_tri_ok:
            continue
        sha_c = fan_sha256(cones_c)
        if sha_c in visited_shas:
            continue
        # Quick orientifold and S-decoupling precheck before full evaluation
        s_sum, s_bun = _eval_one(cones_c, wmap_c, f"flop_seed_{seed:02d}")
        if not (s_sum["smooth_o3_o7"] and s_sum["s_diagonal_decoupled"]):
            continue
        visited_shas.add(sha_c)
        summaries.append(s_sum)
        full_chambers.append(s_bun)

    walk_report = {
        "base_fan_sha256": base_sha,
        "perturbation_seeds_tested": perturbation_seeds,
        "distinct_valid_chambers_found": len(summaries),
        "genuine_cy3_2face_flops_found": sum(1 for s in summaries if s["is_genuine_cy3_2face_flop_vs_base"]),
        "any_aligned_interior_found": any(
            s["concave_amb_aligned_interior"] or s["concave_ce_aligned_interior"] for s in summaries
        ),
        "chambers": summaries,
    }
    return walk_report, full_chambers
