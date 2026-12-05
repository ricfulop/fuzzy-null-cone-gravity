"""Clean-room exact-rational 4D reflexive polytope, mirror FRST, SNF=[1,1,1,1] check,
GLSM charge matrix B, saturated dual-Kahler cone enumeration, and 4D PFV witness verifier
for Wave 25 Lane B6b.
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


def dot(a: Any, b: Any) -> Any:
    return sum(x * y for x, y in zip(a, b))


def _frac_rows(rows: Any) -> list[list[Fraction]]:
    return [[Fraction(x) for x in row] for row in rows]


def rank_q(rows: Any) -> int:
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


def det_q(rows: Any) -> Fraction:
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


def solve_q(a: Any, b: Any) -> list[Fraction]:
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


def nullspace_q(rows: Any, ncols: int) -> list[list[Fraction]]:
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


def primitive_int_vector(vec: list[Fraction]) -> tuple[int, ...]:
    den = 1
    for x in vec:
        den = math.lcm(den, x.denominator)
    iv = [int(x * den) for x in vec]
    g = 0
    for x in iv:
        g = math.gcd(g, abs(x))
    return tuple(x // g for x in iv) if g > 0 else tuple(iv)


def exact_snf_4d(points: list[tuple[int, int, int, int]]) -> list[int]:
    """Exact integer Smith Normal Form diagonal of the Z-span of lattice points."""
    A = [[int(p[j]) for j in range(4)] for p in points if any(p)]
    if not A:
        return [0, 0, 0, 0]
    m, n = len(A), 4
    diag: list[int] = []
    r = 0
    for c in range(n):
        while True:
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
            bad = None
            for i in range(r + 1, m):
                for j in range(c + 1, n):
                    if A[i][j] % piv != 0:
                        bad = (i, j)
                        break
                if bad is not None:
                    break
            if bad is not None:
                bi2, _ = bad
                for j in range(c, n):
                    A[r][j] += A[bi2][j]
                continue
            diag.append(piv)
            r += 1
            break
    while len(diag) < 4:
        diag.append(0)
    return diag


def _compute_facet_normals(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    hull = ConvexHull(np.array(verts, dtype=float))
    normals: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        # Take affine span of 4 vertices in a facet
        base = verts[simp[0]]
        cand = [i for i in range(len(verts)) if rank_q([[verts[i][k] - base[k] for k in range(4)]] + [[verts[s][k] - base[k] for k in range(4)] for s in simp]) <= 3]
        # Solve u . v_j = -1 on 4 linearly independent vertices of the facet
        basis: list[int] = []
        for idx in cand:
            if rank_q([verts[j] for j in basis + [idx]]) > len(basis):
                basis.append(idx)
            if len(basis) == 4:
                break
        if len(basis) < 4:
            raise ValueError("Degenerate facet")
        u = solve_q([verts[j] for j in basis], [-1, -1, -1, -1])
        if any(x.denominator != 1 for x in u):
            raise ValueError("Non-reflexive facet normal")
        ui = tuple(int(x) for x in u)
        if any(dot(ui, v) < -1 for v in verts):
            raise ValueError("Facet inequality violated")
        normals.add(ui)
    return sorted(normals)


def _enumerate_lattice_points(verts: list[tuple[int, int, int, int]], normals: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    lo = [min(v[k] for v in verts) for k in range(4)]
    hi = [max(v[k] for v in verts) for k in range(4)]
    pts: list[tuple[int, int, int, int]] = []
    for x0 in range(lo[0], hi[0] + 1):
        for x1 in range(lo[1], hi[1] + 1):
            for x2 in range(lo[2], hi[2] + 1):
                for x3 in range(lo[3], hi[3] + 1):
                    p = (x0, x1, x2, x3)
                    if all(dot(u, p) >= -1 for u in normals):
                        pts.append(p)
    pts.sort(key=lambda p: (p != (0, 0, 0, 0), p))
    return pts


class MirrorPolytope:
    """Exact 4D reflexive pair focused on the mirror polytope Delta subset M_R."""

    def __init__(self, verts_M: list[tuple[int, int, int, int]]) -> None:
        self.verts_M = [tuple(int(x) for x in v) for v in verts_M]
        self.verts_N = _compute_facet_normals(self.verts_M)
        self.points_M = _enumerate_lattice_points(self.verts_M, self.verts_N)
        assert self.points_M[0] == (0, 0, 0, 0)
        self.tight_M = [
            frozenset(k for k, u in enumerate(self.verts_N) if dot(u, p) == -1)
            for p in self.points_M
        ]
        self.rank_tight_M = [
            rank_q([self.verts_N[k] for k in t]) if t else 0 for t in self.tight_M
        ]
        self.active_M = [i for i in range(1, len(self.points_M)) if self.rank_tight_M[i] >= 2]
        self.snf_M = exact_snf_4d(self.points_M)
        idx = 1
        for d in self.snf_M:
            idx *= d
        self.mirror_lattice_index = idx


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
    try:
        hull = ConvexHull(np.column_stack([coords, h_vals]))
    except Exception:
        return None
    cells: set[tuple[int, int, int, int]] = set()
    for eq, simp in zip(hull.equations, hull.simplices):
        if eq[3] < -1e-12:
            cells.add(tuple(sorted(facet_pts[k] for k in simp)))
    return cells


class _AmbientRing:
    def __init__(self, pts: list[tuple[int, int, int, int]], cones: list[tuple[int, int, int, int]]) -> None:
        self.v = pts
        self.link: dict[frozenset[int], set[int]] = {}
        self.mult: dict[frozenset[int], int] = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(int(det_q([pts[i] for i in cone])))
            for k in range(1, 5):
                for sub in combinations(cone, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cone) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._kap: dict[tuple[int, int, int], Fraction] = {}

    def _sep_m(self, i: int, others: list[int]) -> list[Fraction]:
        rows = [self.v[u] for u in others]
        basis = nullspace_q(rows, 4) if rows else [[Fraction(int(a == b)) for a in range(4)] for b in range(4)]
        for m in basis:
            if dot(m, self.v[i]) != 0:
                return m
        raise ValueError("non-simplicial")

    def _ambient(self, mono: tuple[int, ...]) -> Fraction:
        supp = frozenset(mono)
        if supp not in self.link:
            return Fraction(0)
        if len(supp) == 4:
            return Fraction(1, self.mult[supp])
        counts = {x: mono.count(x) for x in supp}
        i = min(x for x, c in counts.items() if c >= 2)
        m = self._sep_m(i, sorted(supp - {i}))
        rest = list(mono)
        rest.remove(i)
        tot = Fraction(0)
        for rho in self.link[supp]:
            c = dot(m, self.v[rho])
            if c != 0:
                tot += c * self._A(tuple(sorted(rest + [rho])))
        return -tot / dot(m, self.v[i])

    def kappa(self, i: int, j: int, k: int) -> Fraction:
        key = tuple(sorted((i, j, k)))
        if key in self._kap:
            return self._kap[key]
        supp = frozenset(key)
        val = Fraction(0) if supp not in self.link else sum(
            (self._A(tuple(sorted(key + (l,)))) for l in supp | self.link[supp]), Fraction(0)
        )
        self._kap[key] = val
        return val

    def c2_dot(self, k: int) -> Fraction:
        nbrs = sorted({k} | self.link.get(frozenset([k]), set()))
        return sum((self.kappa(a, b, k) for a, b in combinations(nbrs, 2)), Fraction(0))


def verify_lcs_monodromies(cubic: list[list[list[int]]], c2: list[int]) -> list[bool]:
    d = len(c2)
    n = d + 1
    out: list[bool] = []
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
        out.append(all_int and symp_ok)
    return out


def build_4d_mirror_geometry(verts_M: list[tuple[int, int, int, int]]) -> dict[str, Any]:
    """Deterministic exact-rational mirror triangulation matching B2's canonical height seed."""
    mp = MirrorPolytope(verts_M)
    pts = mp.points_M
    active = mp.active_M
    normals = mp.verts_N
    d = len(active) - 4

    facet_map: dict[tuple[int, int, int, int], list[int]] = {}
    facet_vol: dict[tuple[int, int, int, int], int] = {}
    facet_axes: dict[tuple[int, int, int, int], tuple[int, int, int]] = {}
    for u in normals:
        F = [i for i in active if dot(u, pts[i]) == -1]
        facet_map[u] = F
        if len(F) > 4:
            base = pts[F[0]]
            diffs = [[pts[i][k] - base[k] for k in range(4)] for i in F]
            facet_axes[u] = next(
                c for c in combinations(range(4), 3) if rank_q([[diff[k] for k in c] for diff in diffs]) == 3
            )
            facet_vol[u] = int(round(ConvexHull(np.array([(0, 0, 0, 0)] + [pts[i] for i in F], float)).volume * 24))

    total_hull_vol = int(round(ConvexHull(np.array([pts[i] for i in [0] + active], float)).volume * 24))
    rng = np.random.default_rng(20261204)
    chosen = None
    for trial in range(24):
        if trial == 0:
            heights = {i: Fraction(sum(c * c for c in pts[i]) * 1009 + (i * 131 + i * i * 17) % 997, 1009) for i in active}
        else:
            rints = rng.integers(1, 50000, size=len(active))
            heights = {i: Fraction(int(v), 1000) for i, v in zip(active, rints)}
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
            if cells is None or sum(abs(det_q([pts[i] for i in c])) for c in cells) != facet_vol[u]:
                ok = False
                break
            if not all(_lift_certified(pts, F, heights, c) for c in cells):
                ok = False
                break
            cones.update(cells)
        if not ok:
            continue
        cert_cones = sorted(cones)
        if {i for c in cert_cones for i in c} != set(active):
            continue
        dets = [abs(int(det_q([pts[i] for i in c]))) for c in cert_cones]
        if sum(dets) != total_hull_vol:
            continue
        walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
        for c in cert_cones:
            for w in combinations(c, 3):
                walls.setdefault(w, []).append(c)
        if any(len(v) != 2 for v in walls.values()):
            continue
        chosen = (cert_cones, dets, walls, trial)
        break
    if chosen is None:
        raise RuntimeError("No certified mirror FRST found")

    cones, dets, walls, trial = chosen
    sigma0 = next((c for c, dv in zip(cones, dets) if dv == 1), None)
    if sigma0 is None:
        sigma0 = next((sub for sub in combinations(active, 4) if abs(int(det_q([pts[r] for r in sub]))) == 1), None)
    if sigma0 is None:
        raise RuntimeError("No unimodular 4-subset of active rays")

    basis_rays = [r for r in active if r not in sigma0]
    active_pos = {r: idx_r for idx_r, r in enumerate(active)}
    basis_matrix = [[int(active[row] == basis_rays[col]) for col in range(d)] for row in range(len(active))]

    # Exact GLSM charge matrix B[row][alpha] such that D_r = sum_alpha B[row][alpha] J_alpha
    # Satisfies sum_r B[row][alpha] v_r == 0 identically
    mat_elim = [[pts[e][row] for e in sigma0] for row in range(4)]
    elim_coeffs: dict[tuple[int, int], int] = {}
    for a, br in enumerate(basis_rays):
        sol = solve_q(mat_elim, [-pts[br][row] for row in range(4)])
        if any(x.denominator != 1 for x in sol):
            raise RuntimeError("Non-integral elimination coefficients")
        for e, val in zip(sigma0, sol):
            elim_coeffs[(e, a)] = int(val)
    glsm_B: list[list[int]] = []
    for r in active:
        if r in basis_rays:
            glsm_B.append([int(r == br) for br in basis_rays])
        else:
            glsm_B.append([elim_coeffs[(r, a)] for a in range(d)])
    for a in range(d):
        chk = [sum(glsm_B[idx_r][a] * pts[r][coord] for idx_r, r in enumerate(active)) for coord in range(4)]
        if chk != [0, 0, 0, 0]:
            raise AssertionError(f"GLSM balance failed for col {a}: {chk}")

    # Exact ambient Mori cone generators from interior 3-cone walls
    mori_set: set[tuple[int, ...]] = set()
    for w, pair_cones in walls.items():
        c1, c2 = pair_cones
        a = next(x for x in c1 if x not in w)
        b = next(x for x in c2 if x not in w)
        wall_rays = [a, b] + list(w)
        mat = [[pts[r][row] for r in wall_rays] for row in range(4)]
        ns = nullspace_q(mat, 5)
        if len(ns) != 1:
            raise ValueError("Wall relation not 1-dimensional")
        rel = primitive_int_vector(ns[0])
        if rel[0] < 0:
            rel = tuple(-x for x in rel)
        if rel[0] <= 0 or rel[1] <= 0:
            raise ValueError(f"Invalid wall signs: {rel}")
        q_vec = [sum(rel[pos] * basis_matrix[active_pos[r]][alpha] for pos, r in enumerate(wall_rays)) for alpha in range(d)]
        g = 0
        for v in q_vec:
            g = math.gcd(g, abs(v))
        if g > 1:
            q_vec = [v // g for v in q_vec]
        if any(q_vec):
            mori_set.add(tuple(q_vec))
    mori_gens = sorted(mori_set)

    ring = _AmbientRing(pts, cones)
    cubic = [[[0 for _ in range(d)] for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for j in range(i, d):
            for k in range(j, d):
                val = ring.kappa(basis_rays[i], basis_rays[j], basis_rays[k])
                if val.denominator != 1:
                    raise ValueError("Non-integer kappa")
                iv = int(val)
                for p1, p2, p3 in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                    cubic[p1][p2][p3] = iv
    c2 = []
    for i in range(d):
        val = ring.c2_dot(basis_rays[i])
        if val.denominator != 1:
            raise ValueError("Non-integer c2")
        c2.append(int(val))

    mono_ok = verify_lcs_monodromies(cubic, c2)
    if not all(mono_ok):
        raise AssertionError("LCS Sp(10,Z) monodromy failed")

    return {
        "d_mirror": d,
        "snf_points": mp.snf_M,
        "mirror_lattice_index": mp.mirror_lattice_index,
        "mirror_torsion_free": mp.mirror_lattice_index == 1,
        "frst_num_cones": len(cones),
        "frst_total_volume": total_hull_vol,
        "frst_height_trial": trial,
        "cone_dets": dets,
        "active_rays_M": [list(pts[r]) for r in active],
        "basis_rays_M": [list(pts[r]) for r in basis_rays],
        "eliminated_cone_M": [list(pts[r]) for r in sigma0],
        "glsm_B_matrix": glsm_B,
        "mori_generators": [list(q) for q in mori_gens],
        "cubic": cubic,
        "c2": c2,
        "monodromy_Sp_Z_all_pass": all(mono_ok),
    }


def extreme_rays_of_kahler_cone(mori_gens: list[list[int]]) -> list[tuple[int, ...]]:
    d = len(mori_gens[0])
    rays: set[tuple[int, ...]] = set()
    for subset in combinations(mori_gens, d - 1):
        if rank_q(subset) != d - 1:
            continue
        ns = nullspace_q(subset, d)
        if len(ns) != 1:
            continue
        iv = primitive_int_vector(ns[0])
        if all(sum(q[i] * iv[i] for i in range(d)) >= 0 for q in mori_gens):
            rays.add(iv)
        elif all(sum(q[i] * (-iv[i]) for i in range(d)) >= 0 for q in mori_gens):
            rays.add(tuple(-x for x in iv))
    return sorted(rays)


def enumerate_dual_kahler_cone(
    erays: list[tuple[int, ...]],
    p_ref: list[int],
    S_max: int,
) -> list[tuple[int, tuple[int, ...]]]:
    """Enumerate ALL integer lattice points q in Z^4 with q . erays >= 0 and 0 <= q . p_ref <= S_max."""
    d = len(p_ref)
    A_ub = np.array([[-r[i] for i in range(d)] for r in erays] + [[float(p_ref[i]) for i in range(d)]], dtype=float)
    b_ub = np.array([0.0] * len(erays) + [float(S_max)], dtype=float)
    bounds: list[tuple[int, int]] = []
    for i in range(d):
        c = np.zeros(d)
        c[i] = 1.0
        rmin = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(-1e6, 1e6), method="highs")
        rmax = linprog(-c, A_ub=A_ub, b_ub=b_ub, bounds=(-1e6, 1e6), method="highs")
        if not (rmin.success and rmax.success):
            raise RuntimeError("LP bounding box failed")
        bounds.append((math.floor(rmin.fun) - 1, math.ceil(-rmax.fun) + 1))
    pts: list[tuple[int, tuple[int, ...]]] = []
    for q0 in range(bounds[0][0], bounds[0][1] + 1):
        for q1 in range(bounds[1][0], bounds[1][1] + 1):
            for q2 in range(bounds[2][0], bounds[2][1] + 1):
                for q3 in range(bounds[3][0], bounds[3][1] + 1):
                    q = (q0, q1, q2, q3)
                    w = q0 * p_ref[0] + q1 * p_ref[1] + q2 * p_ref[2] + q3 * p_ref[3]
                    if 0 <= w <= S_max and all(sum(q[i] * er[i] for i in range(d)) >= 0 for er in erays):
                        pts.append((w, q))
    pts.sort()
    return pts


def lp_max_p_ref_for_action(
    erays: list[tuple[int, ...]],
    p_witness: list[Fraction],
    s_cap: float,
    p_ref: list[int],
) -> float:
    """Upper bound max(q . p_ref) over real dual Kahler cone {q : q.erays >= 0, q.p_witness <= s_cap}."""
    d = len(p_ref)
    A_ub = np.array(
        [[-float(r[i]) for i in range(d)] for r in erays] + [[float(x) for x in p_witness]],
        dtype=float,
    )
    b_ub = np.array([0.0] * len(erays) + [float(s_cap)], dtype=float)
    res = linprog([-float(x) for x in p_ref], A_ub=A_ub, b_ub=b_ub, bounds=(-1e6, 1e6), method="highs")
    if not res.success:
        return float("inf")
    return float(-res.fun)


def _exact_adjugate_and_det(mat: list[list[int]]) -> tuple[int, list[list[int]]]:
    n = len(mat)
    d = int(det_q(mat))
    if d == 0:
        return 0, [[0] * n for _ in range(n)]
    adj = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[mat[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            cof = int(det_q(minor)) * ((-1) ** (i + j))
            adj[j][i] = cof
    return d, adj


def _solve_int_quadratic(a: int, b: int, c: int, k_max: int) -> list[int]:
    """Find integer roots k in [-k_max, k_max] of a*k^2 + b*k + c == 0."""
    if a == 0:
        if b == 0:
            return list(range(-k_max, k_max + 1)) if c == 0 else []
        if (-c) % b == 0:
            k = (-c) // b
            return [k] if -k_max <= k <= k_max else []
        return []
    disc = b * b - 4 * a * c
    if disc < 0:
        return []
    sd = math.isqrt(disc)
    if sd * sd != disc:
        return []
    roots: set[int] = set()
    for num in (-b - sd, -b + sd):
        if num % (2 * a) == 0:
            k = num // (2 * a)
            if -k_max <= k <= k_max:
                roots.add(k)
    return sorted(roots)


def _inertia_q(matrix: list[list[Fraction]]) -> tuple[int, int, int]:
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
        d_val = m[piv][piv]
        if d_val > 0:
            plus += 1
        else:
            minus += 1
        rest = [i for i in active if i != piv]
        for i in rest:
            if m[i][piv]:
                f = m[i][piv] / d_val
                for k in rest:
                    m[i][k] -= f * m[piv][k]
        for i in rest:
            m[i][piv] = m[piv][i] = Fraction(0)
        active = rest
    return plus, minus, n - plus - minus


def search_4d_pfvs_for_geometry(
    geom: dict[str, Any],
    L_budget: Fraction,
    M_max_abs: int,
    M_max_L1: int,
    K_max_abs: int,
    M_parity: str,
) -> list[dict[str, Any]]:
    """Fast integer + exact-Fraction 4D PFV search matching B2's frozen box for h^{2,1}=4."""
    cubic = geom["cubic"]
    c2 = geom["c2"]
    mori = geom["mori_generators"]
    d = 4
    step = 2 if M_parity in ("even_M_sublattice", "all_even") else 1
    m_vals = list(range(-M_max_abs, M_max_abs + 1, step))
    a_mod2 = [[cubic[min(i, j)][max(i, j)][max(i, j)] % 2 for j in range(d)] for i in range(d)]
    two_l = int(L_budget * 2)
    k_range = list(range(-K_max_abs, K_max_abs + 1))

    witnesses: list[dict[str, Any]] = []
    for m0 in m_vals:
        if abs(m0) > M_max_L1:
            continue
        for m1 in m_vals:
            if abs(m0) + abs(m1) > M_max_L1:
                continue
            for m2 in m_vals:
                if abs(m0) + abs(m1) + abs(m2) > M_max_L1:
                    continue
                for m3 in m_vals:
                    if abs(m0) + abs(m1) + abs(m2) + abs(m3) > M_max_L1:
                        continue
                    M = [m0, m1, m2, m3]
                    first_nz = next((x for x in M if x != 0), 0)
                    if first_nz <= 0:
                        continue
                    if sum(c * mv for c, mv in zip(c2, M)) % 24 != 0:
                        continue
                    if any(sum(a_mod2[i][j] * M[j] for j in range(d)) % 2 != 0 for i in range(d)):
                        continue
                    N = [[sum(cubic[a][b][c] * M[c] for c in range(4)) for b in range(4)] for a in range(4)]
                    detN, adjN = _exact_adjugate_and_det(N)
                    if detN == 0:
                        continue
                    g_adj = 0
                    for row in adjN:
                        for v in row:
                            g_adj = math.gcd(g_adj, abs(v))
                    q_mat = [[v // g_adj for v in row] for row in adjN] if g_adj > 1 else adjN
                    a_quad = q_mat[3][3]
                    sgn_det = 1 if detN > 0 else -1
                    c_adj = [[sum(q[i] * adjN[i][j] for i in range(4)) for j in range(4)] for q in mori]

                    for k0 in k_range:
                        for k1 in k_range:
                            for k2 in k_range:
                                kv = [k0, k1, k2]
                                b_quad = 2 * sum(q_mat[3][j] * kv[j] for j in range(3))
                                c_quad = 0
                                for i in range(3):
                                    ki = kv[i]
                                    if ki == 0:
                                        continue
                                    c_quad += q_mat[i][i] * ki * ki
                                    for j in range(i + 1, 3):
                                        c_quad += 2 * q_mat[i][j] * ki * kv[j]
                                roots = _solve_int_quadratic(a_quad, b_quad, c_quad, K_max_abs)
                                if not roots:
                                    continue
                                mk_pre = m0 * k0 + m1 * k1 + m2 * k2
                                for k3 in roots:
                                    K = [k0, k1, k2, k3]
                                    if K == [0, 0, 0, 0]:
                                        continue
                                    neg_mk = -(mk_pre + m3 * k3)
                                    if neg_mk <= 0 or neg_mk > two_l:
                                        continue
                                    if any(sgn_det * sum(ca[j] * K[j] for j in range(4)) <= 0 for ca in c_adj):
                                        continue
                                    p = [Fraction(sum(adjN[i][j] * K[j] for j in range(4)), detN) for i in range(4)]
                                    if dot(K, p) != 0:
                                        continue
                                    pairings = [dot(q, p) for q in mori]
                                    cone_margin = min(pairings)
                                    if cone_margin <= 0:
                                        continue
                                    # Verify Hodge signature (1, 3, 0) on kappa_{abc} p^c and exact shift integrality
                                    lin_shifts = [
                                        Fraction(sum(cubic[a][b][c] * M[b] * M[c] for b in range(4) for c in range(4)), 2)
                                        for a in range(4)
                                    ]
                                    assert all(s.denominator == 1 for s in lin_shifts)
                                    G_p = [[sum(Fraction(cubic[a][b][c]) * p[c] for c in range(4)) for b in range(4)] for a in range(4)]
                                    if _inertia_q(G_p) != (1, 3, 0):
                                        continue
                                    q_pfv = Fraction(neg_mk, 2)
                                    witnesses.append(
                                        {
                                            "M": M,
                                            "K_pub": K,
                                            "K_std": [-x for x in K],
                                            "det_N": detN,
                                            "p": [str(x) for x in p],
                                            "cone_margin": str(cone_margin),
                                            "Q_PFV": str(q_pfv),
                                            "L_budget": str(L_budget),
                                            "margin_L_minus_Q": str(L_budget - q_pfv),
                                            "all_even_M": all(x % 2 == 0 for x in M),
                                            "all_even_K": all(x % 2 == 0 for x in K),
                                            "N_matrix": N,
                                        }
                                    )
    witnesses.sort(key=lambda w: (Fraction(w["Q_PFV"]), -Fraction(w["cone_margin"]), w["M"], w["K_pub"]))
    return witnesses
