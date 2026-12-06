r"""B5 Exact Dual-Polytope, GL(4, Z) Exchange Involution, H3- Sublattice, and Symmetric PFV Solver.

Zero heavy external dependencies beyond NumPy/SciPy (used purely as ConvexHull proposal
oracles verified in exact Python int / Fraction arithmetic).
Consumes pinned read-only vertices_M and mirror geometry from 48f903c stage1_pfv_results.json.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from functools import lru_cache
import itertools
import json
from math import gcd, isqrt
from pathlib import Path
import subprocess
from typing import Any

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent


B2_SUBSET_SHA256 = "14869e494fea1f42f8788e9fae10ae4a92dfb3662355a42160b02b4f05a2d88b"
B2_SOURCE_SHA256 = "de5a7a8efadb7baf43b19c8c50b7ccf378a2f5c89cc83175661355896b8fd4df"


def _no_dup_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite(val: str) -> None:
    raise ValueError(f"Non-RFC-8259 constant rejected: {val}")


def load_b2_stage1(path: Path | None = None) -> dict[str, Any]:
    """Load pinned 6-polytope cohort with unconditional byte-level SHA-256 verification."""
    import hashlib

    p = path or (HERE / "inputs" / "b2_6_targets.json")
    raw_bytes = p.read_bytes()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    if actual_sha != B2_SUBSET_SHA256:
        raise ValueError(f"Subset SHA-256 mismatch: {actual_sha} != {B2_SUBSET_SHA256}")
    data = json.loads(
        raw_bytes.decode("utf-8"),
        parse_constant=_reject_nonfinite,
        object_pairs_hook=_no_dup_pairs,
    )
    if data.get("source_sha256") != B2_SOURCE_SHA256:
        raise ValueError(f"source_sha256 mismatch: {data.get('source_sha256')} != {B2_SOURCE_SHA256}")
    if (HERE.parent.parent / ".git").exists():
        raw = subprocess.check_output(
            ["git", "show", "48f903c:exploratory/wave25_B2_ks_pfv_chirality/stage1_pfv_results.json"],
            cwd=HERE.parent.parent,
        )
        if hashlib.sha256(raw).hexdigest() != B2_SOURCE_SHA256:
            raise ValueError("git 48f903c source SHA-256 mismatch")
    return data


def compute_dual_lattice_points(
    vertices_M: list[list[int]] | list[tuple[int, int, int, int]],
    bound: int = 8,
) -> list[tuple[int, int, int, int]]:
    """Exact N-lattice points of Delta^circ = {v in Z^4 : m . v >= -1 for all m in vertices_M}.

    Origin (0, 0, 0, 0) is placed at index 0, matching toric_b1 / toric_mirror convention.
    """
    ms = [tuple(int(x) for x in row) for row in vertices_M]
    pts_set: set[tuple[int, int, int, int]] = set()
    for v0 in range(-bound, bound + 1):
        for v1 in range(-bound, bound + 1):
            for v2 in range(-bound, bound + 1):
                for v3 in range(-bound, bound + 1):
                    if all(m[0] * v0 + m[1] * v1 + m[2] * v2 + m[3] * v3 >= -1 for m in ms):
                        pts_set.add((v0, v1, v2, v3))
    max_abs = max(max(abs(c) for c in v) for v in pts_set)
    assert max_abs < bound, f"Bound {bound} saturated: max_abs={max_abs}"
    assert (0, 0, 0, 0) in pts_set
    pts_set.discard((0, 0, 0, 0))
    return [(0, 0, 0, 0)] + sorted(pts_set)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rank_q(rows) -> int:
    if not rows:
        return 0
    m = [[Fr(x) for x in r] for r in rows]
    ncols = len(m[0])
    r0 = 0
    for col in range(ncols):
        piv = next((r for r in range(r0, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[r0], m[piv] = m[piv], m[r0]
        p = m[r0][col]
        for r in range(r0 + 1, len(m)):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[r0])]
        r0 += 1
        if r0 == len(m):
            break
    return r0


def solve_q(a, b) -> list[Fr]:
    n = len(a)
    m = [[Fr(x) for x in r] + [Fr(rhs)] for r, rhs in zip(a, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            raise ValueError("Singular linear system")
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def nullspace_q(rows, ncols: int) -> list[list[Fr]]:
    m = [[Fr(x) for x in r] for r in rows]
    pivs, rank = [], 0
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
        pivs.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivs]
    out = []
    for f in free:
        v = [Fr(0)] * ncols
        v[f] = Fr(1)
        for r, pc in enumerate(pivs):
            v[pc] = -m[r][f]
        out.append(v)
    return out


def _mat_det_4(M: list[list[int]]) -> int:
    A = [[Fr(x) for x in row] for row in M]
    det = Fr(1)
    for col in range(4):
        piv = next((r for r in range(col, 4) if A[r][col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        det *= A[col][col]
        for r in range(col + 1, 4):
            f = A[r][col] / A[col][col]
            for c in range(col, 4):
                A[r][c] -= f * A[col][c]
    assert det.denominator == 1
    return int(det.numerator)


def _mat_inv_int_4(M: list[list[int]]) -> list[list[int]]:
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(4)] for i, row in enumerate(M)]
    for col in range(4):
        piv = next(r for r in range(col, 4) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [v / p for v in A[col]]
        for r in range(4):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    out = []
    for row in A:
        assert all(v.denominator == 1 for v in row[4:])
        out.append([int(v.numerator) for v in row[4:]])
    return out


def _mm4(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def _mv4(A: list[list[int]], v: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    return tuple(sum(A[i][j] * v[j] for j in range(4)) for i in range(4))


def cone_gcd_2(u: tuple[int, ...], v: tuple[int, ...]) -> int:
    return gcd(*[abs(u[i] * v[j] - u[j] * v[i]) for i, j in itertools.combinations(range(4), 2)])


def cone_gcd_3(u: tuple[int, ...], v: tuple[int, ...], w: tuple[int, ...]) -> int:
    mins = []
    for cols in itertools.combinations(range(4), 3):
        mat = [[u[c] for c in cols], [v[c] for c in cols], [w[c] for c in cols]]
        det = (
            mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1])
            - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0])
            + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0])
        )
        mins.append(abs(det))
    return gcd(*mins)


def class_rank(active: list[int], points: list[tuple[int, int, int, int]], subset) -> int:
    pos = {r: k for k, r in enumerate(active)}
    n = len(active)
    rows = [[points[r][a] for r in active] for a in range(4)]
    for j in sorted(set(subset)):
        row = [0] * n
        row[pos[j]] = 1
        rows.append(row)
    return rank_q(rows) - 4


def enumerate_gl4z_involutions(vertices_M: list[list[int]]) -> list[dict[str, Any]]:
    """Enumerate all GL(4, Z) lattice involutions g^2 = I (g != +-I) preserving vertices_M."""
    pts = [tuple(int(x) for x in row) for row in vertices_M]
    pt_set = set(pts)
    n = len(pts)

    basis = None
    B_inv = None
    for comb in itertools.combinations(range(n), 4):
        B = [list(pts[i]) for i in comb]
        if abs(_mat_det_4(B)) == 1:
            basis = comb
            B_inv = _mat_inv_int_4(B)
            break
    assert basis is not None, "No unimodular 4-vertex basis found"

    I4 = [[int(i == j) for j in range(4)] for i in range(4)]
    minus_I4 = [[-int(i == j) for j in range(4)] for i in range(4)]
    seen = set()
    involutions = []
    for perm in itertools.permutations(range(n), 4):
        M2 = [list(pts[i]) for i in perm]
        GT = _mm4(B_inv, M2)
        G = [[GT[j][i] for j in range(4)] for i in range(4)]
        if abs(_mat_det_4(G)) != 1:
            continue
        if not all(_mv4(G, p) in pt_set for p in pts):
            continue
        if _mm4(G, G) != I4:
            continue
        key = tuple(tuple(r) for r in G)
        if key in seen:
            continue
        seen.add(key)
        if G == I4 or G == minus_I4:
            continue
        tr = sum(G[i][i] for i in range(4))
        det_g = _mat_det_4(G)
        m_perm = [pts.index(_mv4(G, p)) + 1 for p in pts]
        fixed_m = [i + 1 for i, j in enumerate(m_perm) if i + 1 == j]
        exchanged_m = [(i + 1, j) for i, j in enumerate(m_perm) if i + 1 < j]
        involutions.append({
            "matrix": G,
            "matrix_T": [[G[j][i] for j in range(4)] for i in range(4)],
            "trace": tr,
            "det": det_g,
            "dim_plus_M": (4 + tr) // 2,
            "dim_minus_M": (4 - tr) // 2,
            "m_perm_1idx": m_perm,
            "fixed_m": fixed_m,
            "exchanged_m": exchanged_m,
        })
    return involutions


def induced_mirror_divisor_matrix(
    vertices_M: list[list[int]],
    basis_1idx: list[int],
    m_perm_1idx: list[int],
) -> list[list[Fr]]:
    r"""Exact 4x4 involution matrix tilde_G on the mirror Kahler divisor basis {D_b : b in basis_1idx}.

    Eliminated cone E = {1..n_M} \ basis_1idx is unimodular; for u^(k) dual to m_{e_k}:
      D_{e_k} = -\sum_{b in basis} (u^(k) . m_b) D_b.
    """
    pts = [tuple(int(x) for x in row) for row in vertices_M]
    n = len(pts)
    elim = [i for i in range(1, n + 1) if i not in basis_1idx]
    assert len(elim) == 4 and len(basis_1idx) == 4
    E_mat = [list(pts[i - 1]) for i in elim]
    assert abs(_mat_det_4(E_mat)) == 1
    E_inv = _mat_inv_int_4(E_mat)
    div_coords = {}
    for idx_b, b in enumerate(basis_1idx):
        vec = [Fr(0)] * 4
        vec[idx_b] = Fr(1)
        div_coords[b] = vec
    for k, ek in enumerate(elim):
        vec = []
        for b in basis_1idx:
            mb = pts[b - 1]
            val = sum(mb[c] * E_inv[c][k] for c in range(4))
            vec.append(Fr(-val))
        div_coords[ek] = vec

    G_div = [[div_coords[m_perm_1idx[b_j - 1]][i] for b_j in basis_1idx] for i in range(4)]
    G2 = [[sum(G_div[i][k] * G_div[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    assert G2 == [[Fr(int(i == j)) for j in range(4)] for i in range(4)], f"G_div^2 != I: {G2}"
    return G_div


class IntersectionRing:
    """Exact ambient and CY3 triple intersection numbers via linear-relation recursion."""

    def __init__(self, points: list[tuple[int, int, int, int]], cones: list[tuple[int, int, int, int]]):
        self.v = points
        self.cones = cones
        self.link: dict[frozenset[int], set[int]] = {}
        self.mult: dict[frozenset[int], int] = {}
        for cn in cones:
            self.mult[frozenset(cn)] = abs(_mat_det_4([list(points[i]) for i in cn]))
            for k in range(1, 5):
                for sub in itertools.combinations(cn, k):
                    self.link.setdefault(frozenset(sub), set()).update(set(cn) - set(sub))
        self._A = lru_cache(maxsize=None)(self._ambient)
        self._k: dict[tuple[int, int, int], Fr] = {}

    def _m(self, i: int, others: list[int]) -> list[Fr]:
        rows = [self.v[u] for u in others]
        basis = nullspace_q(rows, 4) if rows else [[Fr(int(k == j)) for k in range(4)] for j in range(4)]
        return next(m for m in basis if dot(m, self.v[i]) != 0)

    def _ambient(self, mono: tuple[int, ...]) -> Fr:
        supp = frozenset(mono)
        if supp not in self.link:
            return Fr(0)
        if len(supp) == 4:
            return Fr(1, self.mult[supp])
        cnt = {x: mono.count(x) for x in supp}
        i = min(x for x, c in cnt.items() if c >= 2)
        m = self._m(i, sorted(supp - {i}))
        rest = list(mono)
        rest.remove(i)
        tot = Fr(0)
        for rho in self.link[supp]:
            c = dot(m, self.v[rho])
            if c:
                tot += c * self._A(tuple(sorted(rest + [rho])))
        return -tot / dot(m, self.v[i])

    def kappa(self, i: int, j: int, k: int) -> Fr:
        key = tuple(sorted((i, j, k)))
        if key in self._k:
            return self._k[key]
        supp = frozenset(key)
        val = Fr(0) if supp not in self.link else sum(
            (self._A(tuple(sorted(key + (l,)))) for l in supp | self.link[supp]),
            Fr(0),
        )
        self._k[key] = val
        return val

    def c2_dot(self, k: int) -> Fr:
        nbrs = sorted({k} | self.link.get(frozenset([k]), set()))
        return sum((self.kappa(a, b, k) for a, b in itertools.combinations(nbrs, 2)), Fr(0))


def build_polytope_data(vM_raw: list[list[int]]) -> dict[str, Any]:
    vM = [tuple(int(x) for x in r) for r in vM_raw]
    n_pts = compute_dual_lattice_points(vM)
    tight = {
        i: frozenset(j for j, m in enumerate(vM) if dot(m, n_pts[i]) == -1)
        for i in range(1, len(n_pts))
    }
    active = [i for i in range(1, len(n_pts)) if len(tight[i]) >= 2]
    facet_int = [i for i in range(1, len(n_pts)) if len(tight[i]) == 1]

    # Classify face_dim in N and pure_rigid (Braun g=0: dual interior count in Delta == 0)
    m_pts = compute_dual_lattice_points([list(v) for v in n_pts], bound=5)
    verts_n = [i for i in active if rank_q([vM[j] for j in tight[i]]) == 4]
    dual_tight = {
        m: frozenset(v for v in verts_n if dot(m, n_pts[v]) == -1)
        for m in m_pts
    }
    pure_rigid = []
    two_face_rays = []
    for i in active:
        t = tight[i]
        rk_t = rank_q([vM[j] for j in t])
        fv = frozenset(v for v in verts_n if t <= tight[v])
        g = sum(1 for m in m_pts if dual_tight[m] == fv)
        if g == 0:
            pure_rigid.append(i)
        if rk_t == 2 and g == 0:
            two_face_rays.append(i)

    # Enumerate 2-face P^2 triangles
    two_faces: dict[frozenset[int], list[int]] = {}
    for i in two_face_rays:
        two_faces.setdefault(tight[i], []).append(i)
    p2_tris = []
    for t, ints in sorted(two_faces.items(), key=lambda x: sorted(x[1])):
        members = [i for i in active if t <= tight[i]]
        base = n_pts[members[0]]
        diffs = [[n_pts[i][k] - base[k] for k in range(4)] for i in members]
        pair = next(
            (a, b) for a, b in itertools.combinations(range(4), 2)
            if rank_q([[d[a], d[b]] for d in diffs]) == 2
        )
        xy = {i: (n_pts[i][pair[0]], n_pts[i][pair[1]]) for i in members}
        for s in ints:
            others = [i for i in members if i != s]
            S = xy[s]
            for a, b, c in itertools.combinations(others, 3):
                A, B, C = xy[a], xy[b], xy[c]
                ar = (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])
                if ar == 0:
                    continue
                sgn = 1 if ar > 0 else -1
                if not (
                    sgn * ((B[0] - A[0]) * (S[1] - A[1]) - (B[1] - A[1]) * (S[0] - A[0])) > 0
                    and sgn * ((C[0] - B[0]) * (S[1] - B[1]) - (C[1] - B[1]) * (S[0] - B[0])) > 0
                    and sgn * ((A[0] - C[0]) * (S[1] - C[1]) - (A[1] - C[1]) * (S[0] - C[0])) > 0
                ):
                    continue
                clean = True
                for q in others:
                    if q in (a, b, c):
                        continue
                    Q = xy[q]
                    if (
                        sgn * ((B[0] - A[0]) * (Q[1] - A[1]) - (B[1] - A[1]) * (Q[0] - A[0])) >= 0
                        and sgn * ((C[0] - B[0]) * (Q[1] - B[1]) - (C[1] - B[1]) * (Q[0] - B[0])) >= 0
                        and sgn * ((A[0] - C[0]) * (Q[1] - C[1]) - (A[1] - C[1]) * (Q[0] - C[0])) >= 0
                    ):
                        clean = False
                        break
                if clean:
                    p2_tris.append((s, (a, b, c), t))

    return {
        "vM": vM,
        "n_pts": n_pts,
        "m_pts": m_pts,
        "tight": tight,
        "active": active,
        "facet_int": facet_int,
        "pure_rigid": pure_rigid,
        "two_face_rays": two_face_rays,
        "p2_tris": p2_tris,
    }


def check_2face_free_barycenter_obstruction(
    pdata: dict[str, Any],
    perm: dict[int, int],
) -> list[dict[str, Any]]:
    """Certify invariant 2-faces where NO pi-symmetric triangulation (regular or non-regular) exists.

    Proof by midpoint parity: if an invariant 2-face F contains a lattice rectangle/square
    whose center c lies in int(conv(F)), perm(c) = c, perm has ZERO fixed lattice points on F,
    and ZERO invariant pairs {p, perm(p)} in F have midpoint c, then any pi-symmetric
    triangulation of F must contain either an invariant triangle T (impossible: |T|=3 odd =>
    at least 1 fixed vertex) or an invariant edge e passing through c (impossible).
    """
    n_pts = pdata["n_pts"]
    tight = pdata["tight"]
    active = pdata["active"]
    vM = pdata["vM"]
    obstructions = []
    for a, b in itertools.combinations(range(len(vM)), 2):
        mems = [i for i in active if a in tight[i] and b in tight[i]]
        if len(mems) < 4 or not all(perm[i] in mems for i in mems):
            continue
        base = n_pts[mems[0]]
        diffs = [[n_pts[i][k] - base[k] for k in range(4)] for i in mems]
        if rank_q(diffs) != 2:
            continue
        # Check if perm has zero fixed points on mems
        if any(perm[i] == i for i in mems):
            continue
        # Barycenter of all points on this 2-face (since F is pi-invariant, barycenter is pi-fixed and in int(F))
        # Also test pair-midpoints (p + perm[p]) / 2? Wait: if NO fixed points AND NO invariant chord passes
        # through the pi-fixed barycenter c_sum / |mems|? Even stronger: pick ANY pi-fixed point c = (p1+perm[p1]+p2+perm[p2])/4
        # Wait: any point c = (p + perm(p))/2 IS on an invariant chord {p, perm(p)}!
        # So test the midpoint c of an anti-diagonal (p1 + p2)/2 where perm(p1) + perm(p2) == p1 + p2 (e.g. a symmetric square!)
        # If c lies in int(F) and NO pair {r, perm(r)} has (r + perm(r))/2 == c (i.e. r + perm(r) != p1 + p2 for all r in mems)
        # Wait: more generally, check if c is strictly interior to conv(mems) AND not on ANY line segment [r, perm(r)]!
        ax2 = next(
            ax for ax in itertools.combinations(range(4), 2)
            if rank_q([[d[ax[0]], d[ax[1]]] for d in diffs]) == 2
        )
        pts2 = {i: (n_pts[i][ax2[0]], n_pts[i][ax2[1]]) for i in mems}
        # Find a symmetric pair of points p1, p2 (not perm-images of each other) whose segment midpoint is fixed!
        # Wait: perm(c) = c iff perm(p1) == p1 or perm(p1) + perm(p2) == p1 + p2; specifically take c = barycenter of 4-pt orbit-sum
        cx = Fr(sum(pts2[i][0] for i in mems), len(mems))
        cy = Fr(sum(pts2[i][1] for i in mems), len(mems))
        # Check if c = (cx, cy) lies strictly inside conv(mems) and NOT on ANY segment [r, perm(r)]!
        on_inv_edge = False
        for i in mems:
            j = perm[i]
            if i > j:
                continue
            x1, y1 = Fr(pts2[i][0]), Fr(pts2[i][1])
            x2, y2 = Fr(pts2[j][0]), Fr(pts2[j][1])
            dx, dy = x2 - x1, y2 - y1
            if dx == 0 and dy == 0:
                continue
            # Check collinear and 0 <= t <= 1
            if dx * (cy - y1) - dy * (cx - x1) == 0:
                t = (cx - x1) / dx if dx != 0 else (cy - y1) / dy
                if 0 <= t <= 1:
                    on_inv_edge = True
                    break
        if not on_inv_edge:
            obstructions.append({
                "facets_pair": (a, b),
                "n_points": len(mems),
                "fixed_points_on_2face": 0,
                "ax2": ax2,
                "barycenter_2d": [str(cx), str(cy)],
                "pts_2d": [list(pts2[i]) for i in mems],
            })
    return obstructions


def find_symmetric_frst(
    pdata: dict[str, Any],
    perm: dict[int, int],
    target_s: int | None = None,
    target_tri: tuple[int, int, int] | None = None,
    max_restarts: int = 12,
    seed_base: int = 31415,
) -> dict[str, Any] | None:
    """Construct and exactly certify a global regular pi-symmetric FRST of Delta^circ."""
    n_pts = pdata["n_pts"]
    vM = pdata["vM"]
    active = pdata["active"]
    tight = pdata["tight"]
    facet_map = {m: [i for i in active if dot(m, n_pts[i]) == -1] for m in vM}
    facet_vol, facet_axes = {}, {}
    for m, F in facet_map.items():
        base = n_pts[F[0]]
        diffs = [[n_pts[i][k] - base[k] for k in range(4)] for i in F]
        facet_axes[m] = next(
            cmb for cmb in itertools.combinations(range(4), 3)
            if rank_q([[d[k] for k in cmb] for d in diffs]) == 3
        )
        facet_vol[m] = int(round(ConvexHull(np.array([(0, 0, 0, 0)] + [n_pts[i] for i in F], float)).volume * 24))

    orbits = []
    seen = set()
    for i in active:
        if i in seen:
            continue
        j = perm[i]
        orbits.append((i,) if i == j else (i, j))
        seen.update((i, j))

    inv_facets, rep_facets, seen_f = [], [], set()
    for m, F in facet_map.items():
        if m in seen_f:
            continue
        fset = set(F)
        if all(perm[i] in fset for i in F):
            inv_facets.append((m, F))
            seen_f.add(m)
        else:
            img_pts = {perm[i] for i in F}
            partner = next(m2 for m2, F2 in facet_map.items() if set(F2) == img_pts)
            seen_f.add(m)
            seen_f.add(partner)
            rep_facets.append((m, F))

    target_bias = {i: 0.0 for i in active}
    if target_s is not None and target_tri is not None:
        # Apply local height bias strictly on the target 2-face and its perm image!
        t_face = tight[target_s]
        members = [i for i in active if t_face <= tight[i]]
        base = n_pts[members[0]]
        diffs = [[n_pts[i][k] - base[k] for k in range(4)] for i in members]
        ax = next(
            (a, b) for a, b in itertools.combinations(range(4), 2)
            if rank_q([[d[a], d[b]] for d in diffs]) == 2
        )
        def prj(pt): return (pt[ax[0]], pt[ax[1]])
        def o2(p, q, r): return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        S = prj(n_pts[target_s])
        cyc = list(target_tri)
        if o2(prj(n_pts[cyc[0]]), prj(n_pts[cyc[1]]), prj(n_pts[cyc[2]])) < 0:
            cyc = [cyc[0], cyc[2], cyc[1]]
        ef = []
        for k in range(3):
            p0, p1 = prj(n_pts[cyc[k]]), prj(n_pts[cyc[(k + 1) % 3]])
            vs = o2(p0, p1, S)
            assert vs > 0
            ef.append((p0, p1, float(vs)))
        for i in members:
            pr = prj(n_pts[i])
            pl_v = max([0.0] + [-float(o2(p0, p1, pr)) / vs for p0, p1, vs in ef])
            target_bias[i] += 6.0 * pl_v
            target_bias[perm[i]] += 6.0 * pl_v

    def eval_h(h):
        missed, bad_copl = set(), []
        for m, F in inv_facets + rep_facets:
            axes3 = facet_axes[m]
            coords = np.array([[n_pts[i][k] for k in axes3] for i in F], dtype=float)
            hv = np.array([h[i] for i in F], dtype=float)
            pts4 = np.column_stack([coords, hv])
            hull = ConvexHull(pts4, qhull_options="Qbb Qc Q12")
            used = set()
            low_mask = hull.equations[:, 3] < -1e-9
            low_eqs = hull.equations[low_mask]
            low_smps = hull.simplices[low_mask]
            for smp in low_smps:
                for k in smp:
                    used.add(F[k])
            dists = pts4 @ low_eqs[:, :4].T + low_eqs[:, 4][None, :]
            for row_idx, smp in enumerate(low_smps):
                smp_set = set(smp)
                near = [F[pi] for pi in range(len(F)) if pi not in smp_set and abs(dists[pi, row_idx]) < 1e-5]
                if near:
                    bad_copl.append((m, [F[k] for k in smp], near))
            missed |= (set(F) - used)
        return missed, bad_copl

    rng = np.random.default_rng(seed_base)
    for r in range(max_restarts):
        bias_fixed = -2.0 if (r < 16 or r % 2 == 0) else 0.0
        h = {
            i: target_bias[i]
            + 0.05 * (sum(x * x for x in n_pts[i]) + sum(x * x for x in n_pts[perm[i]]))
            + (bias_fixed if perm[i] == i else 0.0)
            + float(rng.uniform(-1.5, 1.5))
            for orb in orbits for i in orb
        }
        for _ in range(15):
            missed, _ = eval_h(h)
            if not missed:
                break
            for i in missed:
                h[i] -= 1.5
                h[perm[i]] = h[i]
        missed, bad = eval_h(h)
        sc = (len(missed), len(bad))
        for _ in range(25):
            if sc == (0, 0):
                break
            cands = (
                list({(i,) if perm[i] == i else (min(i, perm[i]), max(i, perm[i])) for i in missed})
                if missed
                else list({(i,) if perm[i] == i else (min(i, perm[i]), max(i, perm[i])) for _, s0, n0 in bad for i in s0 + n0})
            )
            moved = False
            for orb in cands[:8]:
                for delta in (0.4, -0.4, 1.0, -1.0):
                    h2 = dict(h)
                    for x in orb:
                        h2[x] += delta
                    m2, b2c = eval_h(h2)
                    sc2 = (len(m2), len(b2c))
                    if sc2 < sc:
                        h, missed, bad, sc = h2, m2, b2c, sc2
                        moved = True
                        break
                if moved:
                    break
            if not moved:
                break
        if sc == (0, 0):
            h_fr = {i: Fr(h[i]).limit_denominator(100000) for orb in orbits for i in orb}
            for orb in orbits:
                for i in orb:
                    h_fr[i] = h_fr[orb[0]]
            cones: set[tuple[int, int, int, int]] = set()
            ok_ex = True
            for m, F in facet_map.items():
                axes3 = facet_axes[m]
                coords = np.array([[n_pts[i][k] for k in axes3] for i in F], dtype=float)
                hull = ConvexHull(np.column_stack([coords, np.array([float(h_fr[i]) for i in F])]), qhull_options="Qbb Qc Q12")
                cs = {
                    tuple(sorted(F[k] for k in smp))
                    for eq, smp in zip(hull.equations, hull.simplices)
                    if eq[3] < -1e-9 and abs(_mat_det_4([list(n_pts[i]) for i in tuple(F[k] for k in smp)])) != 0
                }
                if sum(abs(_mat_det_4([list(n_pts[i]) for i in cc])) for cc in cs) != facet_vol[m]:
                    ok_ex = False
                    break
                for cc in cs:
                    a = solve_q([n_pts[i] for i in cc], [h_fr[i] for i in cc])
                    if any(h_fr[q] - dot(a, n_pts[q]) <= 0 for q in F if q not in cc):
                        ok_ex = False
                        break
                if not ok_ex:
                    break
                cones.update(cs)
            if ok_ex and set().union(*cones) == set(active) and all(tuple(sorted(perm[x] for x in cc)) in cones for cc in cones):
                walls: dict[tuple[int, int, int], list] = {}
                for cc in cones:
                    for w in itertools.combinations(cc, 3):
                        walls.setdefault(w, []).append(cc)
                if all(len(v) == 2 for v in walls.values()):
                    return {
                        "cones": sorted(cones),
                        "heights": {str(i): str(h_fr[i]) for i in active},
                        "restart": r,
                    }
    return None


def _lp_max_pos(N: np.ndarray, rows: list[list[Fr]], lower: list[int], cap_rows: list[int] = ()):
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


def certify_symmetric_exchanged_p2_contraction(
    ring: IntersectionRing,
    pdata: dict[str, Any],
    perm: dict[int, int],
    cones: list[tuple[int, int, int, int]],
    s: int,
) -> dict[str, Any]:
    """Exact Fraction certificate of simultaneous pi-invariant Kähler contraction of (D_s, D_{perm[s]})."""
    active = pdata["active"]
    n_pts = pdata["n_pts"]
    pos = {r: k for k, r in enumerate(active)}
    n = len(active)
    sp = perm[s]

    nbrs_s = sorted(ring.link.get(frozenset([s]), set()))
    idx_s = [s] + nbrs_s
    G_s = [[ring.kappa(i, j, s) for j in idx_s] for i in idx_s]
    keep_s = [a for a in range(len(idx_s)) if any(G_s[a][b] != 0 for b in range(len(idx_s)))]
    cy3_meet_s = {idx_s[a] for a in keep_s} - {s}
    gram_s = [idx_s[a] for a in keep_s]

    if s == sp:
        return {"status": "FAIL_NOT_EXCHANGED"}
    if sp in cy3_meet_s:
        return {"status": "FAIL_S_HITS_S_PRIME", "cy3_meet_s": sorted(cy3_meet_s)}
    if ring.kappa(s, s, s) != 9 or ring.c2_dot(s) != -6 or rank_q([[G_s[a][b] for b in keep_s] for a in keep_s]) != 1:
        return {"status": "FAIL_SURFACE_NOT_P2", "cy3_meet_s": sorted(cy3_meet_s)}

    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for cn in cones:
        for w in itertools.combinations(cn, 3):
            walls.setdefault(w, []).append(cn)
    if not all(len(v) == 2 for v in walls.values()):
        return {"status": "FAIL_INCOMPLETE_FAN"}

    # Equality rows: (1) S and S' curve intersections vanish; (2) pi-invariance psi_r == psi_{perm[r]}
    eq_rows: list[list[Fr]] = []
    for target, g_rays in ((s, gram_s), (sp, [perm[x] for x in gram_s])):
        for j in g_rays:
            row = [Fr(0)] * n
            for rho in active:
                kv = ring.kappa(rho, j, target)
                if kv:
                    row[pos[rho]] += kv
            eq_rows.append(row)
    for r in active:
        if r < perm[r]:
            row = [Fr(0)] * n
            row[pos[r]] = Fr(1)
            row[pos[perm[r]]] = Fr(-1)
            eq_rows.append(row)

    wall_list = sorted(walls)
    wrows: list[list[Fr]] = []
    for w in wall_list:
        row = [Fr(0)] * n
        for rho in set(w) | ring.link[frozenset(w)]:
            row[pos[rho]] += ring._A(tuple(sorted((rho,) + w)))
        wrows.append(row)

    basis = nullspace_q(eq_rows, n)
    if not basis:
        return {"status": "INFEASIBLE_NULLSPACE"}
    N = np.array([[float(x) for x in b] for b in basis]).T
    res = _lp_max_pos(N, wrows, [0] * len(wrows), list(range(len(wrows))))
    if res.status != 0:
        return {"status": f"LP_PHASE1_STATUS_{res.status}"}

    vals = (np.array([[float(x) for x in r] for r in wrows]) @ N) @ res.x[: N.shape[1]]
    zero_idx = [i for i, v in enumerate(vals) if v <= 1e-7]
    basis2 = nullspace_q(eq_rows + [wrows[i] for i in zero_idx], n)
    if not basis2:
        return {"status": "NOT_BIG", "zero_walls": len(zero_idx)}

    N2 = np.array([[float(x) for x in b] for b in basis2]).T
    keep_idx = [i for i in range(len(wrows)) if i not in set(zero_idx)]
    res2 = _lp_max_pos(N2, [wrows[i] for i in keep_idx], [1] * len(keep_idx))
    if res2.status != 0:
        return {"status": f"LP_PHASE2_STATUS_{res2.status}"}

    c = [Fr(float(x)).limit_denominator(10**6) for x in res2.x[: N2.shape[1]]]
    psi = [sum(b[k] * c[j] for j, b in enumerate(basis2)) for k in range(n)]

    # Exact Fraction verification of every condition
    if any(sum(a * q for a, q in zip(row, psi) if a) != 0 for row in eq_rows):
        return {"status": "ROUNDING_FAILED_EQ"}
    wvals = [sum(a * q for a, q in zip(row, psi) if a) for row in wrows]
    if min(wvals) < 0 or min(wvals[i] for i in keep_idx) <= 0:
        return {"status": "ROUNDING_FAILED_NEF"}

    psi_of = {r: psi[pos[r]] for r in active}
    zero_walls_off_s_on_x = [
        list(wall_list[i])
        for i in zero_idx
        if s not in wall_list[i] and sp not in wall_list[i] and ring.kappa(*wall_list[i]) != 0
    ]
    if zero_walls_off_s_on_x:
        return {"status": "NOT_ISOLATED_OFF_S_CURVE_FLOPS", "off_s_walls": zero_walls_off_s_on_x}

    div_vols: dict[int, Fr] = {}
    for rho in active:
        nbrs_r = [rho] + sorted(ring.link.get(frozenset([rho]), set()))
        dv = Fr(0)
        for i in nbrs_r:
            if not psi_of[i]:
                continue
            for j in nbrs_r:
                if not psi_of[j]:
                    continue
                kv = ring.kappa(rho, i, j)
                if kv:
                    dv += kv * psi_of[i] * psi_of[j]
        div_vols[rho] = dv / 2
    vol_x = sum(psi_of[rho] * div_vols[rho] for rho in active) / 3
    zero_or_neg_divs = sorted(r for r, dv in div_vols.items() if dv <= 0)
    if vol_x <= 0 or zero_or_neg_divs != sorted((s, sp)):
        return {
            "status": "FAIL_DIVISOR_POSITIVITY",
            "vol_X": str(vol_x),
            "zero_or_neg_divs": zero_or_neg_divs,
        }

    return {
        "status": "CERTIFIED",
        "s": s,
        "sp": sp,
        "cy3_meet_s": sorted(cy3_meet_s),
        "total_walls": len(wall_list),
        "zero_walls": len(zero_idx),
        "zero_walls_off_S_on_X": 0,
        "min_positive_wall": str(min(wvals[i] for i in keep_idx)),
        "vol_X": str(vol_x),
        "min_non_S_divisor_vol": str(min(dv for r, dv in div_vols.items() if r not in (s, sp))),
    }
