"""Clean-room Smith Normal Form (SNF), Z2 torsion, and dual-Mori geometry engine for B6."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import gcd
from typing import Any

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp


def _det4(rows: list[tuple[int, ...]] | list[list[int]]) -> int:
    a = [[Fraction(x) for x in r] for r in rows]
    sign = 1
    for i in range(4):
        piv = next((r for r in range(i, 4) if a[r][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        for r in range(i + 1, 4):
            fac = a[r][i] / a[i][i]
            if fac != 0:
                for c in range(i, 4):
                    a[r][c] -= fac * a[i][c]
    d = Fraction(sign)
    for i in range(4):
        d *= a[i][i]
    return int(d)


def _solve4(mat: list[list[int]], rhs: list[Fraction]) -> list[Fraction]:
    a = [[Fraction(mat[i][j]) for j in range(4)] + [rhs[i]] for i in range(4)]
    for i in range(4):
        piv = next((r for r in range(i, 4) if a[r][i] != 0), None)
        if piv is None:
            raise ValueError("singular 4x4 system")
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
        inv = Fraction(1) / a[i][i]
        for c in range(i, 5):
            a[i][c] *= inv
        for r in range(4):
            if r != i and a[r][i] != 0:
                fac = a[r][i]
                for c in range(i, 5):
                    a[r][c] -= fac * a[i][c]
    return [a[i][4] for i in range(4)]


def _nullspace_q(rows: list[list[int]], ncols: int) -> list[list[Fraction]]:
    a = [[Fraction(x) for x in r] for r in rows]
    m = len(a)
    pivs: list[tuple[int, int]] = []
    r0 = 0
    for c in range(ncols):
        if r0 >= m:
            break
        piv = next((r for r in range(r0, m) if a[r][c] != 0), None)
        if piv is None:
            continue
        a[r0], a[piv] = a[piv], a[r0]
        inv = Fraction(1) / a[r0][c]
        for k in range(c, ncols):
            a[r0][k] *= inv
        for r in range(m):
            if r != r0 and a[r][c] != 0:
                fac = a[r][c]
                for k in range(c, ncols):
                    a[r][k] -= fac * a[r0][k]
        pivs.append((r0, c))
        r0 += 1
    piv_cols = {c for _, c in pivs}
    basis: list[list[Fraction]] = []
    for free in range(ncols):
        if free in piv_cols:
            continue
        vec = [Fraction(0)] * ncols
        vec[free] = Fraction(1)
        for pr, pc in pivs:
            vec[pc] = -a[pr][free]
        basis.append(vec)
    return basis


def _rank_q(rows: list[list[int]]) -> int:
    if not rows:
        return 0
    ncols = len(rows[0])
    return ncols - len(_nullspace_q(rows, ncols))


def _dot(a: tuple[int, ...] | list[int], b: tuple[int, ...] | list[int]) -> int:
    return sum(int(x) * int(y) for x, y in zip(a, b))


def _primitive_int(vec: list[Fraction]) -> tuple[int, ...]:
    lcm_d = 1
    for v in vec:
        d = v.denominator
        lcm_d = lcm_d * d // gcd(lcm_d, d)
    ints = [int(v * lcm_d) for v in vec]
    g = 0
    for x in ints:
        g = gcd(g, abs(x))
    if g > 1:
        ints = [x // g for x in ints]
    return tuple(ints)


def _facet_normals(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    normals: set[tuple[int, int, int, int]] = set()
    for quad in combinations(range(len(verts)), 4):
        sub = [verts[i] for i in quad]
        p0 = sub[0]
        diffs = [[sub[k][j] - p0[j] for j in range(4)] for k in range(1, 4)]
        ns = _nullspace_q(diffs, 4)
        if len(ns) != 1:
            continue
        u = _primitive_int(ns[0])
        vals = [_dot(u, v) for v in verts]
        if all(x >= -1 for x in vals) and min(vals) == -1 and sum(1 for x in vals if x == -1) >= 4:
            normals.add(u)
            continue
        u_neg = tuple(-x for x in u)
        vals_n = [_dot(u_neg, v) for v in verts]
        if all(x >= -1 for x in vals_n) and min(vals_n) == -1 and sum(1 for x in vals_n if x == -1) >= 4:
            normals.add(u_neg)
    return sorted(normals)


def _enumerate_mirror_points(verts: list[tuple[int, int, int, int]], normals: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    # Note normals are primal vertices u in Delta^circ (u.x >= -1); mirror points in Delta
    # satisfy u.x >= -1 for all u in normals. Use bounding box of verts!
    bounds = [(min(v[k] for v in verts), max(v[k] for v in verts)) for k in range(4)]
    pts: list[tuple[int, int, int, int]] = []
    for x0 in range(bounds[0][0], bounds[0][1] + 1):
        for x1 in range(bounds[1][0], bounds[1][1] + 1):
            for x2 in range(bounds[2][0], bounds[2][1] + 1):
                for x3 in range(bounds[3][0], bounds[3][1] + 1):
                    p = (x0, x1, x2, x3)
                    if all(_dot(u, p) >= -1 for u in normals):
                        pts.append(p)
    pts.sort(key=lambda p: (p != (0, 0, 0, 0), p))
    return pts


def _triangulate_facet_exact(
    pts: list[tuple[int, int, int, int]], facet_rays: list[int], heights: dict[int, int]
) -> list[tuple[int, int, int, int]]:
    # All 4-subsets on the facet whose opposite side of hyperplane leaves all other points strictly above
    cones: list[tuple[int, int, int, int]] = []
    for quad in combinations(facet_rays, 4):
        sub = [pts[i] for i in quad]
        if _det4(sub) == 0:
            continue
        mat = [[sub[c][r] for c in range(4)] for r in range(4)]
        # Solve affine lift lambda_0 + ... -> w^T x = h(x) on cone (4 points in 3-affine facet: solve in R^4 directly)
        w = _solve4([[pts[i][j] for j in range(4)] for i in quad], [Fraction(heights[i]) for i in quad])
        ok = True
        for q in facet_rays:
            if q in quad:
                continue
            val = sum(w[j] * pts[q][j] for j in range(4))
            if val <= Fraction(heights[q]):
                ok = False
                break
        if ok:
            cones.append(tuple(sorted(quad)))
    return cones


def build_trilayer_mirror_geometry(
    dual_vertices_m: list[list[int]] | list[tuple[int, ...]],
    require_positive_p_samples: list[list[Fraction]] | None = None,
) -> dict[str, Any]:
    """Build exact SNF Z-basis mirror geometry, Z2 torsion invariants, and Mori cone."""
    verts = sorted({tuple(int(x) for x in v) for v in dual_vertices_m})
    normals = _facet_normals(verts)
    pts = _enumerate_mirror_points(verts, normals)
    pts_nz = [i for i, p in enumerate(pts) if p != (0, 0, 0, 0)]

    # Identify active rays (non-facet-interior nonzero points)
    tight = {i: frozenset(iu for iu, u in enumerate(normals) if _dot(u, pts[i]) == -1) for i in pts_nz}
    active = []
    facet_interior = []
    for i in pts_nz:
        if len(tight[i]) >= 2:
            active.append(i)
        else:
            facet_interior.append(i)

    # SNF torsion invariants on all nonzero points and on vertices
    V_pts = sp.Matrix([[pts[i][r] for i in pts_nz] for r in range(4)]).T
    S_pts, _, _ = smith_normal_decomp(V_pts)
    snf_points = [abs(int(S_pts[k, k])) for k in range(4)]

    V_verts = sp.Matrix([[v[r] for v in verts] for r in range(4)]).T
    S_verts, _, _ = smith_normal_decomp(V_verts)
    snf_verts = [abs(int(S_verts[k, k])) for k in range(4)]

    # SNF Z-basis on active rays
    V_act = sp.Matrix([[pts[i][r] for i in active] for r in range(4)])
    S_act, U_act, _ = smith_normal_decomp(V_act.T)
    snf_active = [abs(int(S_act[k, k])) for k in range(4)]
    mirror_lattice_index = 1
    for x in snf_active:
        mirror_lattice_index *= x
    d = len(active) - 4
    Q_sp = U_act[4:, :]
    B_sp = U_act.inv()[:, 4:]
    if Q_sp * V_act.T != sp.zeros(d, 4) or Q_sp * B_sp != sp.eye(d):
        raise ValueError("SNF dual Z-basis failed orthogonality")
    basis_matrix = [[int(B_sp[row, col]) for col in range(d)] for row in range(len(active))]

    # Search deterministic regular star triangulations until integral cubic & c2 are obtained
    # and (if supplied) all target p vectors lie strictly inside the Mori cone.
    import numpy as np

    rng = np.random.default_rng(20261204)
    facet_map = {iu: [i for i in active if iu in tight[i]] for iu in range(len(normals))}
    seen_phases: list[dict[str, Any]] = []
    seen_mori_keys: set[tuple[tuple[int, ...], ...]] = set()
    selected_phase: dict[str, Any] | None = None

    for trial in range(64):
        if trial == 0:
            heights = {
                i: sum(x * x for x in pts[i]) * 1009 + (i * 131 + i * i * 17) % 997
                for i in active
            }
        else:
            r_ints = rng.integers(1, 50000, size=len(active))
            heights = {i: int(v) for i, v in zip(active, r_ints)}

        cones = []
        tri_ok = True
        for iu in range(len(normals)):
            fc = _triangulate_facet_exact(pts, facet_map[iu], heights)
            if not fc:
                tri_ok = False
                break
            cones.extend(fc)
        if not tri_ok:
            continue
        used_rays = {r for c in cones for r in c}
        if used_rays != set(active):
            continue
        walls = {}
        for c in cones:
            for w in combinations(c, 3):
                walls.setdefault(w, []).append(c)
        if any(len(v) != 2 for v in walls.values()):
            continue

        ray_dets = {c: abs(_det4([pts[r] for r in c])) for c in cones}
        if any(dv == 0 for dv in ray_dets.values()):
            continue
        cache_amb: dict[tuple[int, ...], Fraction] = {}

        def _kappa_distinct(r1: int, r2: int, r3: int) -> Fraction:
            w_key = tuple(sorted((r1, r2, r3)))
            if w_key not in walls:
                return Fraction(0)
            c1, c2 = walls[w_key]
            a = next(x for x in c1 if x not in w_key)
            b = next(x for x in c2 if x not in w_key)
            total = Fraction(1, ray_dets[c1]) + Fraction(1, ray_dets[c2])
            for rk in (r1, r2, r3):
                others = [x for x in (r1, r2, r3) if x != rk]
                ns = _nullspace_q([list(pts[others[0]]), list(pts[others[1]])], 4)
                m_vec = next(v for v in ns if sum(v[j] * pts[rk][j] for j in range(4)) != 0)
                scale = Fraction(1) / sum(m_vec[j] * pts[rk][j] for j in range(4))
                m_vec = [v * scale for v in m_vec]
                ca = sum(m_vec[j] * pts[a][j] for j in range(4))
                cb = sum(m_vec[j] * pts[b][j] for j in range(4))
                total += (-ca) * Fraction(1, ray_dets[c1]) + (-cb) * Fraction(1, ray_dets[c2])
            return total

        def _kappa_amb(r1: int, r2: int, r3: int) -> Fraction:
            key = tuple(sorted((r1, r2, r3)))
            if key in cache_amb:
                return cache_amb[key]
            if len(set(key)) == 3:
                val = _kappa_distinct(*key)
                cache_amb[key] = val
                return val
            a, b, c = key
            rep = a if a == b else c
            rem = [x for i, x in enumerate(key) if i != (0 if a == b else 2)]
            other_set = sorted({x for x in rem if x != rep})
            if any(
                sum(pts[rep][k] * pts[ox][k] for k in range(4)) < 0
                and _rank_q([list(pts[rep]), list(pts[ox])]) == 1
                for ox in other_set
            ):
                cache_amb[key] = Fraction(0)
                return Fraction(0)
            ns = _nullspace_q([list(pts[x]) for x in other_set], 4) if other_set else [
                [Fraction(int(i == j)) for j in range(4)] for i in range(4)
            ]
            m_vec = next((v for v in ns if sum(v[j] * pts[rep][j] for j in range(4)) != 0), None)
            if m_vec is None:
                basis4 = [[Fraction(int(i == j)) for j in range(4)] for i in range(4)]
                m_vec = next(v for v in basis4 if sum(v[j] * pts[rep][j] for j in range(4)) != 0)
            scale = Fraction(1) / sum(m_vec[j] * pts[rep][j] for j in range(4))
            m_vec = [v * scale for v in m_vec]
            tot = Fraction(0)
            for r in active:
                if r == rep:
                    continue
                coeff = sum(m_vec[j] * pts[r][j] for j in range(4))
                if coeff == 0:
                    continue
                nxt = tuple(sorted((r, rem[0], rem[1])))
                if len(set(nxt)) == 3 and nxt not in walls:
                    continue
                tot += (-coeff) * _kappa_amb(*nxt)
            cache_amb[key] = tot
            return tot

        nz_cols = [
            [(active[row], basis_matrix[row][col]) for row in range(len(active)) if basis_matrix[row][col] != 0]
            for col in range(d)
        ]
        cubic = [[[0 for _ in range(d)] for _ in range(d)] for _ in range(d)]
        int_ok = True
        for i in range(d):
            for j in range(i, d):
                for k in range(j, d):
                    val = Fraction(0)
                    for ra, ba in nz_cols[i]:
                        for rb, bb in nz_cols[j]:
                            for rc, bc in nz_cols[k]:
                                val += ba * bb * bc * _kappa_amb(ra, rb, rc)
                    if val.denominator != 1:
                        int_ok = False
                        break
                    iv = int(val)
                    for p1, p2, p3 in {(i, j, k), (i, k, j), (j, i, k), (j, k, i), (k, i, j), (k, j, i)}:
                        cubic[p1][p2][p3] = iv
                if not int_ok:
                    break
            if not int_ok:
                break
        if not int_ok:
            continue

        def _c2_ray(r: int) -> Fraction:
            tot = Fraction(0)
            for ia, ra in enumerate(active):
                for rb in active[ia + 1 :]:
                    tot += _kappa_amb(r, ra, rb)
            return tot

        c2 = []
        for i in range(d):
            val = sum((ba * _c2_ray(ra) for ra, ba in nz_cols[i]), Fraction(0))
            if val.denominator != 1:
                int_ok = False
                break
            c2.append(int(val))
        if not int_ok:
            continue

        active_pos = {r: idx for idx, r in enumerate(active)}
        mori_set: set[tuple[int, ...]] = set()
        for w, pair_cones in walls.items():
            c1, c2_cone = pair_cones
            a = next(x for x in c1 if x not in w)
            b = next(x for x in c2_cone if x not in w)
            five = [a, w[0], w[1], w[2], b]
            rows4 = [[pts[r][row] for r in five] for row in range(4)]
            ns = _nullspace_q(rows4, 5)
            if len(ns) != 1:
                continue
            rel = _primitive_int(ns[0])
            if rel[0] < 0:
                rel = tuple(-x for x in rel)
            if rel[0] <= 0 or rel[4] <= 0:
                continue
            q_vec = [
                sum(rel[idx] * basis_matrix[active_pos[five[idx]]][col] for idx in range(5))
                for col in range(d)
            ]
            g = 0
            for v in q_vec:
                g = gcd(g, abs(v))
            if g > 1:
                q_vec = [v // g for v in q_vec]
            if any(q_vec):
                mori_set.add(tuple(q_vec))

        mori_sorted = tuple(sorted(mori_set))
        phase_rec = {
            "n_points_nonzero": len(pts_nz),
            "n_vertices": len(verts),
            "n_active_rays": len(active),
            "n_facet_interior_rays": len(facet_interior),
            "snf_points": snf_points,
            "snf_vertices": snf_verts,
            "snf_active": snf_active,
            "mirror_lattice_index": mirror_lattice_index,
            "all_points_fourth_coord_even": all(pts[i][3] % 2 == 0 for i in pts_nz),
            "frst_num_cones": len(cones),
            "cone_dets": sorted(ray_dets.values()),
            "triangulation_trial": trial,
            "cubic": cubic,
            "c2": c2,
            "mori_generators": [list(q) for q in mori_sorted],
        }
        if mori_sorted not in seen_mori_keys:
            seen_mori_keys.add(mori_sorted)
            seen_phases.append(phase_rec)

        if require_positive_p_samples is None:
            selected_phase = phase_rec
            break
        if all(
            all(sum(q[k] * p[k] for k in range(d)) > 0 for q in mori_sorted)
            for p in require_positive_p_samples
        ):
            selected_phase = phase_rec
            break

    if selected_phase is None:
        raise RuntimeError("No matching integral triangulation found within trial budget")
    selected_phase["distinct_integral_phases_observed"] = len(seen_phases)
    return selected_phase


def enumerate_effective_mori_curves(
    mori_generators: list[list[int]], max_deg: int = 3
) -> list[list[int]]:
    """Enumerate all nonzero nonnegative combinations sum c_i q_i with sum c_i <= max_deg."""
    k = len(mori_generators)
    d = len(mori_generators[0])
    seen: set[tuple[int, ...]] = set()

    def _rec(idx: int, rem: int, cur: list[int]) -> None:
        if idx == k:
            if any(x != 0 for x in cur):
                seen.add(tuple(cur))
            return
        g = mori_generators[idx]
        for c in range(rem + 1):
            _rec(idx + 1, rem - c, [cur[j] + c * g[j] for j in range(d)])

    _rec(0, max_deg, [0] * d)
    return [list(q) for q in sorted(seen)]


def exact_volume(cubic: list[list[list[int]]], p: list[Fraction]) -> Fraction:
    d = len(p)
    tot = Fraction(0)
    for a in range(d):
        for b in range(d):
            for c in range(d):
                k = cubic[a][b][c]
                if k != 0:
                    tot += Fraction(k) * p[a] * p[b] * p[c]
    return tot / 6


def exact_divisor_volumes(cubic: list[list[list[int]]], p: list[Fraction]) -> list[Fraction]:
    """Compute tau_a = (1/2) sum_{b,c} kappa_{abc} p^b p^c."""
    d = len(p)
    taus: list[Fraction] = []
    for a in range(d):
        val = Fraction(0)
        for b in range(d):
            for c in range(d):
                k = cubic[a][b][c]
                if k != 0:
                    val += Fraction(k) * p[b] * p[c]
        taus.append(val / 2)
    return taus
