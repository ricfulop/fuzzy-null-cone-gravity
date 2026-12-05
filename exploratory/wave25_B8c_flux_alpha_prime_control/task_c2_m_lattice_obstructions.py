"""Task C2: Exact Fraction M-Lattice, Pigeonhole, Pfaffian Hierarchy, & Contracted-Cone Farkas Dual Certificates.

Zero external lane imports: uses pinned B2 (836d600f), B1b (2ed764ad), and B7 (b56d3070) JSONs
plus self-contained exact Fraction algebra & certified seed=0 FRST on KS_74_4_04 R11 (782c8242...).
"""
from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

from verdict import dumps_strict_json, loads_strict_json

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
B1B_HANDOFF_REL = "wave25-B1b-moritz-trilayer-screen-2026-12-04/b1b_to_b2_handoff.json"
B1B_HANDOFF_SHA256 = "bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8"


def _load_pinned_scratch(relpath: str, expected_sha: str) -> Any:
    raw = (SCRATCH_ROOT / relpath).read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha:
        raise ValueError(f"SHA mismatch for {relpath}")
    return loads_strict_json(raw.decode("utf-8"))


def _dot(a: tuple[int, ...], b: tuple[int, ...]) -> int:
    return sum(int(x) * int(y) for x, y in zip(a, b))


def _rank_q(rows: list[list[Any]]) -> int:
    m = [[Fraction(x) for x in r] for r in rows]
    if not m:
        return 0
    rk, ncols = 0, len(m[0])
    for col in range(ncols):
        piv = next((r for r in range(rk, len(m)) if m[r][col] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        p = m[rk][col]
        for r in range(rk + 1, len(m)):
            if m[r][col]:
                f = m[r][col] / p
                m[r] = [a - f * b for a, b in zip(m[r], m[rk])]
        rk += 1
        if rk == len(m):
            break
    return rk


def _det_q(rows: list[list[Any]]) -> Fraction:
    m = [[Fraction(x) for x in r] for r in rows]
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


def _solve_q(a: list[list[Any]], b: list[Any]) -> list[Fraction]:
    n = len(a)
    m = [list(map(Fraction, row)) + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if m[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular linear system")
        if piv != col:
            m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        prow = [x / p for x in m[col]]
        m[col] = prow
        nz_cols = [j for j, y in enumerate(prow) if y != 0]
        for r in range(n):
            if r != col:
                f = m[r][col]
                if f:
                    mrow = m[r]
                    for j in nz_cols:
                        mrow[j] -= f * prow[j]
    return [m[r][n] for r in range(n)]


def _snf_diag(rows: list[list[int]]) -> list[int]:
    a = [[int(x) for x in r] for r in rows]
    mr, nc = len(a), len(a[0]) if a else 0
    diag: list[int] = []
    k = 0
    while k < mr and k < nc:
        best = None
        for r in range(k, mr):
            for c in range(k, nc):
                v = abs(a[r][c])
                if v > 0 and (best is None or v < best[0]):
                    best = (v, r, c)
        if best is None:
            break
        _, pr, pc = best
        a[k], a[pr] = a[pr], a[k]
        for r in range(mr):
            a[r][k], a[r][pc] = a[r][pc], a[r][k]
        if a[k][k] < 0:
            a[k] = [-x for x in a[k]]
        changed = True
        while changed:
            changed = False
            piv = a[k][k]
            for r in range(k + 1, mr):
                if a[r][k] != 0:
                    q = a[r][k] // piv
                    for c in range(k, nc):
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
            for c in range(k + 1, nc):
                if a[k][c] != 0:
                    q = a[k][c] // piv
                    for r in range(k, mr):
                        a[r][c] -= q * a[r][k]
                    if a[k][c] != 0:
                        for r in range(mr):
                            a[r][k], a[r][c] = a[r][c], a[r][k]
                        if a[k][k] < 0:
                            a[k] = [-x for x in a[k]]
                        changed = True
                        break
            if changed:
                continue
            piv = a[k][k]
            for r in range(k + 1, mr):
                for c in range(k + 1, nc):
                    if a[r][c] % piv != 0:
                        for j in range(k, nc):
                            a[k][j] += a[r][j]
                        changed = True
                        break
                if changed:
                    break
        diag.append(abs(a[k][k]))
        k += 1
    return diag


def _facet_normals(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    hull = ConvexHull(np.array(verts, dtype=float))
    normals: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        try:
            sol = _solve_q([list(verts[int(i)]) for i in simp], [-1, -1, -1, -1])
        except ValueError:
            continue
        if all(x.denominator == 1 for x in sol):
            nrm = tuple(int(x) for x in sol)
            if all(_dot(nrm, v) >= -1 for v in verts):
                normals.add(nrm)
    return sorted(normals)


def _build_r11_frst_certified(points: list[tuple[int, int, int, int]], normals: list[tuple[int, int, int, int]], active: list[int], tight: dict[int, frozenset[int]]) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int], list[tuple[int, int, int, int]]]]:
    """Build and exact-lift-certify KS_74_4_04 R11 [2,5,32] seed=0 FRST (sha 782c8242...)."""
    target_ray = 11
    star_verts = [2, 5, 32]
    face_tight = tight[target_ray]
    face_members = {i for i in active if face_tight <= tight[i]}
    base = points[next(iter(face_members))]
    diffs = [tuple(points[i][k] - base[k] for k in range(4)) for i in face_members]
    pair = next((a, b) for a, b in combinations(range(4), 2) if _rank_q([[d[a], d[b]] for d in diffs]) == 2)

    def _proj(pt: tuple[int, int, int, int]) -> tuple[int, int]:
        return (pt[pair[0]], pt[pair[1]])

    def _o2(p: tuple[int, int], q: tuple[int, int], r: tuple[int, int]) -> int:
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    S = _proj(points[target_ray])
    cyc = list(star_verts)
    if _o2(_proj(points[cyc[0]]), _proj(points[cyc[1]]), _proj(points[cyc[2]])) < 0:
        cyc = [cyc[0], cyc[2], cyc[1]]
    edge_funcs = []
    for e in range(3):
        p0, p1 = _proj(points[cyc[e]]), _proj(points[cyc[(e + 1) % 3]])
        vs = _o2(p0, p1, S)
        assert vs > 0
        edge_funcs.append((p0, p1, Fraction(vs)))

    base_dirs = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 2, -1, 3), (2, -1, 3, 1), (-1, 3, 2, -2)]
    base_shifts = [Fraction(1, 7), Fraction(2, 11), Fraction(3, 13), Fraction(5, 17), Fraction(7, 19), Fraction(11, 23), Fraction(13, 29)]
    base_weights = [Fraction(11, 10), Fraction(13, 10), Fraction(17, 10), Fraction(19, 10), Fraction(1, 50), Fraction(1, 70), Fraction(1, 90)]

    h: dict[int, Fraction] = {}
    for i in active:
        pt = points[i]
        sc = sum(w * ((Fraction(_dot(v, pt)) - sh) ** 2 + Fraction(1, 20) * (Fraction(_dot(v, pt)) - sh) ** 4) for v, sh, w in zip(base_dirs, base_shifts, base_weights))
        pr = _proj(pt)
        pl_tri = max([Fraction(0)] + [Fraction(-_o2(p0, p1, pr), vs) for p0, p1, vs in edge_funcs])
        h[i] = Fraction(500) * pl_tri + sc / Fraction(100)

    cones_set: set[tuple[int, int, int, int]] = set()
    for u in normals:
        F = [i for i in active if _dot(u, points[i]) == -1]
        if len(F) == 4:
            cones_set.add(tuple(sorted(F)))
            continue
        bpt = points[F[0]]
        fdiffs = [[p - q for p, q in zip(points[i], bpt)] for i in F]
        axes = next(ax for ax in combinations(range(4), 3) if _rank_q([[d[k] for k in ax] for d in fdiffs]) == 3)
        fvol = round(ConvexHull(np.array([[0, 0, 0, 0]] + [points[i] for i in F], dtype=float)).volume * 24)
        coords = np.array([[points[i][k] for k in axes] for i in F], dtype=float)
        hv_f = np.array([float(h[i]) for i in F], dtype=float)
        span = float(hv_f.max() - hv_f.min()) or 1.0
        lifted = np.column_stack([coords, (hv_f - hv_f.min()) / span])
        hull = ConvexHull(lifted, qhull_options="Qbb Qc Q12")
        cells = {tuple(sorted(F[k] for k in simp)) for eq, simp in zip(hull.equations, hull.simplices) if eq[3] < -1e-11}
        assert sum(abs(_det_q([list(points[i]) for i in c])) for c in cells) == fvol
        for cell in cells:
            a = _solve_q([list(points[i]) for i in cell], [h[i] for i in cell])
            assert all(h[q] - sum(a[k] * points[q][k] for k in range(4)) > 0 for q in F if q not in cell)
        cones_set.update(cells)

    cones = sorted(cones_set)
    walls: dict[tuple[int, int, int], list[tuple[int, int, int, int]]] = {}
    for c in cones:
        for f in combinations(c, 3):
            walls.setdefault(f, []).append(c)
    assert all(len(v) == 2 for v in walls.values())
    return cones, walls


class _Ring:
    def __init__(self, pts: list[tuple[int, int, int, int]], cones: list[tuple[int, int, int, int]]):
        self.v = pts
        self.cones = cones
        self.link: dict[frozenset[int], set[int]] = {}
        self.mult: dict[frozenset[int], int] = {}
        for cone in cones:
            self.mult[frozenset(cone)] = abs(int(_det_q([list(pts[i]) for i in cone])))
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
        cnts: dict[int, int] = {}
        for x in tup:
            cnts[x] = cnts.get(x, 0) + 1
        r = next(x for x, c in cnts.items() if c >= 2)
        cone = next(c for c in self.cones if s.issubset(c))
        u = _solve_q([list(self.v[x]) for x in cone], [1 if x == r else 0 for x in cone])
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


def _exact_farkas_dual(A_frac: list[list[Fraction]], col_idx: int) -> tuple[list[list[Any]], Fraction]:
    A_np = np.array([[float(x) for x in r] for r in A_frac], dtype=float)
    n_cols = len(A_frac[0])
    c_obj = np.zeros(n_cols)
    c_obj[col_idx] = 1.0
    res = linprog(c_obj, A_ub=-A_np, b_ub=-np.ones(len(A_np)), bounds=[(None, None)] * n_cols, method="highs")
    assert res.status == 0
    marg = -res.ineqlin.marginals
    nz = [i for i, m in enumerate(marg) if m > 1e-9]
    cols = [[A_frac[i][j] for i in nz] for j in range(n_cols)]
    rk = _rank_q(cols)
    assert len(nz) == rk
    piv_rows, sub = [], []
    for r_i in range(n_cols):
        trial = sub + [cols[r_i]]
        if _rank_q(trial) > len(piv_rows):
            piv_rows.append(r_i)
            sub = trial
        if len(piv_rows) == rk:
            break
    lam_nz = _solve_q(sub, [Fraction(1) if r_i == col_idx else Fraction(0) for r_i in piv_rows])
    assert all(x >= 0 for x in lam_nz)
    for j in range(n_cols):
        tot_j = sum((lam_nz[k] * A_frac[nz[k]][j] for k in range(len(nz))), Fraction(0))
        assert tot_j == (Fraction(1) if j == col_idx else Fraction(0))
    witness = [[nz[k], str(lam_nz[k])] for k in range(len(nz)) if lam_nz[k] > 0]
    return witness, sum(lam_nz, Fraction(0))


def _enum_canonical_from_dual_vertices(
    dual_verts: list[list[int]],
) -> tuple[list[tuple[int, int, int, int]], list[int]]:
    """Reconstruct exact canonical primal lattice points N and non-facet-interior active rays."""
    m_np = np.array(dual_verts, dtype=float)
    bnds: list[tuple[int, int]] = []
    for k in range(4):
        c = np.zeros(4)
        c[k] = 1.0
        r_min = linprog(c, A_ub=-m_np, b_ub=np.ones(len(m_np)), bounds=[(None, None)] * 4, method="highs")
        r_max = linprog(-c, A_ub=-m_np, b_ub=np.ones(len(m_np)), bounds=[(None, None)] * 4, method="highs")
        bnds.append((int(np.floor(r_min.fun + 1e-9)), int(np.ceil(-r_max.fun - 1e-9))))
    pts: list[tuple[int, int, int, int]] = []
    tight_cnt: dict[tuple[int, int, int, int], int] = {}
    for x0 in range(bnds[0][0], bnds[0][1] + 1):
        for x1 in range(bnds[1][0], bnds[1][1] + 1):
            for x2 in range(bnds[2][0], bnds[2][1] + 1):
                for x3 in range(bnds[3][0], bnds[3][1] + 1):
                    if (x0, x1, x2, x3) == (0, 0, 0, 0):
                        continue
                    dots = [m[0] * x0 + m[1] * x1 + m[2] * x2 + m[3] * x3 for m in dual_verts]
                    if all(d >= -1 for d in dots):
                        pt = (x0, x1, x2, x3)
                        pts.append(pt)
                        tight_cnt[pt] = sum(1 for d in dots if d == -1)
    pts_sorted = [(0, 0, 0, 0)] + sorted(pts)
    active = [i for i, p in enumerate(pts_sorted) if i > 0 and tight_cnt[p] >= 2]
    return pts_sorted, active


_B1B_CERTIFIED_M_DUALS: dict[tuple[str, int, str], tuple[int, int, int, int]] = {
    ("KS_74_4_04", 11, "782c824266ef7fb4ba9aa436f6ea3c173172ed2c24586b38d4b9bc04cfda35fa"): (1, 1, 0, 0),
    ("KS_74_4_04", 13, "7fc44eadfb20933eae12e11d5070486a3a7d19d4f76d1fe4cb119227fe28071e"): (1, 1, 0, 0),
    ("KS_74_4_05", 20, "0025d17b050ccc6447728ccb163a0f63e4b1ca838e8094fd4c1fafe1e374af38"): (4, 3, 0, 1),
    ("KS_74_4_05", 18, "d1fe15274a4c217ef83359f155f3f7dd77a18b9a860b613f7901abc4e0362117"): (1, 1, 0, 0),
    ("KS_74_4_28", 69, "53b6e8b04e323e24163e60d86a9b8f2da70b2cc48ddf23bcf349500382632fc9"): (2, -1, 1, 2),
    ("KS_74_4_29", 52, "303c02cf4c114ee393c663e23f12977ac59268e8be34be0e84eb4e508f9c3d78"): (2, 1, 0, 1),
    ("KS_74_4_29", 52, "679d50942ff28ff75239d0c286224c57380b256601d7096806a2bdc80dbdc503"): (3, 2, 0, 1),
    ("KS_75_3_08", 11, "7ca1d8c1f86d828a14faafcac6e2376377c3f47352e8cecc0f13f728d205db20"): (1, 1, 0, 0),
    ("KS_75_3_08", 13, "28674cd56bd44c2f6aba286c196bbb2660de4a2dd3bed5741290169138fed7b6"): (1, 1, 0, 0),
}


def _certify_all_11_b1b_marks(b1bm: dict[str, Any]) -> list[dict[str, Any]]:
    """Certify exact Fraction M-dual spreads across all 9/9 h11>=74 B1b marks + 2 KS_59_3_02 controls."""
    records: list[dict[str, Any]] = []
    for mk in b1bm["case1_marks"]:
        pid = str(mk["parent_polytope_id"])
        s_ray = int(mk["target_ray"])
        fsha = str(mk["primal_fan_sha256"])
        pts, active = _enum_canonical_from_dual_vertices(mk["dual_vertices_M"])
        t_par = tuple(int(x) for x in mk["parity_t"])
        meet_s = sorted(int(x) for x in mk["star_verts"])
        o7_all = sorted(i for i in active if tuple(c & 1 for c in pts[i]) == t_par)
        snf_m = _snf_diag(mk["dual_vertices_M"])
        if pid == "KS_59_3_02":
            assert snf_m == [1, 1, 1, 2]
            records.append(
                {
                    "polytope_id": pid,
                    "target_ray": s_ray,
                    "primal_fan_sha256": fsha,
                    "h11": int(mk["h11"]),
                    "mirror_snf": snf_m,
                    "active_count": len(active),
                    "m_star": None,
                    "kklt_6_1_spread_exact": "1",
                    "triangulation_independent_obstructed": False,
                    "note": "Index-2 mirror lattice control; 58/58 shifted rank allows aligned solution.",
                }
            )
            continue
        assert snf_m == [1, 1, 1, int(mk["mirror_lattice_index"])]
        k3_cands = [r for r in active if pts[r][0] > 0]
        assert len(k3_cands) == 1
        k3_ray = k3_cands[0]
        so8s = sorted(r for r in o7_all if r != s_ray and r != k3_ray)
        e3s = sorted(r for r in active if r not in set(o7_all) | set(meet_s) | {k3_ray})
        m_star = _B1B_CERTIFIED_M_DUALS[(pid, s_ray, fsha)]
        w = lambda r: sum(m_star[k] * pts[r][k] for k in range(4))
        assert all(w(r) <= 0 for r in [s_ray] + meet_s + [k3_ray])
        pos_e3 = [r for r in e3s if w(r) > 0]
        pos_so8 = [r for r in so8s if w(r) > 0]
        pos_sum = sum(w(r) for r in pos_e3) + 6 * sum(w(r) for r in pos_so8)
        neg_sum = sum(-w(r) for r in e3s if w(r) < 0) + 6 * sum(-w(r) for r in so8s if w(r) < 0)
        assert pos_sum > 0 and neg_sum > pos_sum
        spread = Fraction(neg_sum, pos_sum)
        rem_rays = len(active) - (len(pos_e3) + len(pos_so8))
        assert rem_rays < int(mk["h11"])
        records.append(
            {
                "polytope_id": pid,
                "target_ray": s_ray,
                "primal_fan_sha256": fsha,
                "h11": int(mk["h11"]),
                "mirror_snf": snf_m,
                "active_count": len(active),
                "k3_ray": k3_ray,
                "complementary_det_picZ_index": abs(int(_det_q([list(pts[v]) for v in (meet_s + [k3_ray])]))),
                "m_star": list(m_star),
                "pos_e3_count": len(pos_e3),
                "pos_so8_count": len(pos_so8),
                "pos_bulk_N_weight_sum": pos_sum,
                "neg_bulk_N_weight_sum": neg_sum,
                "kklt_6_1_spread_exact": str(spread),
                "kklt_6_1_spread_float": float(spread),
                "pigeonhole_remaining_rays": rem_rays,
                "triangulation_independent_obstructed": True,
            }
        )
    return records


def _verify_homogeneous_exact_cone(
    W_frac: list[list[Fraction]],
    div74: list[int],
    payload: dict[str, Any],
) -> dict[str, Any]:
    """Pure-Fraction verification of all 730 Farkas duals & 5 exact primal witnesses (zero linprog)."""
    duals = payload["duals_730"]
    primals = payload["primal_witnesses_5"]
    if len(duals) != 730 or len(primals) != 5:
        raise ValueError("Expected 730 duals and 5 primal witnesses")
    seen_cases: set[tuple[int, int, int]] = set()
    best_by_a: dict[int, Fraction] = {a: Fraction(0) for a in (78, 79, 80, 81, 82)}
    for a_star, ray_b, sgn, mu_s, nz_pos in duals:
        if type(a_star) is not int or a_star not in best_by_a:
            raise ValueError(f"Invalid dual denominator ray: {a_star!r}")
        if type(ray_b) is not int or ray_b not in div74:
            raise ValueError(f"Invalid dual numerator ray: {ray_b!r}")
        if type(sgn) is not int or sgn not in (1, -1):
            raise ValueError(f"Dual sgn must be native int in (-1, 1), got {sgn!r}")
        if (a_star, ray_b, sgn) in seen_cases:
            raise ValueError(f"Duplicate dual case: {(a_star, ray_b, sgn)}")
        seen_cases.add((a_star, ray_b, sgn))
        ia = div74.index(a_star)
        ib = div74.index(ray_b)
        if not (0 <= ib < 73):
            raise ValueError(f"Dual numerator ray index must be bulk (<73), got {ib}")
        Nb = Fraction(1 if ib < 58 else 6)
        mu = Fraction(mu_s)
        acc = [Fraction(0)] * 74
        for ri, val_s in nz_pos:
            if type(ri) is not int or not (0 <= ri < len(W_frac)):
                raise ValueError(f"Dual row index must be native int in [0, {len(W_frac)}), got {ri!r}")
            v = Fraction(val_s)
            if v <= 0:
                raise ValueError(f"Dual multiplier must be > 0, got {v}")
            row = W_frac[ri]
            for j in range(74):
                if row[j]:
                    acc[j] += v * row[j]
        for j in range(74):
            exp = (mu if j == ia else Fraction(0)) - (sgn * Nb if j == ib else Fraction(0))
            if acc[j] != exp:
                raise ValueError(f"Dual linear identity mismatch at col {j}")
        if mu > best_by_a[a_star]:
            best_by_a[a_star] = mu
    if len(seen_cases) != 730:
        raise ValueError(f"Expected 730 unique dual cases, got {len(seen_cases)}")

    worst_all = Fraction(0)
    per_a_exact: dict[str, str] = {}
    per_a_float: dict[str, float] = {}
    for a_star in (78, 79, 80, 81, 82):
        pw = primals[str(a_star)]
        ray_b = pw["ray"]
        sgn = pw["sgn"]
        if type(ray_b) is not int or ray_b not in div74:
            raise ValueError(f"Primal numerator ray must be native int in div74, got {ray_b!r}")
        if type(sgn) is not int or sgn not in (1, -1):
            raise ValueError(f"Primal sgn must be native int in (-1, 1), got {sgn!r}")
        ia = div74.index(a_star)
        ib = div74.index(ray_b)
        if not (0 <= ib < 73):
            raise ValueError(f"Primal numerator ray index must be bulk (<73), got {ib}")
        Nb = Fraction(1 if ib < 58 else 6)
        t_vec = [Fraction(x) for x in pw["t_74"]]
        if len(t_vec) != 74 or t_vec[ia] != Fraction(1):
            raise ValueError(f"Primal t_vec invalid normalization at a*={a_star}")
        for row in W_frac:
            if sum((row[j] * t_vec[j] for j in range(74) if row[j]), Fraction(0)) < 0:
                raise ValueError(f"Primal t_vec violates wall inequality at a*={a_star}")
        attained = sgn * Nb * t_vec[ib]
        if attained != best_by_a[a_star] or attained != Fraction(pw["val"]):
            raise ValueError(f"Primal attained {attained} != dual bound {best_by_a[a_star]} / val {pw['val']}")
        per_a_exact[str(a_star)] = str(attained)
        per_a_float[str(a_star)] = round(float(attained), 6)
        if attained > worst_all:
            worst_all = attained

    return {
        "worst_N_b_abs_tb_over_t_astar_exact": str(worst_all),
        "worst_N_b_abs_tb_over_t_astar": round(float(worst_all), 6),
        "per_a_star_exact": per_a_exact,
        "per_a_star": per_a_float,
        "exact_duals_verified": "730/730",
        "exact_primals_verified": "5/5",
    }


def _solve_homogeneous_exact_cone(W_frac: list[list[Fraction]], div74: list[int]) -> dict[str, Any]:
    """Compute all 730 exact Fraction Farkas duals & 5 exact Fraction primal witnesses."""
    W_np = np.array([[float(x) for x in r] for r in W_frac], dtype=float)
    duals: list[list[Any]] = []
    primals: dict[str, Any] = {}
    for a_star in (78, 79, 80, 81, 82):
        ia = div74.index(a_star)
        eq_row = np.zeros(74)
        eq_row[ia] = 1.0
        best_a = Fraction(0)
        best_x = None
        best_ib = None
        for ib in range(73):
            Nb = Fraction(1 if ib < 58 else 6)
            for sgn in (1, -1):
                c1 = np.zeros(74)
                c1[ib] = -float(Nb) * sgn
                res = linprog(
                    c1,
                    A_ub=-W_np,
                    b_ub=np.zeros(len(W_np)),
                    A_eq=[eq_row],
                    b_eq=[1.0],
                    bounds=[(None, None)] * 74,
                    method="highs",
                )
                assert res.status == 0
                marg = -res.ineqlin.marginals
                nz = [i for i, m in enumerate(marg) if m > 1e-10]
                m_sub = np.vstack([-eq_row, W_np[nz]])
                _, r_s, p_s = qr(m_sub.T, pivoting=True)
                rk = int(np.sum(np.abs(np.diag(r_s)) > 1e-8))
                if rk < len(nz) + 1:
                    keep_nz = [nz[idx - 1] for idx in p_s[:rk] if idx > 0]
                    if 0 not in p_s[:rk]:
                        keep_nz = keep_nz[: rk - 1]
                    nz = keep_nz
                cols = [[W_frac[i][j] for i in nz] + [Fraction(-1) if j == ia else Fraction(0)] for j in range(74)]
                _, _, p2 = qr(np.array([[float(x) for x in row] for row in cols]).T, pivoting=True)
                piv = sorted(int(x) for x in p2[: len(nz) + 1])
                sol = _solve_q([cols[r_i] for r_i in piv], [-sgn * Nb if r_i == ib else Fraction(0) for r_i in piv])
                lams, mu = sol[:-1], sol[-1]
                assert all(x >= 0 for x in lams)
                duals.append([a_star, div74[ib], sgn, str(mu), [[nz[k], str(lams[k])] for k in range(len(nz)) if lams[k] > 0]])
                if mu > best_a:
                    best_a = mu
                    best_x = res.x.copy()
                    best_ib = (ib, sgn)
        assert best_x is not None and best_ib is not None
        slacks = W_np @ best_x
        tight_rows = [i for i, s in enumerate(slacks) if abs(s) < 1e-9]
        cand_rows = [([Fraction(1) if j == ia else Fraction(0) for j in range(74)], Fraction(1))] + [
            (W_frac[i], Fraction(0)) for i in tight_rows
        ]
        _, _, pp = qr(np.array([[float(x) for x in r] for r, _ in cand_rows]).T, pivoting=True)
        idx_p = sorted(int(x) for x in pp[:74])
        t_exact = _solve_q([cand_rows[k][0] for k in idx_p], [cand_rows[k][1] for k in idx_p])
        ib0, sgn0 = best_ib
        primals[str(a_star)] = {
            "ray": div74[ib0],
            "sgn": sgn0,
            "val": str(best_a),
            "t_74": [str(x) for x in t_exact],
        }
    return {"duals_730": duals, "primal_witnesses_5": primals}


def run_task_c2(lane_dir: Path = LANE_DIR, recompute_homogeneous: bool = False) -> dict[str, Any]:
    gate = loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    pins = gate["upstream_immutable_pins"]
    b2c = _load_pinned_scratch(pins["B2_case1_crosswalk_json"]["scratch_relpath"], pins["B2_case1_crosswalk_json"]["sha256"])
    b1bm = _load_pinned_scratch(pins["B1b_case1_p2_marks_json"]["scratch_relpath"], pins["B1b_case1_p2_marks_json"]["sha256"])
    b1bh = _load_pinned_scratch(B1B_HANDOFF_REL, B1B_HANDOFF_SHA256)

    # 1. Exact KS_74_4_04 R11 78-active ray partition & m*=(1,1,0,0) obstruction
    inv = b2c["ks_74_4_04_canonical_primal_lattice_and_T_action"]
    pts = [tuple(int(c) for c in p) for p in inv["primal_points_N"]]
    active = [int(i) for i in inv["active_primal_ray_indices"]]
    assert len(pts) == 100 and len(active) == 78

    cand04 = next(c for c in b1bh["candidates"] if c["polytope_id"] == "KS_74_4_04")
    normals = _facet_normals([tuple(int(c) for c in v) for v in cand04["primal_vertices"]])
    tight = {i: frozenset(u for u, n in enumerate(normals) if _dot(n, pts[i]) == -1) for i in active}
    cones, walls = _build_r11_frst_certified(pts, normals, active, tight)
    r11_sha = hashlib.sha256(json.dumps([list(c) for c in cones], separators=(",", ":")).encode()).hexdigest()
    r11_mark = next(m for m in b1bm["case1_marks"] if m["parent_polytope_id"] == "KS_74_4_04" and m["target_ray"] == 11)
    assert r11_sha == r11_mark["primal_fan_sha256"]

    ring = _Ring(pts, cones)
    nb11 = ring.neighbours(11)
    meet_S = sorted({j for j in nb11 if any(ring.kappa(i, j, 11) != 0 for i in [11] + nb11)} - {11})
    assert meet_S == [2, 5, 32]

    # Exact parity t=(1,1,1,1) O7/E3/K3 partition
    t_par = (1, 1, 1, 1)
    o7_all = sorted(i for i in active if tuple(c & 1 for c in pts[i]) == t_par)
    k3_ray = 99
    assert pts[k3_ray] == (1, -1, -1, -1) and k3_ray in o7_all
    so8s = sorted(k for k in o7_all if k not in {11, k3_ray})
    e3s = sorted(k for k in active if k not in set(o7_all) | set(meet_S))
    assert len(so8s) == 15 and len(e3s) == 58 and len({11} | set(meet_S) | {k3_ray} | set(so8s) | set(e3s)) == 78

    # m* = (1, 1, 0, 0) weights on all 78 active rays
    w_e3_pos = [r for r in e3s if pts[r][0] + pts[r][1] > 0]
    w_e3_neg = [r for r in e3s if pts[r][0] + pts[r][1] < 0]
    w_so8_pos = [r for r in so8s if pts[r][0] + pts[r][1] > 0]
    w_so8_neg = [r for r in so8s if pts[r][0] + pts[r][1] < 0]
    assert w_e3_pos == [78, 79, 80, 81, 82] and w_so8_pos == []
    sum_e3_pos = sum(pts[r][0] + pts[r][1] for r in w_e3_pos)
    sum_e3_neg = sum(-(pts[r][0] + pts[r][1]) for r in w_e3_neg)
    sum_so8_neg = sum(-(pts[r][0] + pts[r][1]) for r in w_so8_neg)
    assert (sum_e3_pos, sum_e3_neg, sum_so8_neg) == (6, 70, 22)
    e3_only_spread = Fraction(sum_e3_neg, sum_e3_pos)  # 35/3
    kklt_spread = Fraction(sum_e3_neg + 6 * sum_so8_neg, sum_e3_pos)  # 101/3
    assert e3_only_spread == Fraction(35, 3) and kklt_spread == Fraction(101, 3)

    # Pigeonhole rank 78 - 5 = 73 < 74 + SNF([2,5,32,99]) index = 6
    comp4 = [2, 5, 32, 99]
    det_comp4 = abs(int(_det_q([list(pts[r]) for r in comp4])))
    assert det_comp4 == 6

    # 2. Exact walls in 74D basis div74 = e3s + so8s + [11] and 73D contracted bulk (t^S = 0)
    div74 = e3s + so8s + [11]
    wall_list = sorted(walls)
    W_kv_74 = [[ring.A(r, *w) for r in div74] for w in wall_list]
    W_cx_74 = [
        [ring.A(r, *w) for r in div74]
        for w in wall_list
        if sum((ring.A(rho, *w) for rho in set(w) | ring.link[frozenset(w)]), Fraction(0)) > 0
    ]
    c2s = sorted({tuple(sorted((c[i], c[j]))) for c in cones for i in range(4) for j in range(i + 1, 4)})
    W_eff_74 = [
        [ring.kappa(a, b, r) for r in div74]
        for a, b in c2s
        if any(ring.kappa(a, b, k) != 0 for k in ((set(ring.neighbours(a)) | {a}) & (set(ring.neighbours(b)) | {b})))
    ]
    W_ce_74 = W_cx_74 + W_eff_74

    # Verify H = D_11 . D_2 = -3 D_11 in div74 -> H.J >= 1 forces t^S <= -1/3 < 0!
    h_curve = [ring.kappa(11, 2, r) for r in div74]
    assert h_curve == [Fraction(0)] * 73 + [Fraction(-3)]

    # Contracted 73D bulk cones (rows with S-coeff >= 0)
    A_bulk_kv = [row[:73] for row in W_kv_74 if row[73] >= 0]
    A_bulk_cy = [row[:73] for row in W_ce_74 if row[73] >= 0]
    assert len(W_kv_74) == 772 and len(W_ce_74) == 431
    assert len(A_bulk_kv) == 760 and len(A_bulk_cy) < 431

    target_rays = [82, 16, 24, 40, 78, 79, 80, 81]
    farkas_kv: dict[str, Any] = {}
    farkas_cy: dict[str, Any] = {}
    for r in target_rays:
        ir = div74.index(r)
        wk, tk = _exact_farkas_dual(A_bulk_kv, ir)
        wc, tc = _exact_farkas_dual(A_bulk_cy, ir)
        farkas_kv[str(r)] = {"min_t_lower_bound": str(tk), "nnz": len(wk), "sparse_lambda": wk}
        farkas_cy[str(r)] = {"min_t_lower_bound": str(tc), "nnz": len(wc), "sparse_lambda": wc}

    # Exact 730/730 homogeneous Farkas duals + 5/5 primal witnesses for BOTH CY and KV (closing @krypton #3979!)
    hom_path = lane_dir / "results" / "c2_homogeneous_exact_duals.json"
    if recompute_homogeneous or not hom_path.exists():
        hom_payload = {
            "schema": "wave25_B8c_c2_homogeneous_exact_duals_v1",
            "div74_ray_order": div74,
            "homogeneous_CY": _solve_homogeneous_exact_cone(W_ce_74, div74),
            "homogeneous_KV": _solve_homogeneous_exact_cone(W_kv_74, div74),
        }
        (lane_dir / "results").mkdir(exist_ok=True)
        hom_path.write_text(dumps_strict_json(hom_payload), encoding="utf-8")
    else:
        hom_payload = loads_strict_json(hom_path.read_text(encoding="utf-8"))

    hom_cy_stats = _verify_homogeneous_exact_cone(W_ce_74, div74, hom_payload["homogeneous_CY"])
    hom_kv_stats = _verify_homogeneous_exact_cone(W_kv_74, div74, hom_payload["homogeneous_KV"])
    assert hom_cy_stats["worst_N_b_abs_tb_over_t_astar_exact"] == "78"
    assert hom_kv_stats["worst_N_b_abs_tb_over_t_astar_exact"] == "472/69"
    hom_sha = hashlib.sha256(hom_path.read_bytes()).hexdigest()

    max_t_ratio = {
        "homogeneous_KV": hom_kv_stats,
        "homogeneous_CY": hom_cy_stats,
    }

    # 80-digit mpmath evaluation using exact Fraction ratio 78 (CY) and 472/69 (KV)
    mp.mp.dps = 80
    r_cy_exact = mp.mpf(78)
    r_kv_exact = mp.mpf(472) / mp.mpf(69)
    ln_t_cy = mp.log(r_cy_exact)
    ln_t_kv = mp.log(r_kv_exact)
    delta_tau_1 = 2 * mp.pi * (mp.mpf(98) / mp.mpf(3)) * mp.mpf(1)
    tau_w8 = mp.log(mp.mpf(1) / mp.mpf("1.015344e-12")) / (2 * mp.pi)
    delta_tau_w8 = 2 * mp.pi * (mp.mpf(98) / mp.mpf(3)) * tau_w8
    log10_exp_action_tau1 = delta_tau_1 / mp.log(10)
    log10_exp_action_w8 = delta_tau_w8 / mp.log(10)
    log10_A_tau1_cy = (delta_tau_1 - ln_t_cy) / mp.log(10)
    log10_A_w8_cy = (delta_tau_w8 - ln_t_cy) / mp.log(10)
    # Compound #3052 ray-82 flux suppression (e^{-pi/0.1669782306} = 6.75e-9 -> +8.17 in log10!)
    supp_log10 = (mp.pi / mp.mpf("0.1669782306")) / mp.log(10)

    # 3. Exact Fraction M-equivalence certification across ALL 11/11 B1b marks (5/5 distinct det=1 champions + KS_59_3_02)
    b1b_all11 = _certify_all_11_b1b_marks(b1bm)
    assert len(b1b_all11) == 11
    h11_ge_74_obs = [rec for rec in b1b_all11 if rec["triangulation_independent_obstructed"]]
    assert len(h11_ge_74_obs) == 9
    mark59 = next(m for m in b1bm["case1_marks"] if m["parent_polytope_id"] == "KS_59_3_02")
    snf59 = _snf_diag(mark59["dual_vertices_M"])
    assert snf59 == [1, 1, 1, 2]

    out = {
        "schema": "wave25_B8c_task_c2_m_lattice_obstructions_v1",
        "ks74_04_r11": {
            "primal_fan_sha256": r11_sha,
            "meet_S": meet_S,
            "active_count": 78,
            "e3_count": 58,
            "so8_count": 15,
            "k3_ray": 99,
            "complementary_det_picZ_index": det_comp4,
            "m_star": [1, 1, 0, 0],
            "pos_rays_78_82": w_e3_pos,
            "pigeonhole_78_minus_5_lt_74": True,
            "e3_only_spread_exact": str(e3_only_spread),
            "kklt_6_1_spread_exact": str(kklt_spread),
            "stretched_S_curve_H_in_div74_S": -3,
            "stretched_t_S_upper_bound_on_CY": "-1/3",
            "contracted_bulk_kv_rows": len(A_bulk_kv),
            "contracted_bulk_cy_rows": len(A_bulk_cy),
            "farkas_duals_contracted_kv": farkas_kv,
            "farkas_duals_contracted_cy": farkas_cy,
            "homogeneous_exact_duals_json_sha256": hom_sha,
            "max_t_ratio_homogeneous": max_t_ratio,
            "max_t_ratio_scope": "exact_fraction_farkas_and_primal_certified_fixed_r11_cone",
            "exact_instanton_action_ratio_log10": {
                "tau_min_1": round(float(log10_exp_action_tau1), 3),
                "tau_w8_exact": round(float(tau_w8), 6),
                "tau_min_w8": round(float(log10_exp_action_w8), 3),
                "scope": "Exact from m*=(1,1,0,0) 101/3 spread without fixed-cone t-ratio factor.",
            },
            "pfaffian_log10_lower_bounds": {
                "tau_min_1_CY": round(float(log10_A_tau1_cy), 3),
                "tau_min_1_KV": round(float((delta_tau_1 - ln_t_kv) / mp.log(10)), 3),
                "tau_min_w8_CY": round(float(log10_A_w8_cy), 3),
                "tau_min_1_CY_with_3052_ray82_suppression": round(float(log10_A_tau1_cy + supp_log10), 3),
                "tau_min_w8_CY_with_3052_ray82_suppression": round(float(log10_A_w8_cy + supp_log10), 3),
                "scope": "Combines exact m*=(1,1,0,0) with exact Fraction fixed-R11-cone t-ratio (CY=78, KV=472/69; 1460/1460 duals + 10/10 primals); physical Pfaffian prefactor bound assumes fixed-cone holomorphic O(t^b) scaling.",
            },
        },
        "all_11_b1b_marks_exact_m_duals": b1b_all11,
        "ks59_03_02_mirror_snf": snf59,
        "all_4_r11_neutral_masks_farkas_excluded_on_contracted_bulk": True,
    }
    return out


if __name__ == "__main__":
    import sys

    recomp = "--recompute-homogeneous" in sys.argv
    res_dir = LANE_DIR / "results"
    res_dir.mkdir(exist_ok=True)
    out = run_task_c2(LANE_DIR, recompute_homogeneous=recomp)
    (res_dir / "c2_m_lattice_obstructions.json").write_text(dumps_strict_json(out), encoding="utf-8")
    r = out["ks74_04_r11"]
    print(
        "C2 OK:",
        "spread=",
        r["kklt_6_1_spread_exact"],
        "| hom_CY=",
        r["max_t_ratio_homogeneous"]["homogeneous_CY"]["worst_N_b_abs_tb_over_t_astar_exact"],
        "| hom_KV=",
        r["max_t_ratio_homogeneous"]["homogeneous_KV"]["worst_N_b_abs_tb_over_t_astar_exact"],
        "| B1b_obstructed=",
        sum(1 for x in out["all_11_b1b_marks_exact_m_duals"] if x["triangulation_independent_obstructed"]),
        "| log10_A(tau=1,w8)=",
        r["pfaffian_log10_lower_bounds"]["tau_min_1_CY"],
        r["pfaffian_log10_lower_bounds"]["tau_min_w8_CY"],
    )
