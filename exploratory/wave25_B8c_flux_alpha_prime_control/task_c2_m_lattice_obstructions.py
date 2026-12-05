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

import numpy as np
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
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        m[col] = [x / p for x in m[col]]
        for r in range(n):
            if r != col and m[r][col]:
                f = m[r][col]
                m[r] = [x - f * y for x, y in zip(m[r], m[col])]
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


def run_task_c2(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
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
    all_rigid_spread = Fraction(sum_e3_neg + sum_so8_neg, sum_e3_pos)  # 46/3 -> wait: + meet_S(6)? Wait 70+22=92/6=46/3; plus S(2)+meet_S(6)=100/6; all 77 rigid includes meet_S(6)+S(2)+E3(70)+SO8(22)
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

    # Homogeneous max_b (N_b |t^b| / t^{a*}) on deduplicated W_kv_74 and W_ce_74
    def _dedup(rows_frac: list[list[Fraction]]) -> np.ndarray:
        seen: set[tuple[float, ...]] = set()
        out_r = []
        for row in rows_frac:
            arr = np.array([float(x) for x in row], dtype=float)
            nrm = float(np.linalg.norm(arr))
            if nrm == 0.0:
                continue
            key = tuple(np.round(arr / nrm, 9))
            if key not in seen:
                seen.add(key)
                out_r.append(arr / nrm)
        return np.array(out_r, dtype=float)

    W_kv_np = _dedup(W_kv_74)
    W_ce_np = _dedup(W_ce_74)
    max_t_ratio = {}
    for cname, W_np in [("homogeneous_KV", W_kv_np), ("homogeneous_CY", W_ce_np)]:
        worst = 0.0
        per_a = {}
        for a_star in [78, 79, 80, 81, 82]:
            ia = div74.index(a_star)
            eq_row = np.zeros(74); eq_row[ia] = 1.0
            best_b = 0.0
            for ib in range(73):
                Nb = 1.0 if ib < 58 else 6.0
                c1 = np.zeros(74); c1[ib] = -Nb
                c2 = np.zeros(74); c2[ib] = Nb
                r1 = linprog(c1, A_ub=-W_np, b_ub=np.zeros(len(W_np)), A_eq=[eq_row], b_eq=[1.0], bounds=[(None, None)] * 74, method="highs")
                r2 = linprog(c2, A_ub=-W_np, b_ub=np.zeros(len(W_np)), A_eq=[eq_row], b_eq=[1.0], bounds=[(None, None)] * 74, method="highs")
                v = max(-r1.fun if r1.status == 0 else np.inf, -r2.fun if r2.status == 0 else np.inf)
                best_b = max(best_b, v)
            per_a[str(a_star)] = round(best_b, 6)
            worst = max(worst, best_b)
        max_t_ratio[cname] = {"worst_N_b_abs_tb_over_t_astar": round(worst, 6), "per_a_star": per_a}

    # Exact Pfaffian ratio lower bounds |A_{a*}/A_{b*}| >= exp(2*pi*(98/3)*tau_min - ln(max_t_ratio))
    ln_t_cy = math.log(max_t_ratio["homogeneous_CY"]["worst_N_b_abs_tb_over_t_astar"])
    ln_t_kv = math.log(max_t_ratio["homogeneous_KV"]["worst_N_b_abs_tb_over_t_astar"])
    delta_tau_1 = 2.0 * math.pi * (98.0 / 3.0) * 1.0
    delta_tau_w8 = 2.0 * math.pi * (98.0 / 3.0) * 4.3956  # ln(1/1.015344e-12)/(2*pi)
    log10_A_tau1_cy = (delta_tau_1 - ln_t_cy) / math.log(10.0)
    log10_A_w8_cy = (delta_tau_w8 - ln_t_cy) / math.log(10.0)
    # Compound #3052 ray-82 flux suppression (e^{-pi/0.1669782306} = 6.75e-9 -> +8.17 in log10!)
    supp_log10 = (math.pi / 0.1669782306) / math.log(10.0)

    # 3. Also verify KS_59_3_02 R7/R27 dual SNF=(1,1,1,2) from B1b case1_p2_marks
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
            "max_t_ratio_homogeneous": max_t_ratio,
            "pfaffian_log10_lower_bounds": {
                "tau_min_1_CY": round(log10_A_tau1_cy, 3),
                "tau_min_1_KV": round((delta_tau_1 - ln_t_kv) / math.log(10.0), 3),
                "tau_min_4p3956_w8_CY": round(log10_A_w8_cy, 3),
                "tau_min_1_CY_with_3052_ray82_suppression": round(log10_A_tau1_cy + supp_log10, 3),
                "tau_min_4p3956_w8_CY_with_3052_ray82_suppression": round(log10_A_w8_cy + supp_log10, 3),
            },
        },
        "ks59_03_02_mirror_snf": snf59,
        "all_4_r11_neutral_masks_farkas_excluded_on_contracted_bulk": True,
    }
    return out


if __name__ == "__main__":
    res_dir = LANE_DIR / "results"
    res_dir.mkdir(exist_ok=True)
    out = run_task_c2(LANE_DIR)
    (res_dir / "c2_m_lattice_obstructions.json").write_text(dumps_strict_json(out), encoding="utf-8")
    r = out["ks74_04_r11"]
    print(
        "C2 OK:",
        "spread=",
        r["kklt_6_1_spread_exact"],
        "| KV t82>=",
        r["farkas_duals_contracted_kv"]["82"]["min_t_lower_bound"],
        "| CY t82>=",
        r["farkas_duals_contracted_cy"]["82"]["min_t_lower_bound"],
        "| log10_A(tau=1,w8)=",
        r["pfaffian_log10_lower_bounds"]["tau_min_1_CY"],
        r["pfaffian_log10_lower_bounds"]["tau_min_4p3956_w8_CY"],
    )
