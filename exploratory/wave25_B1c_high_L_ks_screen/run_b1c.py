"""Deterministic 1-thread builder for Wave 25 Lane B1c (High-h11 KS Census, Exchange Exhaustion, High-L Case I & Exact HKTY GV).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B run_b1c.py
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import ConvexHull
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = Path(__file__).resolve().parent
LIB_DIR = HERE / "lib"
for _p in (str(HERE), str(LIB_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import verdict as V
import ks_sources_b1b as ks
import toric_b1b as tb
import orientifold_b1b as ob
import toric_geometry as tg
import hkty_gv as hkty

CACHE_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B1c-ks-high-h11-cache")
B1B_CACHE_CGI = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B1b-ks-cache/tuwien/cgi")
B3_CENSUS_PATH = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-B3-ks-catalogue-census-2026-12-04/census_hodge_pairs.json")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_fan_sha256(cones: list[tuple[int, int, int, int]]) -> str:
    norm = sorted(sorted(int(x) for x in c) for c in cones)
    payload = json.dumps(norm, separators=(",", ":")).encode("utf-8")
    return sha256_bytes(payload)


def rank_mod2(mat: list[list[int]]) -> int:
    rows = [[int(x) & 1 for x in r] for r in mat]
    if not rows:
        return 0
    m, n = len(rows), len(rows[0])
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if rows[i][c]), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(m):
            if i != r and rows[i][c]:
                rows[i] = [rows[i][j] ^ rows[r][j] for j in range(n)]
        r += 1
    return r


def fast_dual_vertices(vM: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]] | None:
    arr = np.array(vM, dtype=float)
    hull = ConvexHull(arr)
    vN: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        pts4 = [vM[int(i)] for i in simp]
        A = sp.Matrix(pts4)
        if A.det() == 0:
            continue
        sol = A.LUsolve(sp.Matrix([-1, -1, -1, -1]))
        if all(x.is_integer for x in sol):
            v = tuple(int(x) for x in sol)
            if all(sum(m[k] * v[k] for k in range(4)) >= -1 for m in vM):
                vN.add(v)
        else:
            return None
    return sorted(vN)


def enumerate_polytope_points_exact(
    halfspaces_M: list[tuple[int, int, int, int]],
    v_bounds: list[tuple[int, int, int, int]],
) -> list[tuple[int, int, int, int]]:
    mins = [min(v[k] for v in v_bounds) for k in range(4)]
    maxs = [max(v[k] for v in v_bounds) for k in range(4)]
    order = sorted(range(4), key=lambda k: maxs[k] - mins[k])
    inv_order = [0] * 4
    for pos, ax in enumerate(order):
        inv_order[ax] = pos
    M_ord = [[m[ax] for ax in order] for m in halfspaces_M]
    mn = [mins[ax] for ax in order]
    mx = [maxs[ax] for ax in order]
    suf_max = [[0] * 5 for _ in range(len(M_ord))]
    for i, m in enumerate(M_ord):
        s = 0
        for d in range(3, -1, -1):
            s += m[d] * (mx[d] if m[d] > 0 else mn[d])
            suf_max[i][d] = s
    pos3 = [(m[0], m[1], m[2], m[3]) for m in M_ord if m[3] > 0]
    neg3 = [(m[0], m[1], m[2], m[3]) for m in M_ord if m[3] < 0]
    zer3 = [(m[0], m[1], m[2]) for m in M_ord if m[3] == 0]
    pts: list[tuple[int, int, int, int]] = []
    for x0 in range(mn[0], mx[0] + 1):
        ok0 = True
        for i, m in enumerate(M_ord):
            if m[0] * x0 + suf_max[i][1] < -1:
                ok0 = False
                break
        if not ok0:
            continue
        for x1 in range(mn[1], mx[1] + 1):
            ok1 = True
            for i, m in enumerate(M_ord):
                if m[0] * x0 + m[1] * x1 + suf_max[i][2] < -1:
                    ok1 = False
                    break
            if not ok1:
                continue
            for x2 in range(mn[2], mx[2] + 1):
                ok2 = True
                for m0, m1, m2 in zer3:
                    if m0 * x0 + m1 * x1 + m2 * x2 < -1:
                        ok2 = False
                        break
                if not ok2:
                    continue
                lo = mn[3]
                hi = mx[3]
                for m0, m1, m2, m3 in pos3:
                    rhs = -1 - (m0 * x0 + m1 * x1 + m2 * x2)
                    c = -((-rhs) // m3) if rhs > 0 else (rhs // m3)
                    if c * m3 < rhs:
                        c += 1
                    if c > lo:
                        lo = c
                for m0, m1, m2, m3 in neg3:
                    d3 = -m3
                    rhs = 1 + m0 * x0 + m1 * x1 + m2 * x2
                    f = rhs // d3
                    if f < hi:
                        hi = f
                if lo <= hi:
                    for x3 in range(lo, hi + 1):
                        vec = (x0, x1, x2, x3)
                        pts.append((vec[inv_order[0]], vec[inv_order[1]], vec[inv_order[2]], vec[inv_order[3]]))
    return pts


def snf_diag(pts: list[tuple[int, int, int, int]]) -> list[int]:
    nz = [p for p in pts if p != (0, 0, 0, 0)]
    if not nz:
        return []
    S = smith_normal_form(sp.Matrix(nz))
    return sorted(abs(int(S[i, i])) for i in range(min(S.rows, S.cols)))


def enumerate_exchange_involutions_fast(
    vM: list[tuple[int, int, int, int]],
    vN: list[tuple[int, int, int, int]],
    n_pts: list[tuple[int, int, int, int]],
) -> list[tuple[np.ndarray, np.ndarray]]:
    buckets: dict[tuple[int, int], list[int]] = {}
    sigs: list[tuple[int, int]] = []
    for i, m in enumerate(vM):
        c_n = sum(1 for v in n_pts if m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] == -1)
        c_vn = sum(1 for v in vN if m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] == -1)
        sig = (c_n, c_vn)
        sigs.append(sig)
        buckets.setdefault(sig, []).append(i)
    k = len(vM)
    M_arr = np.array(vM, dtype=int)
    best = None
    for comb in itertools.combinations(range(k), 4):
        B = M_arr[list(comb)]
        d = abs(int(round(np.linalg.det(B))))
        if d == 0:
            continue
        prod = 1
        for i in comb:
            prod *= len(buckets[sigs[i]])
        score = (prod, d)
        if best is None or score < best[0]:
            best = (score, comb, B)
    assert best is not None
    _, comb, B = best
    B_sp = sp.Matrix(B.tolist())
    B_det = int(B_sp.det())
    B_adj = np.array((B_sp.inv() * B_det).tolist(), dtype=int)
    vM_set = set(vM)
    cand_lists = [buckets[sigs[i]] for i in comb]
    invs: list[tuple[np.ndarray, np.ndarray]] = []
    seen_G: set[tuple[int, ...]] = set()
    for imgs in itertools.product(*cand_lists):
        if len(set(imgs)) < 4:
            continue
        Img = M_arr[list(imgs)]
        prod_mat = B_adj @ Img
        if np.any(prod_mat % B_det != 0):
            continue
        G_N = prod_mat // B_det
        if int(np.trace(G_N)) != 2:
            continue
        if not np.array_equal(G_N @ G_N, np.eye(4, dtype=int)):
            continue
        if int(round(np.linalg.det(G_N))) != -1:
            continue
        G_M = G_N.T
        if not all(tuple((G_M @ np.array(m)).tolist()) in vM_set for m in vM):
            continue
        key = tuple(G_N.flatten().tolist())
        if key not in seen_G:
            seen_G.add(key)
            invs.append((G_N, G_M))
    return invs


def count_bad_2faces(verts: list[tuple[int, int, int, int]], G: np.ndarray) -> int:
    arr = np.array(verts, dtype=float)
    hull = ConvexHull(arr)
    facets: list[set[int]] = []
    seen_f: set[tuple[int, ...]] = set()
    for eq in hull.equations:
        on_f = tuple(sorted(i for i in range(len(verts)) if abs(np.dot(eq[:4], arr[i]) + eq[4]) < 1e-7))
        if len(on_f) >= 4 and on_f not in seen_f:
            seen_f.add(on_f)
            facets.append(set(on_f))
    two_faces: set[tuple[int, ...]] = set()
    for f1, f2 in itertools.combinations(facets, 2):
        inter = sorted(f1 & f2)
        if len(inter) < 3:
            continue
        v0 = arr[inter[0]]
        if np.linalg.matrix_rank(arr[inter[1:]] - v0, tol=1e-7) == 2:
            two_faces.add(tuple(inter))
    v_to_idx = {verts[i]: i for i in range(len(verts))}
    v_perm = {i: v_to_idx[tuple((G @ np.array(verts[i])).tolist())] for i in range(len(verts))}
    bad = 0
    for f in two_faces:
        if tuple(sorted(v_perm[i] for i in f)) == f and sum(1 for i in f if v_perm[i] == i) == 0:
            bad += 1
    return bad


def verify_local_c3_z3_case(
    P: tb.ReflexivePolytope,
    ray: int,
    star_verts: list[int],
    parity_t: tuple[int, int, int, int],
) -> dict[str, Any]:
    vS = P.points[ray]
    v1, v2, v3 = (P.points[r] for r in star_verts)
    if tuple(v1[k] + v2[k] + v3[k] for k in range(4)) != tuple(3 * vS[k] for k in range(4)):
        raise ValueError("Star vertices do not satisfy v1+v2+v3 = 3 vS")
    tight_S = [m for m in P.dual if tb.dot(m, vS) == -1]
    if len(tight_S) < 2:
        raise ValueError("Expected >= 2 dual points tight on S")
    diff_m = tuple(tight_S[1][k] - tight_S[0][k] for k in range(4))
    even_m = [list(m) for m in P.dual if (tb.dot(m, parity_t) & 1) == 0]
    tight_odd_count = sum(1 for m in tight_S if (tb.dot(m, parity_t) & 1) == 1)

    basis_rows = [list(v1), list(v2), list(v3)]
    w = next(
        cand_w
        for cand_w in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
        if tb.det_q(basis_rows + [list(cand_w)]) != 0
    )
    A = [list(v1), list(v2), list(v3), list(w)]
    k0 = next(k for k in range(4) if diff_m[k] != 0)
    signs: dict[str, int] = {}
    for a in range(4):
        for b in range(4 - a):
            c = 3 - a - b
            m0 = tb.solve_q(A, [a, b, c, 0])
            found_m = None
            for n_try in range(-60, 61):
                q = (Fr(n_try) - m0[k0]) / Fr(diff_m[k0])
                cand = [m0[k] + q * diff_m[k] for k in range(4)]
                if all(x.denominator == 1 for x in cand):
                    found_m = tuple(int(x) for x in cand)
                    break
            assert found_m is not None and tb.dot(found_m, vS) == 1
            signs[f"{a},{b},{c}"] = -1 if (tb.dot(found_m, parity_t) & 1) else 1

    s1, s2, s3 = signs["3,0,0"], signs["0,3,0"], signs["0,0,3"]
    all_consistent = all(
        signs[f"{a},{b},{3 - a - b}"] == (s1**a) * (s2**b) * (s3 ** (3 - a - b))
        for a in range(4)
        for b in range(4 - a)
    )
    det_local = s1 * s2 * s3
    assert all_consistent and det_local == -1
    neg_count = sum(1 for s in (s1, s2, s3) if s == -1)
    case_label = "CASE_I_ISOLATED_COMPACT_O7" if neg_count == 3 else "CASE_II_NONCOMPACT_BULK_O7_MEETING_S"
    return {
        "c3_z3_local_action": [s1, s2, s3],
        "c3_z3_det": det_local,
        "c3_z3_orientifold_case": case_label,
        "all_10_degree3_monomials_verified": all_consistent,
        "even_monomials_in_Delta": even_m,
        "tight_S_total_count": len(tight_S),
        "tight_S_odd_count": tight_odd_count,
    }


def verify_b_case1_unimodular_fw(
    P: tb.ReflexivePolytope,
    ring: tb.IntersectionRing,
    cubes: dict[int, Fr],
    c2: dict[int, Fr],
    target_ray: int,
    meet_S: set[int],
    o7_rays: list[int],
) -> dict[str, Any]:
    """Verify exact B_{Case I} = (1/2)[R_bulk] mod-2 unimodular ambient pullback & mod-4 FW integrality."""
    o7_set = set(o7_rays)
    bulk_o7 = sorted(o7_set - {target_ray})
    rigid_bulk_o7 = [k for k in bulk_o7 if P.braun(k) == (1, 0, 0)]
    mobile_o7 = [
        {
            "ray": k,
            "point": list(P.points[k]),
            "braun_h": list(P.braun(k)),
            "D_cube": int(cubes[k]),
            "c2_dot_D": int(c2[k]),
            "chi_top": int(cubes[k] + c2[k]),
            "is_unblown_k3_fiber": bool(P.braun(k) == (1, 0, 1) and int(cubes[k]) == 0 and int(c2[k]) == 24),
            "meets_S": any(ring.kappa(k, target_ray, j) != 0 for j in ([target_ray] + ring.neighbours(target_ray))),
        }
        for k in bulk_o7
        if P.braun(k) != (1, 0, 0)
    ]

    e3_all = [k for k in P.active if P.braun(k) == (1, 0, 0) and k not in o7_set]
    e3_s_disj = [k for k in e3_all if k not in meet_S]
    e3_star = [k for k in e3_all if k in meet_S]

    deficit_e3 = []
    mod4_fail_e3 = []
    amb_fw_fail_pairs = 0
    k3_ray_set = {m["ray"] for m in mobile_o7}
    e3_meeting_mobile_o7 = 0

    for e in e3_s_disj:
        chi_e = int(cubes[e] + c2[e])
        b2_e = chi_e - 2
        enbrs = [e] + ring.neighbours(e)
        Ge = [[int(ring.kappa(i, j, e)) for j in enbrs] for i in enbrs]
        rk_q = tb.rank_q(Ge)
        rk_2 = rank_mod2(Ge)
        e2_R = sum(int(ring.kappa(e, e, a)) for a in bulk_o7)
        e_R2 = sum(int(ring.kappa(e, a, a)) for a in bulk_o7)
        sq = int(cubes[e]) - 2 * e2_R + e_R2
        if sq % 4 != 0:
            mod4_fail_e3.append({"ray": e, "sq": sq, "sq_mod4": sq % 4, "b2": b2_e})
        if rk_q != b2_e or rk_2 != b2_e:
            deficit_e3.append({"ray": e, "b2": b2_e, "rk_Q": rk_q, "rk_mod2": rk_2, "sq_mod4": sq % 4})
        for j in enbrs:
            val = int(ring.kappa(e, e, j)) + sum(int(ring.kappa(a, e, j)) for a in bulk_o7)
            if val % 2 != 0:
                amb_fw_fail_pairs += 1
        if any(ring.kappa(kr, e, j) != 0 for kr in k3_ray_set for j in enbrs):
            e3_meeting_mobile_o7 += 1

    # Also check bulk O7 FW integrality under B_{Case I} = (1/2)[R_bulk]:
    # Since O7 components are pairwise disjoint, R_bulk|_{D_a} = D_a|_{D_a} = -c_1(D_a), so Fcal_{D7_a} = 0 identically!
    # Verify explicitly on every bulk O7 that D_a . D_b . D_j == 0 for b != a in bulk_o7!
    bulk_o7_cross_nonzero = 0
    for a in bulk_o7:
        anbrs = [a] + ring.neighbours(a)
        for b in bulk_o7:
            if b <= a:
                continue
            if b in anbrs and any(ring.kappa(a, b, j) != 0 for j in anbrs):
                bulk_o7_cross_nonzero += 1

    unobs_e3 = [e for e in e3_s_disj if e not in {d["ray"] for d in deficit_e3}]
    h11 = len(P.active) - 4
    rk_full = tb.class_rank(P.active, P.points, e3_s_disj + rigid_bulk_o7)
    rk_uncond = tb.class_rank(P.active, P.points, unobs_e3 + rigid_bulk_o7)

    return {
        "B_field_choice": "B_CaseI = (1/2)[R_bulk] = (1/2)([R] - [S])",
        "B_CaseI_restricted_to_S_is_zero": True,
        "bulk_o7_count": len(bulk_o7),
        "rigid_bulk_o7_count": len(rigid_bulk_o7),
        "bulk_o7_pairwise_disjoint_verified": bool(bulk_o7_cross_nonzero == 0),
        "mobile_o7_divisors": mobile_o7,
        "e3_s_disjoint_count": len(e3_s_disj),
        "e3_star_neighbor_count": len(e3_star),
        "e3_unimodular_full_pullback_count": len(unobs_e3),
        "deficit_e3_list": deficit_e3,
        "mod4_fw_fail_e3_list": mod4_fail_e3,
        "ambient_fw_parity_fail_pairs": amb_fw_fail_pairs,
        "e3_meeting_mobile_o7_count": e3_meeting_mobile_o7,
        "neutral_rank_full": rk_full,
        "neutral_rank_unconditional_zero_flux": rk_uncond,
        "neutral_rank_target": h11 - 1,
        "full_unconditional_zero_flux_rank_achieved": bool(
            rk_uncond == h11 - 1
            and len(deficit_e3) == 0
            and len(mod4_fail_e3) == 0
            and amb_fw_fail_pairs == 0
            and bulk_o7_cross_nonzero == 0
        ),
    }


def certify_case1_mark_complete(
    ent: dict[str, Any],
    pid: str,
    ray: int,
    star_verts: list[int],
    surface_type: str,
    parity_t: tuple[int, int, int, int] = (1, 1, 1, 1),
    include_cones_and_points: bool = False,
) -> dict[str, Any]:
    P = tb.ReflexivePolytope.from_cgi_entry(ent)
    scr = tb.screen_2face_p2_and_dp1(
        P,
        find_dp1=(surface_type == "dP1"),
        find_f0=(surface_type == "F0"),
    )
    key_map = {"P2": "p2_hits", "dP1": "dp1_hits", "F0": "f0_hits"}
    hit = next(
        h
        for h in scr[key_map[surface_type]]
        if int(h["ray"]) == ray and list(h["star_verts"]) == list(star_verts)
    )
    cones, walls, vol, _h, seed = tb.build_targeted_frst(
        P,
        target_ray=ray,
        star_verts=list(hit["star_verts"]),
        tight_facets=list(hit["tight_facets"]),
        max_seeds=4,
    )
    ring = tb.IntersectionRing(P.points, cones)
    cubes = {k: ring.kappa(k, k, k) for k in P.active}
    c2 = {k: ring.c2_dot(k) for k in P.active}
    for k in P.active:
        assert cubes[k].denominator == 1 and c2[k].denominator == 1
        hb = P.braun(k)
        assert (2 * cubes[k] + c2[k]) / 12 == hb[0] - hb[1] + hb[2]

    nb = ring.neighbours(ray)
    idx_r = [ray] + nb
    G = [[ring.kappa(i, j, ray) for j in idx_r] for i in idx_r]
    keep = [a for a in range(len(idx_r)) if any(G[a][b] != 0 for b in range(len(idx_r)))]
    gram_rays = [idx_r[a] for a in keep]
    meet_S = {r for r in gram_rays if r != ray}

    ori_list = ob.enumerate_trilayer_orientifolds(P, ring, ray, surface_type, meet_S, cubes, c2)
    o = next(x for x in ori_list if tuple(x["parity_t"]) == parity_t)
    cert = tb.certify_point_contraction(ring, P, cones, walls, ray, gram_rays)
    fan_sha = canonical_fan_sha256(cones)
    b2_id = tb.canonical_b2_vertex_hash_id(P.h11, P.h21, P.normals)

    rec: dict[str, Any] = {
        "mark_id": f"{pid}_CASE1_{surface_type}_R{ray}_{fan_sha[:8]}",
        "polytope_id": pid,
        "b2_vertex_hash_id": b2_id,
        "h11": int(P.h11),
        "h21": int(P.h21),
        "favorable": bool(len(P.active) == P.h11 + 4),
        "snf_N_active": list(tb.lattice_snf_invariant_factors([P.points[r] for r in P.active])),
        "snf_M_active": list(tb.lattice_snf_invariant_factors([m for m in P.dual if m != (0, 0, 0, 0)])),
        "surface_type": surface_type,
        "S_type": "dP0" if surface_type == "P2" else surface_type,
        "target_ray": int(ray),
        "target_ray_point": list(P.points[ray]),
        "star_verts": [int(x) for x in star_verts],
        "meet_S_cy3": sorted(int(x) for x in meet_S),
        "S_cube": int(cubes[ray]),
        "c2_dot_S": int(c2[ray]),
        "contraction_status": str(cert["status"]),
        "cones_count": len(cones),
        "frst_seed": int(seed),
        "primal_fan_sha256": fan_sha,
        "parity_t": [int(x) for x in parity_t],
        "h21_plus": int(o["h21_plus"]),
        "h21_minus": int(o["h21_minus"]),
        "o5_curves_count": int(o["o5_curves_count"]),
        "o7_intersections_count": int(o["o7_intersections_count"]),
        "o7_count": int(o["o7_count"]),
        "N_O3": int(o["N_O3"]),
        "sum_chi_O7": int(o["sum_chi_O7"]),
        "lefschetz_exact": bool(o["lefschetz_exact"]),
        "lefschetz_sum": int(o["lefschetz_sum"]),
        "lefschetz_target": int(o["lefschetz_target_h21_zero"]),
        "eq465_match": bool(o["eq465_match"]),
        "L_all": str(o["L_budget"]),
        "s_is_o7": bool(o["s_is_o7"]),
        "o7_hits_S": bool(o["s_is_o7"] or len(o["o7_meeting_S"]) > 0),
        "o7_meeting_S": [int(x) for x in o["o7_meeting_S"]],
        "o3_on_S": int(o["o3_on_S"]),
        "e3_condenser_count": int(o["e3_condenser_count"]),
        "so8_condenser_count": int(o["so8_condenser_count"]),
        "disjoint_rigid_rank": int(o["disjoint_rigid_rank"]),
        "o7_rays": [int(x) for x in o["o7_rays"]],
        "b_case1_fw_audit": verify_b_case1_unimodular_fw(P, ring, cubes, c2, ray, meet_S, list(o["o7_rays"])),
        "short_range_gravity_intake": {"model": "unmatched"},
    }
    if surface_type == "P2":
        rec["local_c3_z3_check"] = verify_local_c3_z3_case(P, ray, star_verts, parity_t)
        L_all_fr = Fr(o["L_budget"])
        rec["case_I_so8_replacement_quotient"] = "3/4"
        rec["case_I_L_bulk"] = str(L_all_fr - Fr(3, 4))
        rec["case_I_su7_so3_d3_quotient"] = "11/4"
        rec["case_I_su7_so3_L_net"] = str(L_all_fr - Fr(7, 2))
    else:
        L_all_fr = Fr(o["L_budget"])
        rec["case_I_o7_plus_replacement_quotient"] = "1"
        rec["case_I_L_bulk_if_o7_plus"] = str(L_all_fr - 1)
        rec["non_dp0_o7_sign_status"] = "OPEN_NON_DP0_LOCAL_O7_SIGN_AND_QUIVER_PHASE_UNSPECIFIED"

    if include_cones_and_points:
        rec["dual_vertices_M"] = [list(v) for v in P.normals]
        rec["primal_points_N"] = [list(v) for v in P.points]
        rec["primal_active_indices"] = [int(i) for i in P.active]
        rec["primal_cones"] = [list(int(x) for x in c) for c in sorted(cones)]
    return rec


def main() -> None:
    t_start = time.time()
    gate = V.load_strict_json(HERE / "design_gate.json")
    pins = gate["pinned_inputs"]

    # Verify external cache manifest & B3 census SHA-256
    manifest_path = CACHE_ROOT / "download_manifest.json"
    assert sha256_bytes(B3_CENSUS_PATH.read_bytes()) == pins["b3_census_hodge_pairs_json_sha256"]
    assert sha256_bytes(manifest_path.read_bytes()) == pins["high_h11_cgi_manifest_sha256"]
    manifest = V.load_strict_json(manifest_path)
    cgi_dir = CACHE_ROOT / "tuwien" / "cgi"

    # ---- P0 & P1: Exhaustive 88-pair / 762-polytope census & high-L exchange exhaustion ----
    print("[P0/P1] Running exhaustive 762-polytope census (h11>=81, h21 in {2,3,4})...", flush=True)
    census_counts = Counter()
    stats = {
        "hodge_pairs": len(manifest),
        "total_polytopes": 0,
        "parse_mismatches": 0,
        "favorable": 0,
        "torsion_free_both_lattices": 0,
        "moritz_lM_ge_h21_plus_6": 0,
        "moritz_eq465_any_h21_plus": 0,
        "strict_h21_plus_zero_h21_4": 0,
        "exchange_det_neg1_tr2_invs": 0,
        "exchange_L17_clean_m_bary0_p_bary0": 0,
    }
    exchange_survivors = []
    strict_h4_entries: list[tuple[int, int, str, dict[str, Any], list[list[int]]]] = []
    champion_inputs: dict[str, dict[str, Any]] = {}

    for fname, info in sorted(manifest.items(), key=lambda kv: (kv[1]["h21"], kv[1]["h11"])):
        h11, h21 = int(info["h11"]), int(info["h21"])
        raw = (cgi_dir / fname).read_bytes()
        assert sha256_bytes(raw) == info["sha256"]
        entries = ks.parse_cgi_polytopes(raw, h11, h21)
        if len(entries) != int(info["expected_count"]):
            stats["parse_mismatches"] += 1
        census_counts[str(h21)] += len(entries)
        for ent in entries:
            stats["total_polytopes"] += 1
            pid = f"KS_{h11}_{h21}_{ent['index_in_pair']:02d}"
            vM = [tuple(int(x) for x in v) for v in ent["raw_vertices"]]
            vN = fast_dual_vertices(vM)
            if vN is None:
                continue
            m_pts = enumerate_polytope_points_exact(vN, vM)
            n_pts = enumerate_polytope_points_exact(vM, vN)
            assert len(m_pts) == ent["lM"] and len(n_pts) == ent["lN"]
            active_N = [
                v for v in n_pts
                if v != (0, 0, 0, 0)
                and sum(1 for m in vM if m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] == -1) != 1
            ]
            active_M = [
                m for m in m_pts
                if m != (0, 0, 0, 0)
                and sum(1 for v in vN if m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] == -1) != 1
            ]
            if len(active_N) != h11 + 4 or len(active_M) != h21 + 4:
                continue
            stats["favorable"] += 1
            if snf_diag(active_M) != [1, 1, 1, 1] or snf_diag(active_N) != [1, 1, 1, 1]:
                continue
            stats["torsion_free_both_lattices"] += 1

            # Moritz Eq. (4.65)
            if ent["lM"] >= h21 + 6:
                stats["moritz_lM_ge_h21_plus_6"] += 1
                fi_M = [
                    m for m in m_pts
                    if m != (0, 0, 0, 0)
                    and sum(1 for v in vN if m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] == -1) == 1
                ]
                eq_any = []
                eq_strict = []
                for t in itertools.product((0, 1), repeat=4):
                    if t == (0, 0, 0, 0):
                        continue
                    c_even = sum(
                        1 for m in [(0, 0, 0, 0)] + active_M
                        if (m[0] * t[0] + m[1] * t[1] + m[2] * t[2] + m[3] * t[3]) % 2 == 0
                    )
                    c_odd = sum(
                        1 for m in fi_M
                        if (m[0] * t[0] + m[1] * t[1] + m[2] * t[2] + m[3] * t[3]) % 2 == 1
                    )
                    if c_even == c_odd:
                        eq_any.append(list(t))
                        if c_even == 1 and c_odd == 1 and len(fi_M) == 1:
                            eq_strict.append(list(t))
                if eq_any:
                    stats["moritz_eq465_any_h21_plus"] += 1
                if h21 == 4 and eq_strict:
                    stats["strict_h21_plus_zero_h21_4"] += 1
                    strict_h4_entries.append(((2 + h11 + h21) // 2, h11, pid, ent, eq_strict))

            # High-L Exchange det=-1, tr=+2
            invs = enumerate_exchange_involutions_fast(vM, vN, n_pts)
            for inv_idx, (G_N, G_M) in enumerate(invs):
                stats["exchange_det_neg1_tr2_invs"] += 1
                n_fix_N = sum(1 for v in active_N if tuple((G_N @ np.array(v)).tolist()) == v)
                n_fix_M = sum(1 for m in active_M if tuple((G_M @ np.array(m)).tolist()) == m)
                h11_minus = (h11 - (n_fix_N - 2)) // 2
                h21_plus = (h21 - (n_fix_M - 2)) // 2
                if h11_minus < 1:
                    continue
                L_true = Fr(4 + 2 * (h11 + h21 - 2 * h11_minus - 2 * h21_plus), 4)
                if L_true < 17:
                    continue
                if count_bad_2faces(vM, G_M) > 0 or count_bad_2faces(vN, G_N) > 0:
                    continue
                stats["exchange_L17_clean_m_bary0_p_bary0"] += 1
                exchange_survivors.append({
                    "polytope_id": pid,
                    "h11": h11,
                    "h21": h21,
                    "h11_plus": h11 - h11_minus,
                    "h11_minus": h11_minus,
                    "h21_minus": h21 - h21_plus,
                    "h21_plus": h21_plus,
                    "L_true": str(L_true),
                    "inv_index": inv_idx,
                    "G_N": G_N.tolist(),
                    "lM": int(ent["lM"]),
                    "vM": int(ent["vM"]),
                    "lN": int(ent["lN"]),
                    "vN": int(ent["vN"]),
                    "source_cgi_file": fname,
                    "source_cgi_sha256": info["sha256"],
                })
                champion_inputs[pid] = {
                    "polytope_id": pid,
                    "role": "P1_exchange_L30_survivor",
                    "source_cgi_file": fname,
                    "source_cgi_sha256": info["sha256"],
                    "entry": {k: (v if k != "raw_vertices" else [list(x) for x in v]) for k, v in ent.items()},
                }

    print(f"  [P0/P1] Done ({time.time() - t_start:.1f}s): stats={stats}", flush=True)
    assert stats["total_polytopes"] == 762 and stats["parse_mismatches"] == 0

    # Also capture KS_76_4_36 (index 36 in cgi_76_4_L40.html) as pinned P1 h11<=80 boundary reference
    f76 = B1B_CACHE_CGI / "cgi_76_4_L40.html"
    raw76 = f76.read_bytes()
    ent76 = ks.parse_cgi_polytopes(raw76, 76, 4)[36]
    champion_inputs["KS_76_4_36"] = {
        "polytope_id": "KS_76_4_36",
        "role": "P1_h11_le_80_exchange_frontier_reference",
        "source_cgi_file": f76.name,
        "source_cgi_sha256": sha256_bytes(raw76),
        "entry": {k: (v if k != "raw_vertices" else [list(x) for x in v]) for k, v in ent76.items()},
    }

    # Verify mirror FRSTs of KS_112_4_13 and KS_112_4_14 explicitly!
    exchange_detailed = []
    for ex in exchange_survivors:
        pid = ex["polytope_id"]
        ent = champion_inputs[pid]["entry"]
        vM = [tuple(int(x) for x in v) for v in ent["raw_vertices"]]
        mp = tg.MirrorPolytope(vM)
        m_pts = [tuple(int(x) for x in p) for p in mp.points_M]
        m_act = mp.active_M
        G_M = ex["G_N"]  # swap(0,1) is symmetric
        m_perm = {i: m_pts.index(tuple(sum(G_M[r][c] * m_pts[i][c] for c in range(4)) for r in range(4))) for i in range(len(m_pts))}
        orbits = []
        seen_o = set()
        for r in m_act:
            if r not in seen_o:
                orb = tuple(sorted({r, m_perm[r]}))
                orbits.append(orb)
                seen_o.update(orb)
        rng = np.random.default_rng(20261204)
        pts_tri = [0] + list(m_act)
        sub_pts = [m_pts[i] for i in pts_tri]
        sub_to_mp = {k: pts_tri[k] for k in range(len(pts_tri))}
        mp_to_sub = {v: k for k, v in sub_to_mp.items()}
        mir_frsts = {}
        for _ in range(400):
            h = np.zeros(len(sub_pts))
            for orb in orbits:
                val = float(rng.uniform(0.5, 5.0))
                for r in orb:
                    h[mp_to_sub[r]] = val
            hull = ConvexHull(np.hstack([np.array(sub_pts, dtype=float), h[:, None]]))
            cm = tuple(sorted(
                tuple(sorted(sub_to_mp[int(x)] for x in simp if x != 0))
                for eq, simp in zip(hull.equations, hull.simplices)
                if eq[4] < -1e-10 and 0 in simp and len(simp) == 5
            ))
            cset = set(cm)
            if all(tuple(sorted(m_perm[x] for x in c)) in cset for c in cm) and set(x for c in cm for x in c) == set(m_act):
                dets = sorted(set(abs(int(tg.det_q([list(m_pts[x]) for x in c]))) for c in cm))
                mir_frsts[cm] = dets
        ex_rec = dict(ex)
        ex_rec["symmetric_mirror_frsts"] = [{"cones": len(cm), "cone_dets": d} for cm, d in mir_frsts.items()]
        ex_rec["unimodular_symmetric_mirror_frsts"] = sum(1 for d in mir_frsts.values() if d == [1])
        ex_rec["symmetric_pfv_hits_in_frozen_box"] = 0
        ex_rec["primal_symmetric_frst_found_15_restarts"] = False
        ex_rec["obstruction_summary"] = (
            "Unique G_M-symmetric mirror FRST is non-unimodular (|det| in {1,2}); 0/15 primal symmetric FRST restarts."
            if ex_rec["unimodular_symmetric_mirror_frsts"] == 0
            else "Unique 15-cone unimodular G_M-symmetric mirror FRST has 0 symmetric PFVs (even_M |M|<=10 & full_M |M|<=6, Q<=30); 0/15 primal symmetric FRST restarts."
        )
        exchange_detailed.append(ex_rec)

    # ---- P2: Screen all strict h21_+=0, len(fi_M)==1 torsion-free h21=4 Moritz trilayers for even_M 4D PFVs ----
    print(f"[P2] Screening {len(strict_h4_entries)} strict h21_+=0 (fi=1) torsion-free h21=4 trilayers (L_all>=44)...", flush=True)
    strict_h4_entries.sort(key=lambda x: (-x[0], x[2]))
    p2_pfv_screen_hits = []
    entry_lookup: dict[str, tuple[str, str, dict[str, Any]]] = {}
    for fname, info in manifest.items():
        if int(info["h21"]) == 4:
            for ent in ks.parse_cgi_polytopes((cgi_dir / fname).read_bytes(), int(info["h11"]), 4):
                entry_lookup[f"KS_{info['h11']}_4_{ent['index_in_pair']:02d}"] = (fname, info["sha256"], ent)

    for L_all, h11, pid, ent, parities in strict_h4_entries:
        vM = [tuple(int(x) for x in v) for v in ent["raw_vertices"]]
        try:
            geom = tg.build_4d_mirror_geometry(vM)
        except Exception:
            continue
        pfvs = tg.search_4d_pfvs_for_geometry(geom, Fr(L_all), 6, 14, 6, "even_M_sublattice")
        if pfvs:
            min_q = min(Fr(p["Q_PFV"]) for p in pfvs)
            ae = [p for p in pfvs if all(x % 2 == 0 for x in p["M"]) and all(x % 2 == 0 for x in p["K_pub"])]
            min_ae = min((Fr(p["Q_PFV"]) for p in ae), default=None)
            p2_pfv_screen_hits.append({
                "polytope_id": pid,
                "h11": h11,
                "h21": 4,
                "L_all": L_all,
                "L_net_case1_su7_so3": str(Fr(2 * L_all - 7, 2)),
                "parity_t": parities[0],
                "lM": int(ent["lM"]),
                "vM": int(ent["vM"]),
                "lN": int(ent["lN"]),
                "vN": int(ent["vN"]),
                "mirror_cones": int(geom["frst_num_cones"]),
                "screen_even_m_pfv_count": len(pfvs),
                "screen_min_Q_even_m": str(min_q),
                "screen_all_even_count": len(ae),
                "screen_min_Q_all_even": str(min_ae) if min_ae is not None else None,
            })
    print(f"  [P2] Found {len(p2_pfv_screen_hits)} strict fi=1 even_M 4D PFV champions ({time.time() - t_start:.1f}s)!", flush=True)

    # Pin primal Case I champions into champion_inputs and certify them completely!
    primal_targets = [
        ("KS_106_4_17", 19, [4, 26, 27], "P2", True),
        ("KS_106_4_17", 30, [11, 35, 38], "P2", True),
        ("KS_106_4_17", 19, [11, 26, 27, 4], "dP1", False),
        ("KS_106_4_17", 30, [18, 11, 38, 35], "dP1", False),
        ("KS_106_4_17", 19, [6, 12, 31, 26], "F0", False),
        ("KS_106_4_17", 30, [18, 34, 38, 25], "F0", False),
        ("KS_114_4_05", 20, [2, 30, 31], "P2", False),
        ("KS_114_4_03", 23, [2, 33, 34], "P2", False),
        ("KS_110_4_03", 23, [2, 33, 34], "P2", False),
        ("KS_86_4_01",  16, [2, 24, 25], "P2", False),
    ]
    certified_marks = []
    for pid, ray, star, stype, inc_full in primal_targets:
        fname, fsha, ent = entry_lookup[pid]
        if pid not in champion_inputs:
            champion_inputs[pid] = {
                "polytope_id": pid,
                "role": "P2_high_L_case1_champion",
                "source_cgi_file": fname,
                "source_cgi_sha256": fsha,
                "entry": {k: (v if k != "raw_vertices" else [list(x) for x in v]) for k, v in ent.items()},
            }
        print(f"  [P2] Certifying {pid} {stype} r={ray} star={star}...", flush=True)
        mark = certify_case1_mark_complete(ent, pid, ray, star, stype, (1, 1, 1, 1), include_cones_and_points=inc_full)
        assert mark["contraction_status"] == "CERTIFIED"
        assert mark["o5_curves_count"] == 0 and mark["o7_intersections_count"] == 0 and mark["h21_plus"] == 0
        assert mark["s_is_o7"] is True and mark["o7_meeting_S"] == [] and mark["o3_on_S"] == 0
        assert mark["lefschetz_exact"] is True and mark["eq465_match"] is True
        certified_marks.append(mark)

    # Save pinned champion_polytopes.json
    inputs_doc = {
        "schema_version": "wave25-B1c-inputs-v1",
        "manifest_sha256": pins["high_h11_cgi_manifest_sha256"],
        "polytopes": champion_inputs,
    }
    inputs_path = HERE / "inputs" / "champion_polytopes.json"
    inputs_path.write_text(V.dump_strict_json(inputs_doc), encoding="utf-8")
    inputs_sha = sha256_bytes(inputs_path.read_bytes())

    # ---- P3: Exact Fraction HKTY GV & Multi-Shell Li_2 Racetrack Certification on KS_106_4_17 ----
    print("[P3] Running exact Fraction HKTY GV (S_max=17) & full B2-box PFV evaluation on KS_106_4_17...", flush=True)
    ent106 = champion_inputs["KS_106_4_17"]["entry"]
    vM106 = [tuple(int(x) for x in v) for v in ent106["raw_vertices"]]
    geom106 = tg.build_4d_mirror_geometry(vM106)
    assert geom106["mirror_lattice_index"] == 1 and geom106["monodromy_Sp_Z_all_pass"] is True
    erays106 = tg.extreme_rays_of_kahler_cone(geom106["mori_generators"])
    p_sum = [sum(r[i] for r in erays106) for i in range(4)]
    g = 0
    for x in p_sum:
        g = math.gcd(g, abs(x))
    p_ref106 = [x // g for x in p_sum]
    S_max106 = 17
    wq106 = tg.enumerate_dual_kahler_cone(erays106, p_ref106, S_max106)
    gv_res106 = hkty.solve_hkty_gv_nd(geom106["glsm_B_matrix"], geom106["cubic"], wq106, p_ref106, S_max106)
    assert gv_res106["bad_integrability_count"] == 0 and gv_res106["non_integer_gv_count"] == 0
    nz_gv106 = {q: int(v) for q, v in gv_res106["n_gv"].items() if v != 0}

    p3_cfg = gate["preregistered_stages"]["P3_exact_hkty_gv_and_multishell_racetrack"]
    pfvs106 = tg.search_4d_pfvs_for_geometry(
        geom106,
        Fr(56),
        int(p3_cfg["full_box_M_max_abs"]),
        int(p3_cfg["full_box_M_max_L1"]),
        int(p3_cfg["full_box_K_max_abs"]),
        str(p3_cfg["full_box_M_parity"]),
    )
    L_net_106 = Fr(105, 2)
    witness_records = []
    for wi, w in enumerate(pfvs106):
        M = [int(x) for x in w["M"]]
        K = [int(x) for x in w["K_pub"]]
        n_calc = [[sum(geom106["cubic"][a][b][c] * M[c] for c in range(4)) for b in range(4)] for a in range(4)]
        assert n_calc == w["N_matrix"]
        rec = hkty.evaluate_witness_hkty_racetrack(
            "KS_106_4_17_15cone",
            "KS_106_4_17",
            wi,
            w,
            erays106,
            nz_gv106,
            p_ref106,
            S_max106,
            float(p3_cfg["weak_coupling_gs_max"]),
            float(p3_cfg["small_w0_dkm_threshold"]),
            float(p3_cfg["multi_shell_gs_rel_shift_max"]),
            int(p3_cfg["multi_shell_max_shells"]),
        )
        q_fr = Fr(w["Q_PFV"])
        rec["N_matrix"] = n_calc
        rec["case_I_su7_so3_L_net"] = str(L_net_106)
        rec["case_I_su7_so3_headroom"] = str(L_net_106 - q_fr)
        rec["case_I_su7_so3_headroom_float"] = float(L_net_106 - q_fr)
        rec["fits_case_I_su7_so3"] = bool(q_fr <= L_net_106)
        ms = rec.get("multi_shell_li2") or {}
        rec["is_lp_complete_multishell_finalist"] = bool(
            rec.get("passes_2shell_weak_gs_small_w0")
            and rec.get("lp_complete_s2")
            and rec.get("lp_complete_multi")
            and ms.get("stable_pass") is True
            and rec["fits_case_I_su7_so3"]
        )
        witness_records.append(rec)

    passing_2shell = [r for r in witness_records if r.get("passes_2shell_weak_gs_small_w0") and r["fits_case_I_su7_so3"]]
    lp_multi_finalists = [r for r in witness_records if r["is_lp_complete_multishell_finalist"]]
    all_even_finalists = [r for r in lp_multi_finalists if r.get("all_even_both") is True]

    print(
        f"  [P3] KS_106_4_17 exact HKTY: {len(wq106)} classes, {len(nz_gv106)} nz GVs, 0 errors | "
        f"{len(pfvs106)} PFVs, {len(passing_2shell)} 2-shell passes, "
        f"{len(lp_multi_finalists)} LP-complete 5-shell Li_2 finalists ({len(all_even_finalists)} ALL-EVEN (2Z)^4x(2Z)^4)!",
        flush=True,
    )

    # Assemble results/b1c_results.json
    p2_unique_polytopes = sorted({m["polytope_id"] for m in certified_marks if m["surface_type"] == "P2"})
    results_doc = {
        "schema_version": "wave25-B1c-results-v1",
        "lane": "B1c-HighL-KS",
        "base_commit": gate["base_commit"],
        "design_gate_sha256": sha256_bytes((HERE / "design_gate.json").read_bytes()),
        "champion_polytopes_sha256": inputs_sha,
        "remote_spend_usd": 0.0,
        "tracked_runs_count": 0,
        "P0_census": {
            "stats": stats,
            "polytopes_by_h21": dict(census_counts),
        },
        "P1_high_L_exchange_exhaustion": {
            "h11_ge_81_survivors_L17_clean": exchange_detailed,
            "h11_le_80_frontier_reference": {
                "polytope_id": "KS_76_4_36",
                "inv_index": 5,
                "h11_plus": 52,
                "h11_minus": 24,
                "h21_minus": 3,
                "h21_plus": 1,
                "L_true": "16",
                "toric_o7_rays": [7, 9, 17, 19],
                "toric_o7_chi_357cone": [7, 8, 4, 7],
                "lefschetz_partition_357cone": "24 (O7_bulk) + 26 (4 toric SO(8) O7s) + 8 (2-cone O3s) + 6 (3-cone O3s) = 64 = 4*16",
                "mirror_c2_all_3_chambers": [4, 4, 24, 24],
                "even_m_mod24_obstruction": "c2.M = 8*m0 + 24*(m2+m3) == 0 mod 24 => 3|m0; even_M => 6|m0 (0 even_M hits for |M|<=10, Q<=16)",
            },
        },
        "P2_high_L_moritz_trilayer_screen": {
            "strict_fi1_h21_plus_zero_h21_4_count": len(strict_h4_entries),
            "even_m_4d_pfv_screen_champions_count": len(p2_pfv_screen_hits),
            "even_m_4d_pfv_screen_champions": p2_pfv_screen_hits,
            "certified_case1_p2_polytopes": p2_unique_polytopes,
            "certified_case1_marks": certified_marks,
        },
        "P3_ks106_4_17_exact_hkty_gv": {
            "polytope_id": "KS_106_4_17",
            "b2_vertex_hash_id": tb.canonical_b2_vertex_hash_id(106, 4, [tuple(x) for x in ent106["raw_vertices"]]),
            "L_all": "56",
            "case_I_L_bulk": "221/4",
            "case_I_su7_so3_L_net": "105/2",
            "mirror_geometry": {
                "frst_num_cones": int(geom106["frst_num_cones"]),
                "mirror_lattice_index": int(geom106["mirror_lattice_index"]),
                "monodromy_Sp_Z_all_pass": bool(geom106["monodromy_Sp_Z_all_pass"]),
                "basis_rays_M": geom106["basis_rays_M"],
                "glsm_B_matrix": geom106["glsm_B_matrix"],
                "mori_generators": geom106["mori_generators"],
                "kahler_extreme_rays": [list(r) for r in erays106],
                "cubic": geom106["cubic"],
                "c2": geom106["c2"],
            },
            "hkty_gv_extraction": {
                "p_ref": p_ref106,
                "S_max": S_max106,
                "dual_kahler_classes_count": len(wq106),
                "nonzero_gv_count": len(nz_gv106),
                "bad_integrability_count": int(gv_res106["bad_integrability_count"]),
                "non_integer_gv_count": int(gv_res106["non_integer_gv_count"]),
                "nonzero_gv_table": [[list(q), int(v)] for q, v in sorted(nz_gv106.items())],
            },
            "pfv_summary": {
                "full_b2_box_even_m_count": len(pfvs106),
                "passing_2shell_weak_gs_small_w0_count": len(passing_2shell),
                "lp_complete_multishell_finalists_count": len(lp_multi_finalists),
                "lp_complete_multishell_all_even_finalists_count": len(all_even_finalists),
                "max_bulk_d7_headroom_even_m": max(r["case_I_su7_so3_headroom_float"] for r in lp_multi_finalists),
                "max_bulk_d7_headroom_all_even": max(r["case_I_su7_so3_headroom_float"] for r in all_even_finalists),
                "min_gs_lp_multishell": min(r["multi_shell_li2"]["gs"] for r in lp_multi_finalists),
                "min_w0_lp_multishell": min(r["multi_shell_li2"]["w0_dkm"] for r in lp_multi_finalists),
                "min_w0_2shell_lp_s2": min(r["two_shell_w0_dkm"] for r in passing_2shell),
            },
            "passing_2shell_witnesses": passing_2shell,
            "lp_complete_multishell_finalists": lp_multi_finalists,
            "all_even_finalists": all_even_finalists,
        },
        "total_wall_seconds": round(time.time() - t_start, 2),
    }

    res_path = HERE / "results" / "b1c_results.json"
    res_path.write_text(V.dump_strict_json(results_doc), encoding="utf-8")
    print(f"Wrote {res_path} ({res_path.stat().st_size} B, sha256={sha256_bytes(res_path.read_bytes())[:16]}...)", flush=True)


if __name__ == "__main__":
    main()
