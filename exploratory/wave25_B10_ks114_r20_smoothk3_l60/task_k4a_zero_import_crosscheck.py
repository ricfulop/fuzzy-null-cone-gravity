"""Task K4a: AST-audited strict zero-import independent cross-check of K1, K2, and K3.

Imports ONLY Python stdlib + third-party numeric/CAS packages (numpy, scipy, sympy, mpmath).
Zero imports from b10_common, task_k1..k3, verdict, or any peer lane code.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")


def _strict_load(path: Path) -> Any:
    def _no_dup(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        d: dict[str, Any] = {}
        for k, v in pairs:
            if k in d:
                raise ValueError(f"Duplicate JSON key {k!r} in {path}")
            d[k] = v
        return d

    def _no_nan(tok: str) -> Any:
        raise ValueError(f"Non-finite constant {tok!r} in {path}")

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_no_dup, parse_constant=_no_nan)


def _strict_dump(path: Path, obj: Any) -> str:
    raw = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(raw, encoding="utf-8")
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def _audit_own_imports() -> dict[str, Any]:
    allowed = {
        "__future__", "ast", "hashlib", "json", "math", "fractions",
        "pathlib", "typing", "mpmath", "numpy", "scipy", "sympy",
    }
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                found.add(a.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                raise AssertionError("Relative import forbidden in K4a")
            if node.module:
                found.add(node.module.split(".")[0])
    extra = sorted(found - allowed)
    if extra:
        raise AssertionError(f"Forbidden imports in K4a: {extra}")
    return {"imports_detected": sorted(found), "zero_local_or_peer_imports_verified": True}


def _dot4(a: tuple[int, int, int, int], b: tuple[int, int, int, int]) -> int:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def _dual_verts_4d(verts: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    hull = ConvexHull(np.array(verts, dtype=float))
    out: set[tuple[int, int, int, int]] = set()
    for simp in hull.simplices:
        mat = sp.Matrix([verts[i] for i in simp])
        if mat.det() == 0:
            continue
        sol = mat.LUsolve(sp.Matrix([-1, -1, -1, -1]))
        assert all(x.q == 1 for x in sol)
        u = tuple(int(x.p) for x in sol)
        assert min(_dot4(u, v) for v in verts) == -1
        out.add(u)
    return sorted(out)


def _enum_pts(verts: list[tuple[int, int, int, int]], normals: list[tuple[int, int, int, int]]) -> list[tuple[int, int, int, int]]:
    mins = [min(v[k] for v in verts) for k in range(4)]
    maxs = [max(v[k] for v in verts) for k in range(4)]
    n_arr = np.array(normals, dtype=np.int64)
    Y, Z, W = np.meshgrid(
        np.arange(mins[1], maxs[1] + 1, dtype=np.int64),
        np.arange(mins[2], maxs[2] + 1, dtype=np.int64),
        np.arange(mins[3], maxs[3] + 1, dtype=np.int64),
        indexing="ij",
    )
    yzw = np.stack([Y.ravel(), Z.ravel(), W.ravel()], axis=1)
    base = yzw @ n_arr[:, 1:].T
    pts_set: set[tuple[int, int, int, int]] = set()
    for x in range(mins[0], maxs[0] + 1):
        mask = np.all(base + x * n_arr[:, 0] >= -1, axis=1)
        for row in yzw[mask]:
            p = (int(x), int(row[0]), int(row[1]), int(row[2]))
            if all(_dot4(u, p) >= -1 for u in normals):
                pts_set.add(p)
    pts_set.remove((0, 0, 0, 0))
    return [(0, 0, 0, 0)] + sorted(pts_set)


def _enum_sections(active_pts: dict[int, tuple[int, int, int, int]], rhs: dict[int, int]) -> list[tuple[int, int, int, int]]:
    rays = sorted(active_pts.keys())
    A_ub = np.array([[-active_pts[r][k] for k in range(4)] for r in rays], dtype=float)
    b_ub = np.array([float(rhs[r]) for r in rays], dtype=float)
    lo, hi = [], []
    for k in range(4):
        c1 = np.zeros(4); c1[k] = 1.0
        r1 = linprog(c1, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        c2 = np.zeros(4); c2[k] = -1.0
        r2 = linprog(c2, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
        assert r1.success and r2.success
        lo.append(int(math.floor(r1.fun - 1e-6)))
        hi.append(int(math.ceil(-r2.fun + 1e-6)))
    hits = []
    for m0 in range(lo[0], hi[0] + 1):
        for m1 in range(lo[1], hi[1] + 1):
            for m2 in range(lo[2], hi[2] + 1):
                for m3 in range(lo[3], hi[3] + 1):
                    m = (m0, m1, m2, m3)
                    if all(_dot4(m, active_pts[r]) >= -rhs[r] for r in rays):
                        hits.append(m)
    return sorted(hits)


def run_k4a() -> dict[str, Any]:
    ast_check = _audit_own_imports()
    inp = _strict_load(LANE_DIR / "inputs/r20_primal_and_mirror_cones.json")
    k1 = _strict_load(LANE_DIR / "results/k1_hkty_gv_pfv_racetracks.json")
    k2 = _strict_load(LANE_DIR / "results/k2_smooth_k3_d152_lattice.json")
    k3 = _strict_load(LANE_DIR / "results/k3_kahler_farkas_sugra_226.json")

    # ---- K1 INDEPENDENT CROSS-CHECK ----
    mg = inp["mirror_geometry"]
    cubic = mg["cubic"]
    mori = mg["mori_generators"]
    ae_passes = [x for x in k1["all_weak_coupling_passes"] if x["all_even_both"]]
    assert len(ae_passes) >= 2
    for ch in ae_passes:
        M = [int(x) for x in ch["M"]]
        K = [int(x) for x in ch["K_pub"]]
        p = [Fraction(x) for x in ch["p"]]
        assert all(x % 2 == 0 for x in M) and all(x % 2 == 0 for x in K)
        # Independently check N @ p == K, K . p == 0, p . m > 0, Q == -1/2 M.K <= 113/2
        for a in range(4):
            np_a = sum(Fraction(cubic[a][b][c] * M[c]) * p[b] for b in range(4) for c in range(4))
            assert np_a == Fraction(K[a])
        assert sum(Fraction(K[a]) * p[a] for a in range(4)) == 0
        assert all(sum(p[a] * m[a] for a in range(4)) > 0 for m in mori)
        Q = Fraction(-sum(M[a] * K[a] for a in range(4)), 2)
        assert str(Q) == ch["Q_PFV"] and Q <= Fraction(113, 2)
        assert ch["five_shell_80dps"]["covariant_DW"]["converged"] is True
        assert ch["five_shell_80dps"]["covariant_DW"]["gs"] <= 0.25
        assert ch["five_shell_80dps"]["covariant_DW"]["w0_dkm"] <= 1e-3

    # Independent 80-digit 2-shell formula check on primary all_even_both champion
    pae = k1["primary_all_even_both_champion"]
    s1 = Fraction(pae["s1"]); s2 = Fraction(pae["s2"])
    A1 = int(pae["S_s1_exact"]); A2 = int(pae["S_s2_exact"])
    gs_2_chk = (2.0 * math.pi * float(s2 - s1)) / math.log(float(s2 * abs(A2)) / float(s1 * abs(A1)))
    assert abs(gs_2_chk - pae["two_shell_gs"]) < 1e-13

    # ---- K2 INDEPENDENT CROSS-CHECK ----
    dv = [tuple(int(x) for x in v) for v in inp["dual_vertices_M"]]
    pv = _dual_verts_4d(dv)
    normals = _dual_verts_4d(pv)
    assert sorted(normals) == sorted(dv)
    pts = _enum_pts(pv, normals)
    assert len(pts) == 153 and pts[152] == (1, -1, -1, -1) and pts[20] == (-1, -1, 1, 3)

    tight = [frozenset(k for k, u in enumerate(normals) if _dot4(u, p) == -1) for p in pts]
    face_dim = [4 - int(sp.Matrix([normals[k] for k in t]).rank()) if t else 4 for t in tight]
    active = [i for i in range(1, len(pts)) if face_dim[i] <= 2]
    assert len(active) == 118
    active_pts = {r: pts[r] for r in active}

    cones = [tuple(sorted(int(x) for x in c)) for c in inp["primal_cones"]]
    fan_sha = hashlib.sha256(json.dumps(sorted(list(c) for c in cones), separators=(",", ":")).encode()).hexdigest()
    assert fan_sha == inp["primal_fan_sha256"] == k2["primal_fan_sha256"]

    # Independently check D_152 Whitney Cox ring for k in {1, 4, 6, 8} and all-26 bulk O7
    o7_bulk = sorted([r for r in active if tuple(c & 1 for c in pts[r]) == (1, 1, 1, 1) and r != 20])
    assert len(o7_bulk) == 26 and 152 in o7_bulk
    for k in (1, 4, 6, 8):
        ms = _enum_sections(active_pts, {r: (k if r == 152 else 0) for r in active})
        assert ms == sorted([(-j, 0, 0, 0) for j in range(k + 1)])
    assert _enum_sections(active_pts, {r: (4 if r in o7_bulk else 0) for r in active}) == sorted([(-j, 0, 0, 0) for j in range(5)])
    assert _enum_sections(active_pts, {r: (6 if r in o7_bulk else 0) for r in active}) == sorted([(-j, 0, 0, 0) for j in range(7)])

    # Independently verify G16 (det = -15, SNF = [1^15, 15], BFS 15 elements => 0 nonzero isotropic!)
    G16 = sp.Matrix(k2["d152_19_k3_e3_ambient_lattice"]["G16_exact"])
    assert G16.shape == (16, 16) and G16 == G16.T and all(int(G16[i, i]) % 2 == 0 for i in range(16))
    assert int(G16.det()) == -15
    snf16 = sorted(abs(int(smith_normal_form(G16)[i, i])) for i in range(16))
    assert snf16 == [1] * 15 + [15]
    G16_inv = G16.inv()
    zero_k = tuple(sp.Rational(0) for _ in range(16))
    seen: dict[tuple[sp.Rational, ...], sp.Rational] = {zero_k: sp.Rational(0)}
    q_bfs = [[0] * 16]
    u16 = [[1 if j == i else 0 for j in range(16)] for i in range(16)]
    while q_bfs:
        v = q_bfs.pop()
        for e in u16:
            nv = [v[i] + e[i] for i in range(16)]
            w = G16_inv * sp.Matrix(nv)
            key = tuple(x - sp.floor(x) for x in w)
            if key not in seen:
                km = sp.Matrix(list(key))
                qv = (km.T * G16 * km)[0]
                seen[key] = qv - 2 * sp.floor(qv / 2)
                q_bfs.append(nv)
    assert len(seen) == 15
    assert sum(1 for k, qv in seen.items() if k != zero_k and qv == 0) == 0

    # ---- K3 INDEPENDENT CROSS-CHECK ----
    # (a) Exact-Fraction R* = 181/28 dual check from pts directly
    star = [2, 30, 31]
    comp_4 = sorted(star + [152])
    so8_25 = [r for r in o7_bulk if r != 152]
    bulk_113 = sorted(set(active) - {20} - set(comp_4))
    assert len(so8_25) == 25 and len(bulk_113) == 113
    M_comp = sp.Matrix([[pts[r][k] for r in comp_4] for k in range(4)])
    M_bulk = sp.Matrix([[pts[r][k] for r in bulk_113] for k in range(4)])
    C_mat = -M_comp.inv() * M_bulk
    so8_set = set(so8_25)
    N_bulk = [6 if r in so8_set else 1 for r in bulk_113]
    u_k3 = [Fraction(x) for x in k3["r_star_primal_dual_audit"]["dual_u_weights_on_comp_4"]]
    assert all(v >= 0 for v in u_k3)
    g_k3 = [sum(u_k3[a] * Fraction(int(C_mat[a, j].p), int(C_mat[a, j].q)) * N_bulk[j] for a in range(4)) for j in range(113)]
    assert sum(v for v in g_k3 if v > 0) == Fraction(1)
    assert sum(-v for v in g_k3 if v < 0) == Fraction(181, 28)

    # (b) Rebuild distinct CY3 triples & Mori walls independently, verify E_134 Farkas dual & 50-digit FD!
    face3_to_4: dict[tuple[int, int, int], list[int]] = {}
    nbrs: dict[int, set[int]] = {r: set() for r in active}
    for c in cones:
        for r in c:
            nbrs[r].update(x for x in c if x != r)
        for idx in range(4):
            f3 = tuple(c[j] for j in range(4) if j != idx)
            face3_to_4.setdefault(f3, []).append(c[idx])

    k_dist: dict[tuple[int, int, int], int] = {}
    bidx = {r: i for i, r in enumerate(bulk_113)}
    w_cy3_set = set()
    for f3, opps in sorted(face3_to_4.items()):
        d1, d2 = opps
        M4 = sp.Matrix([pts[f3[0]], pts[f3[1]], pts[f3[2]], pts[d1]])
        det1 = abs(int(M4.det()))
        det2 = abs(int(sp.Matrix([pts[f3[0]], pts[f3[1]], pts[f3[2]], pts[d2]]).det()))
        m_sol = M4.LUsolve(sp.Matrix([1, 1, 1, 0]))
        dot_d2 = sum(m_sol[k] * pts[d2][k] for k in range(4))
        val_q = sp.Rational(1, det1) + (1 - dot_d2) / det2
        assert val_q.q == 1
        if int(val_q.p) != 0:
            k_dist[f3] = int(val_q.p)
        M_cols = sp.Matrix([[pts[f3[0]][k], pts[f3[1]][k], pts[f3[2]][k], pts[d1][k]] for k in range(4)])
        wsol = M_cols.LUsolve(sp.Matrix([-pts[d2][k] for k in range(4)]))
        rel = {d2: Fraction(1, det2), d1: Fraction(int(wsol[3].p), int(wsol[3].q) * det2)}
        for ii, ri in enumerate(f3):
            qi = Fraction(int(wsol[ii].p), int(wsol[ii].q) * det2)
            if qi != 0:
                rel[ri] = qi
        row = tuple((bidx[r], v) for r, v in sorted(rel.items()) if r in bidx and v != 0)
        if row and sum(rel.values()) > 0:
            w_cy3_set.add(row)

    # Helper for repeated-index kappa
    k_cache = dict(k_dist)

    def _kappa(a: int, b: int, c: int) -> int:
        key = tuple(sorted((a, b, c)))
        if key in k_cache:
            return k_cache[key]
        x, y, z = key
        if x != y and y != z:
            return 0
        if (x == y and y != z) or (x != y and y == z):
            rep, other = (x, z) if x == y else (y, x)
            rows = [[Fraction(v) for v in pts[rep]]]
            rhs = [Fraction(1)]
            cand = [Fraction(v) for v in pts[other]]
            if sp.Matrix(rows + [cand]).rank() > 1:
                rows.append(cand); rhs.append(Fraction(0))
            for e in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]):
                if len(rows) == 4:
                    break
                cv = [Fraction(v) for v in e]
                if sp.Matrix(rows + [cv]).rank() > len(rows):
                    rows.append(cv); rhs.append(Fraction(0))
            mq = [Fraction(int(v.p), int(v.q)) for v in sp.Matrix(rows).LUsolve(sp.Matrix(rhs))]
            tot = Fraction(0)
            for q in nbrs[rep]:
                if q == other:
                    continue
                cf = sum(mq[k] * pts[q][k] for k in range(4))
                if cf != 0:
                    tot -= cf * k_dist.get(tuple(sorted((rep, other, q))), 0)
            assert tot.denominator == 1
            k_cache[key] = int(tot.numerator)
            return k_cache[key]
        rows = [[Fraction(v) for v in pts[x]]]
        rhs = [Fraction(1)]
        for e in ([1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]):
            if len(rows) == 4:
                break
            cv = [Fraction(v) for v in e]
            if sp.Matrix(rows + [cv]).rank() > len(rows):
                rows.append(cv); rhs.append(Fraction(0))
        mq = [Fraction(int(v.p), int(v.q)) for v in sp.Matrix(rows).LUsolve(sp.Matrix(rhs))]
        tot = Fraction(0)
        for q in nbrs[x]:
            cf = sum(mq[k] * pts[q][k] for k in range(4))
            if cf != 0:
                tot -= cf * _kappa(x, x, q)
        assert tot.denominator == 1
        k_cache[key] = int(tot.numerator)
        return k_cache[key]

    for a in active:
        for b in nbrs[a]:
            if b <= a:
                continue
            vec = tuple((bidx[j], Fraction(_kappa(a, b, j))) for j in bulk_113 if _kappa(a, b, j) != 0)
            if vec:
                w_cy3_set.add(vec)
    W_cy3_exact = [dict(row) for row in sorted(w_cy3_set)]
    assert len(W_cy3_exact) == k3["mori_cy3_walls_count"]

    # Verify E_134 exact Farkas certificate (17 unit walls + 1 fiber wall => 18)
    f134 = k3["exact_farkas_stretched_cy3_walls"]["E_134_hirzebruch_F2"]
    for sub_key, cray in (("farkas_base_curve", 129), ("farkas_fiber_curve", 7)):
        sub = f134[sub_key]
        w_idx = [int(x) for x in sub["active_wall_indices"]]
        w_wt = [Fraction(x) for x in sub["active_wall_weights_exact"]]
        assert all(x > 0 for x in w_wt)
        for j in range(113):
            acc = sum(w_wt[k] * W_cy3_exact[w_idx[k]].get(j, Fraction(0)) for k in range(len(w_idx)))
            assert acc == Fraction(_kappa(134, cray, bulk_113[j]))
        assert sum(w_wt) == Fraction(sub["exact_sum_lower_bound_coeff_of_c"])
    assert Fraction(f134["exact_tau_s_lower_bound_coeff_of_c_sq"]) == Fraction(18)

    # (c) Independent 50-digit mpmath raw (non-Sherman-Morrison!) FD check on E_134 at CY3 tip!
    triples = []
    for i in range(113):
        ri = bulk_113[i]
        v = _kappa(ri, ri, ri)
        if v: triples.append((i, i, i, v))
        for j in range(i + 1, 113):
            rj = bulk_113[j]
            v1 = _kappa(ri, ri, rj)
            if v1: triples.append((i, i, j, v1))
            v2 = _kappa(ri, rj, rj)
            if v2: triples.append((i, j, j, v2))
            for k in range(j + 1, 113):
                v3 = _kappa(ri, rj, bulk_113[k])
                if v3: triples.append((i, j, k, v3))

    pt_tip = k3["live_sugra_226_points"]["cy3_tip_all_even_champ"]
    t_s_tip = pt_tip["t_s_vector_113"]
    gs_ae = pt_tip["g_s_used"]
    w0_ae = pt_tip["W0_dkm_used"]
    idx_134 = bulk_113.index(134)

    with mp.workdps(50):
        gs_m = mp.mpf(str(gs_ae))
        w0_m = mp.mpf(str(w0_ae))
        tE = [mp.mpf(str(x)) / mp.sqrt(gs_m) for x in t_s_tip]

        def _vtg(tv: list[mp.mpf]) -> tuple[mp.mpf, list[mp.mpf], mp.matrix]:
            vol = mp.mpf(0); tau = [mp.mpf(0)] * 113; G = mp.zeros(113, 113)
            for i, j, k, v in triples:
                vm = mp.mpf(v)
                if i == j == k:
                    vol += vm * tv[i] ** 3 / 6; tau[i] += vm * tv[i] ** 2 / 2; G[i, i] += vm * tv[i]
                elif i == j:
                    vol += vm * tv[i] ** 2 * tv[k] / 2; tau[i] += vm * tv[i] * tv[k]; tau[k] += vm * tv[i] ** 2 / 2
                    G[i, i] += vm * tv[k]; G[i, k] += vm * tv[i]; G[k, i] += vm * tv[i]
                elif j == k:
                    vol += vm * tv[i] * tv[j] ** 2 / 2; tau[i] += vm * tv[j] ** 2 / 2; tau[j] += vm * tv[i] * tv[j]
                    G[j, j] += vm * tv[i]; G[i, j] += vm * tv[j]; G[j, i] += vm * tv[j]
                else:
                    vol += vm * tv[i] * tv[j] * tv[k]
                    tau[i] += vm * tv[j] * tv[k]; tau[j] += vm * tv[i] * tv[k]; tau[k] += vm * tv[i] * tv[j]
                    G[i, j] += vm * tv[k]; G[j, i] += vm * tv[k]
                    G[i, k] += vm * tv[j]; G[k, i] += vm * tv[j]
                    G[j, k] += vm * tv[i]; G[k, j] += vm * tv[i]
            return vol, tau, G

        VE0, tau0, G0 = _vtg(tE)
        xi_hat = (-mp.zeta(3) * 220 / (2 * (2 * mp.pi) ** 3)) / (gs_m ** mp.mpf("1.5"))
        Veff0 = VE0 + xi_hat / 2
        G0_inv = G0 ** (-1)
        Kv = [-tE[i] / (2 * Veff0) for i in range(113)]
        Km = mp.zeros(113, 113)
        for i in range(113):
            for j in range(113):
                Km[i, j] = (-G0_inv[i, j] + tE[i] * tE[j] / (2 * Veff0)) / (4 * Veff0)
        K_inv = Km ** (-1)
        ns_num = (mp.matrix(Kv).T * K_inv * mp.matrix(Kv))[0]
        ns_th = 3 * VE0 / (VE0 - xi_hat / 4)
        ns_rel = float(abs(ns_num - ns_th) / abs(ns_th))
        assert ns_rel < 1e-40

        a_m = [2 * mp.pi / mp.mpf(6 if r in so8_set else 1) for r in bulk_113]
        W_tot = (-w0_m) / (1 - sum(Kv[i] / a_m[i] for i in range(113)))
        A_exp = [(Kv[i] / a_m[i]) * W_tot for i in range(113)]
        M_m = mp.zeros(113, 113)
        for i in range(113):
            for j in range(113):
                M_m[i, j] = Km[i, j] - Kv[i] * Kv[j]
            M_m[i, i] += a_m[i] * Kv[i]
        eKW2 = (W_tot ** 2) / (Veff0 ** 2)
        MKM_134 = (M_m * K_inv * M_m)[idx_134, idx_134]
        H_tt_134 = 2 * eKW2 * (MKM_134 - M_m[idx_134, idx_134] - 2 * Km[idx_134, idx_134])
        H_cc_134 = 2 * eKW2 * (MKM_134 + M_m[idx_134, idx_134] - 2 * Km[idx_134, idx_134])

        # Raw non-Sherman-Morrison potential evaluation at +-h on E_134
        def _V_raw(dt134: mp.mpf, dc134: mp.mpf) -> mp.mpf:
            if dt134 != 0:
                tt = list(tau0); tt[idx_134] += dt134
                tc = list(tE)
                for _ in range(10):
                    _, tcur, _ = _vtg(tc)
                    rr = [tt[i] - tcur[i] for i in range(113)]
                    if max(abs(x) for x in rr) < mp.mpf("1e-43"):
                        break
                    for i in range(113):
                        s = mp.mpf(0)
                        for j in range(113):
                            s += G0_inv[i, j] * rr[j]
                        tc[i] += s
                Vc, _, Gc = _vtg(tc)
                Ve = Vc + xi_hat / 2
                Gi = Gc ** (-1)
                Kvc = [-tc[i] / (2 * Ve) for i in range(113)]
                Kmc = mp.zeros(113, 113)
                for r in range(113):
                    for c in range(113):
                        Kmc[r, c] = (-Gi[r, c] + tc[r] * tc[c] / (2 * Ve)) / (4 * Ve)
                Kic = Kmc ** (-1)
            else:
                Ve, Kvc, Kic = Veff0, Kv, K_inv
            Wr, Wi = -w0_m, mp.mpf(0)
            dWr, dWi = [mp.mpf(0)] * 113, [mp.mpf(0)] * 113
            for j in range(113):
                dtj = dt134 if j == idx_134 else mp.mpf(0)
                dcj = dc134 if j == idx_134 else mp.mpf(0)
                fac = A_exp[j] * mp.exp(-a_m[j] * dtj)
                tr = fac * mp.cos(-a_m[j] * dcj); ti = fac * mp.sin(-a_m[j] * dcj)
                Wr += tr; Wi += ti
                dWr[j] = -a_m[j] * tr; dWi[j] = -a_m[j] * ti
            DWr = mp.matrix([dWr[j] + Kvc[j] * Wr for j in range(113)])
            DWi = mp.matrix([dWi[j] + Kvc[j] * Wi for j in range(113)])
            return ((DWr.T * Kic * DWr)[0] + (DWi.T * Kic * DWi)[0] - 3 * (Wr ** 2 + Wi ** 2)) / (Ve ** 2)

        h = mp.mpf("1e-12")
        V0 = _V_raw(mp.mpf(0), mp.mpf(0))
        fd_tt = (_V_raw(h, mp.mpf(0)) - 2 * V0 + _V_raw(-h, mp.mpf(0))) / (h ** 2)
        fd_cc = (_V_raw(mp.mpf(0), h) - 2 * V0 + _V_raw(mp.mpf(0), -h)) / (h ** 2)
        rel_tt = float(abs(fd_tt - H_tt_134) / abs(H_tt_134))
        rel_cc = float(abs(fd_cc - H_cc_134) / abs(H_cc_134))
        assert rel_tt < 1e-18 and rel_cc < 1e-18

    out = {
        "schema_version": "wave25_b10_k4a_zero_import_crosscheck_v1",
        "ast_import_audit": ast_check,
        "k1_crosscheck": {
            "all_even_both_champions_verified": len(ae_passes),
            "exact_Np_eq_K_and_Kp_zero_and_Q_le_113_over_2": True,
            "two_shell_gs_rel_diff": abs(gs_2_chk - pae["two_shell_gs"]) / pae["two_shell_gs"],
        },
        "k2_crosscheck": {
            "primal_fan_sha256_verified": True,
            "d152_whitney_Sym_k_and_all26_frozen": True,
            "G16_det_neg_15_and_snf_verified": True,
            "discriminant_Z15_size_checked": len(seen),
            "nonzero_isotropic_count": 0,
        },
        "k3_crosscheck": {
            "exact_full_113_R_star_181_over_28_verified": True,
            "exact_E134_farkas_lb_18_verified": True,
            "mpmath_50dps_noscale_rel_err": ns_rel,
            "mpmath_50dps_E134_H_tt_fd_rel_err": rel_tt,
            "mpmath_50dps_E134_H_cc_fd_rel_err": rel_cc,
        },
        "all_crosschecks_passed": True,
    }
    out_path = LANE_DIR / "results/k4a_zero_import_crosscheck.json"
    sha = _strict_dump(out_path, out)
    print(f"[K4a] Wrote {out_path.name} sha256={sha[:16]}... ALL_PASSED=True fd_tt134={rel_tt:.2e} fd_cc134={rel_cc:.2e}")
    return out


if __name__ == "__main__":
    run_k4a()
