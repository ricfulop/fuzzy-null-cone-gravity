"""B5 Symmetric Sublattice PFV Search, Exact Orientifold O7/O5/O3 Analyzer, and Chiral Tadpole Scorer.

Pure Python int / Fraction arithmetic; zero external paid or remote services.
Matches DKMMR (2107.09064) / MMNS (2406.13751) / B2 (48f903c) conventions exactly.
"""
from __future__ import annotations

from fractions import Fraction as Fr
import itertools
from math import gcd, isqrt
from pathlib import Path
import sys
from typing import Any

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import b5_solver as B5


def contract_cubic(cubic: list[list[list[int]]], m: list[int] | tuple[int, ...]) -> list[list[int]]:
    d = len(m)
    return [[sum(cubic[i][j][k] * m[k] for k in range(d)) for j in range(d)] for i in range(d)]


def period_shifts(
    cubic: list[list[list[int]]],
    c2: list[int],
    m: list[int] | tuple[int, ...],
) -> tuple[list[Fr], Fr]:
    d = len(m)
    lin = []
    for i in range(d):
        row = [cubic[min(i, j)][max(i, j)][max(i, j)] % 2 for j in range(d)]
        lin.append(Fr(sum(r * mv for r, mv in zip(row, m)), 2))
    const = Fr(sum(c * mv for c, mv in zip(c2, m)), 24)
    return lin, const


def verify_pfv_exact(
    cubic: list[list[list[int]]],
    c2: list[int],
    mori: list[list[int]],
    m: list[int] | tuple[int, ...],
    k: list[int] | tuple[int, ...],
    l_budget: Fr,
) -> dict[str, Any]:
    d = len(c2)
    m_int = [int(x) for x in m]
    k_int = [int(x) for x in k]
    N = contract_cubic(cubic, m_int)
    det_n = B5._mat_det_4(N)
    q_val = Fr(-sum(mv * kv for mv, kv in zip(m_int, k_int)), 2)
    lin, const = period_shifts(cubic, c2, m_int)
    p_vec = None
    p_solves = False
    k_dot_p = None
    cone_margin = None
    cone_ok = False
    if det_n != 0:
        p_vec = B5.solve_q(N, k_int)
        res = [sum(Fr(N[i][j]) * p_vec[j] for j in range(d)) - Fr(k_int[i]) for i in range(d)]
        p_solves = all(r == 0 for r in res)
        k_dot_p = sum(Fr(kv) * pv for kv, pv in zip(k_int, p_vec))
        pairings = [sum(Fr(ni) * pv for ni, pv in zip(row, p_vec)) for row in mori]
        cone_margin = min(pairings)
        cone_ok = cone_margin > 0
    checks = {
        "n_invertible": det_n != 0,
        "p_solves": p_solves,
        "k_dot_p_zero": k_dot_p == 0,
        "cone_interior": cone_ok,
        "linear_shift_integral": all(x.denominator == 1 for x in lin),
        "constant_shift_integral": const.denominator == 1,
        "tadpole_positive": q_val > 0,
        "tadpole_within_budget": q_val <= l_budget,
    }
    return {
        "M": m_int,
        "K_pub": k_int,
        "det_N": det_n,
        "p": [str(x) for x in p_vec] if p_vec is not None else None,
        "cone_margin": str(cone_margin) if cone_margin is not None else None,
        "Q_PFV": str(q_val),
        "L_budget": str(l_budget),
        "all_even_M": all(x % 2 == 0 for x in m_int),
        "all_even_K": all(x % 2 == 0 for x in k_int),
        "checks": checks,
        "all_pass": all(checks.values()),
    }


def _primitive_int_vec(v: list[Fr]) -> list[int]:
    lcm_d = 1
    for x in v:
        lcm_d = lcm_d * x.denominator // gcd(lcm_d, x.denominator)
    ints = [int(x * lcm_d) for x in v]
    g = gcd(*[abs(x) for x in ints if x != 0])
    return [x // g for x in ints]


def search_symmetric_pfv(
    cubic: list[list[list[int]]],
    c2: list[int],
    mori: list[list[int]],
    G_div: list[list[Fr]],
    l_budget: Fr,
    m_max_abs: int = 8,
    m_max_l1: int = 20,
    k_max_abs: int = 6,
    m_parity: str = "even_M_sublattice",
) -> dict[str, Any]:
    """Search exact PFVs restricted to the H^3_- (+1 eigenspace of G_div) sublattice.

    For det(G) = -1, kept LCS complex-structure moduli satisfy G_div p = p and fluxes
    satisfy G_div M = M, G_div^T K = K. Supports both dim(+1)=4 (G_div = I) and dim(+1)=3.
    """
    d = len(c2)
    m_basis = [_primitive_int_vec(v) for v in B5.nullspace_q([[G_div[i][j] - int(i == j) for j in range(4)] for i in range(4)], 4)]
    k_basis = [_primitive_int_vec(v) for v in B5.nullspace_q([[G_div[j][i] - int(i == j) for j in range(4)] for i in range(4)], 4)]
    dim_sym = len(m_basis)
    assert dim_sym == len(k_basis)

    # Check if G_div preserves the cubic
    pres_cubic = True
    for i in range(4):
        for j in range(i, 4):
            for k in range(j, 4):
                val = sum(
                    G_div[a][i] * G_div[b][j] * G_div[c_][k] * cubic[a][b][c_]
                    for a in range(4) for b in range(4) for c_ in range(4)
                )
                if val != cubic[i][j][k]:
                    pres_cubic = False
                    break
            if not pres_cubic:
                break
        if not pres_cubic:
            break

    if dim_sym == 0:
        return {"dim_sym": 0, "preserves_cubic": pres_cubic, "certified_count": 0, "hits": []}

    # Generate candidate M vectors in span(m_basis) within box
    step = 2 if m_parity == "even_M_sublattice" else 1
    if dim_sym == 4:
        m_cands = []
        for m_tup in itertools.product(range(-m_max_abs, m_max_abs + 1, step), repeat=4):
            fnz = next((x for x in m_tup if x != 0), 0)
            if fnz <= 0 or sum(abs(x) for x in m_tup) > m_max_l1:
                continue
            m_cands.append(list(m_tup))
    else:
        # Express basis in coordinates via bounded integer combinations (dim_sym <= 3)
        c_bound = m_max_abs
        seen_m: set[tuple[int, ...]] = set()
        m_cands = []
        for coeffs in itertools.product(range(-c_bound, c_bound + 1), repeat=dim_sym):
            if all(c == 0 for c in coeffs):
                continue
            M = [sum(coeffs[r] * m_basis[r][j] for r in range(dim_sym)) for j in range(4)]
            if max(abs(x) for x in M) > m_max_abs or sum(abs(x) for x in M) > m_max_l1:
                continue
            if m_parity == "even_M_sublattice" and any(x % 2 != 0 for x in M):
                continue
            fnz = next((x for x in M if x != 0), 0)
            if fnz <= 0:
                continue
            mt = tuple(M)
            if mt not in seen_m:
                seen_m.add(mt)
                m_cands.append(M)

    # Pre-generate K candidates in span(k_basis) when dim_sym < 4; for dim_sym == 4 solve quadratic in K_3!
    a_mod2 = [[cubic[min(i, j)][max(i, j)][max(i, j)] % 2 for j in range(4)] for i in range(4)]
    hits: list[dict[str, Any]] = []
    m_shift_ok = 0
    m_invertible = 0

    if dim_sym < 4:
        seen_k: set[tuple[int, ...]] = set()
        k_cands = []
        for coeffs in itertools.product(range(-k_max_abs, k_max_abs + 1), repeat=dim_sym):
            if all(c == 0 for c in coeffs):
                continue
            K = [sum(coeffs[r] * k_basis[r][j] for r in range(dim_sym)) for j in range(4)]
            if max(abs(x) for x in K) > k_max_abs:
                continue
            kt = tuple(K)
            if kt not in seen_k:
                seen_k.add(kt)
                k_cands.append(K)

    for M in m_cands:
        if sum(c * mv for c, mv in zip(c2, M)) % 24 != 0:
            continue
        if any(sum(a_mod2[i][j] * M[j] for j in range(4)) % 2 != 0 for i in range(4)):
            continue
        m_shift_ok += 1
        N = contract_cubic(cubic, M)
        det_n = B5._mat_det_4(N)
        if det_n == 0:
            continue
        m_invertible += 1

        # Exact inverse of N once per M
        A = [[Fr(x) for x in N[r]] + [Fr(int(r == c)) for c in range(4)] for r in range(4)]
        for col in range(4):
            piv = next(r for r in range(col, 4) if A[r][col] != 0)
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]
            A[col] = [x / pv for x in A[col]]
            for r in range(4):
                if r != col and A[r][col]:
                    f = A[r][col]
                    A[r] = [x - f * y for x, y in zip(A[r], A[col])]
        N_inv = [row[4:] for row in A]

        if dim_sym < 4:
            for K in k_cands:
                q2 = -sum(M[i] * K[i] for i in range(4))
                if q2 <= 0 or Fr(q2, 2) > l_budget:
                    continue
                if sum(Fr(K[i]) * N_inv[i][j] * Fr(K[j]) for i in range(4) for j in range(4)) != 0:
                    continue
                p = [sum(N_inv[i][j] * Fr(K[j]) for j in range(4)) for i in range(4)]
                if all(sum(Fr(mg[i]) * p[i] for i in range(4)) > 0 for mg in mori):
                    # Verify G_div p == p
                    if [sum(G_div[i][j] * p[j] for j in range(4)) for i in range(4)] == p:
                        rec = verify_pfv_exact(cubic, c2, mori, M, K, l_budget)
                        assert rec["all_pass"]
                        hits.append(rec)
        else:
            q33 = N_inv[3][3]
            for k0, k1, k2 in itertools.product(range(-k_max_abs, k_max_abs + 1), repeat=3):
                b_q = 2 * (N_inv[3][0] * k0 + N_inv[3][1] * k1 + N_inv[3][2] * k2)
                c_q = (
                    N_inv[0][0] * k0 * k0 + N_inv[1][1] * k1 * k1 + N_inv[2][2] * k2 * k2
                    + 2 * N_inv[0][1] * k0 * k1 + 2 * N_inv[0][2] * k0 * k2 + 2 * N_inv[1][2] * k1 * k2
                )
                k3_list: list[int] = []
                if q33 == 0:
                    if b_q == 0:
                        if c_q == 0:
                            k3_list = list(range(-k_max_abs, k_max_abs + 1))
                    else:
                        r = -c_q / b_q
                        if r.denominator == 1 and -k_max_abs <= r.numerator <= k_max_abs:
                            k3_list = [int(r.numerator)]
                else:
                    disc = b_q * b_q - 4 * q33 * c_q
                    if disc >= 0:
                        num = disc.numerator * disc.denominator
                        sq = isqrt(num)
                        if sq * sq == num:
                            sqf = Fr(sq, disc.denominator)
                            for r in ((-b_q - sqf) / (2 * q33), (-b_q + sqf) / (2 * q33)):
                                if r.denominator == 1 and -k_max_abs <= r.numerator <= k_max_abs:
                                    ri = int(r.numerator)
                                    if ri not in k3_list:
                                        k3_list.append(ri)
                for k3 in k3_list:
                    if k0 == 0 and k1 == 0 and k2 == 0 and k3 == 0:
                        continue
                    K = [k0, k1, k2, k3]
                    q2 = -sum(M[i] * K[i] for i in range(4))
                    if q2 <= 0 or Fr(q2, 2) > l_budget:
                        continue
                    p = [sum(N_inv[i][j] * Fr(K[j]) for j in range(4)) for i in range(4)]
                    if all(sum(Fr(mg[i]) * p[i] for i in range(4)) > 0 for mg in mori):
                        rec = verify_pfv_exact(cubic, c2, mori, M, K, l_budget)
                        assert rec["all_pass"]
                        hits.append(rec)

    hits.sort(key=lambda r: (Fr(r["Q_PFV"]), -Fr(r["cone_margin"]), r["M"], r["K_pub"]))
    all_even_mk = [r for r in hits if r["all_even_M"] and r["all_even_K"]]
    return {
        "dim_sym": dim_sym,
        "preserves_cubic": pres_cubic,
        "m_parity": m_parity,
        "m_candidates_tested": len(m_cands),
        "m_shift_ok": m_shift_ok,
        "m_invertible": m_invertible,
        "certified_count": len(hits),
        "min_Q_PFV": hits[0]["Q_PFV"] if hits else None,
        "min_Q_all_even_MK": all_even_mk[0]["Q_PFV"] if all_even_mk else None,
        "top_hits": hits[:15],
        "top_all_even_MK": all_even_mk[:10],
    }


def analyze_orientifold_on_frst(
    pdata: dict[str, Any],
    iv: dict[str, Any],
    perm: dict[int, int],
    cones: list[tuple[int, int, int, int]],
    h11: int,
    h21: int,
    h11_minus: int,
    h21_plus: int,
) -> dict[str, Any]:
    """Compute exact smoothness, O7_bulk, O3 fixed points, O5 absence, and Lefschetz checksum."""
    n_pts = pdata["n_pts"]
    active = pdata["active"]
    tight = pdata["tight"]
    vM = pdata["vM"]
    G = iv["matrix"]

    bad2 = [
        (a, b) for cn in cones for a, b in itertools.combinations(cn, 2)
        if B5.cone_gcd_2(n_pts[a], n_pts[b]) > 1 and len(tight[a] & tight[b]) >= 2
    ]
    bad3 = [
        (a, b, d) for cn in cones for a, b, d in itertools.combinations(cn, 3)
        if B5.cone_gcd_3(n_pts[a], n_pts[b], n_pts[d]) > 1 and len(tight[a] & tight[b] & tight[d]) >= 2
    ]

    ring = B5.IntersectionRing(n_pts, cones)
    non_int = [
        i for i in active
        if ring.kappa(i, i, i).denominator != 1 or ring.c2_dot(i).denominator != 1
    ]

    lefschetz_target = 2 * (2 + h11 + h21 - 2 * h11_minus - 2 * h21_plus)
    L_expected = Fr(lefschetz_target, 4)

    out: dict[str, Any] = {
        "cones_count": len(cones),
        "bad2_meet_X": len(set(bad2)),
        "bad3_meet_X": len(set(bad3)),
        "non_integral_c3_c2": len(non_int),
        "lefschetz_target_chi": lefschetz_target,
        "L_expected": str(L_expected),
    }

    if iv["det"] == -1 and iv["trace"] == 2:
        # Rank-1 M^- eigenspace: single primitive u0
        cols = [[int(i == j) - G[i][j] for i in range(4)] for j in range(4)]
        nz = next(col for col in cols if any(col))
        gu = gcd(*[abs(x) for x in nz])
        u0 = tuple(x // gu for x in nz)
        idx_nz = next(k for k in range(4) if u0[k] != 0)
        g_step = gcd(*[abs(col[idx_nz] // u0[idx_nz]) for col in cols])

        w_pos = {i: B5.dot(u0, n_pts[i]) for i in active if B5.dot(u0, n_pts[i]) > 0}
        w_neg = {i: -B5.dot(u0, n_pts[i]) for i in active if B5.dot(u0, n_pts[i]) < 0}

        def eval_chi(weights: dict[int, int]) -> Fr:
            c3 = Fr(0)
            tri_seen = {
                tuple(sorted((i, j, k)))
                for cn in cones for i, j, k in itertools.combinations(cn, 3)
                if i in weights and j in weights and k in weights
            }
            pairs = {
                tuple(sorted((a, b)))
                for cn in cones for a, b in itertools.combinations(cn, 2)
                if a in weights and b in weights
            }
            for i in weights:
                c3 += weights[i] ** 3 * ring.kappa(i, i, i)
            for a, b in pairs:
                c3 += (
                    3 * weights[a] ** 2 * weights[b] * ring.kappa(a, a, b)
                    + 3 * weights[a] * weights[b] ** 2 * ring.kappa(a, b, b)
                )
            for a, b, c in tri_seen:
                c3 += 6 * weights[a] * weights[b] * weights[c] * ring.kappa(a, b, c)
            c2v = sum((weights[i] * ring.c2_dot(i) for i in weights), Fr(0))
            return c3 + c2v

        chi_pos = eval_chi(w_pos)
        chi_neg = eval_chi(w_neg)
        assert chi_pos == chi_neg, f"Linear equivalence mismatch: {chi_pos} vs {chi_neg}"
        chi_o7 = int(chi_pos) * g_step

        # Cross 2-cones meeting X between u0>0 and u0<0
        cross_2 = sorted({
            (min(a, b), max(a, b))
            for cn in cones for a, b in itertools.combinations(cn, 2)
            if ((a in w_pos and b in w_neg) or (b in w_pos and a in w_neg)) and len(tight[a] & tight[b]) >= 2
        })

        # Fixed 2-cones with g_tau = 2 yielding isolated O3 points at t^{u0} = -1
        f2 = sorted({
            tuple(sorted(e))
            for cn in cones for e in itertools.combinations(cn, 2)
            if set(perm[x] for x in e) == set(e) and len(tight[e[0]] & tight[e[1]]) >= 2
        })
        m_pts_for_o3 = [(0, 0, 0, 0)] + [tuple(x) for x in vM]
        o3_2cones = []
        n_o3 = 0
        for e in f2:
            if perm[e[0]] == e[1]:
                continue  # swapped pair lies inside P_+ - P_- = 0
            cn_unit = next(
                (cn for cn in cones if set(e) <= set(cn) and abs(B5._mat_det_4([list(n_pts[x]) for x in cn])) == 1),
                None,
            )
            if cn_unit is None:
                continue
            C_inv = B5._mat_inv_int_4([list(n_pts[x]) for x in cn_unit])
            m_basis = [[C_inv[r][k] for r in range(4)] for k, x in enumerate(cn_unit) if x not in e]
            ratios = []
            for m in m_basis:
                img = [m[r] - sum(G[r][c] * m[c] for c in range(4)) for r in range(4)]
                ratios.append(img[idx_nz] // u0[idx_nz])
            g_tau = gcd(*[abs(r) for r in ratios]) if any(ratios) else 0
            if g_tau == 2:
                # Surviving monomials at x_a = x_b = 0
                va, vb = n_pts[e[0]], n_pts[e[1]]
                surv = [m for m in m_pts_for_o3 if B5.dot(m, va) == -1 and B5.dot(m, vb) == -1]
                # Degree along O_e / u0: take any complementary basis vector m_perp of M_e/Z u0
                # For 2 surviving monomials m1, m2, deg = |det/gcd| along M_e / Z u0!
                assert len(surv) == 2, f"Expected 2 monomials on edge 2-cone {e}, got {surv}"
                diff_m = [surv[1][c] - surv[0][c] for c in range(4)]
                # Check primitive index in M_e / Z u0: express diff_m in m_basis = [m_a, m_b]
                # Since M_e is rank 2 spanned by m_basis (2 vectors), solve m_basis^T c = diff_m and u0 = m_basis^T c_u
                # Actually even simpler: diff_m ^ u0 in M_e has index = gcd of 2x2 minors of [diff_m, u0] / gcd of 2x2 minors of m_basis!
                g_du = gcd(*[abs(diff_m[i] * u0[j] - diff_m[j] * u0[i]) for i, j in itertools.combinations(range(4), 2)])
                g_mb = gcd(*[abs(m_basis[0][i] * m_basis[1][j] - m_basis[0][j] * m_basis[1][i]) for i, j in itertools.combinations(range(4), 2)])
                assert g_du % g_mb == 0
                deg = g_du // g_mb
                n_o3 += deg
                o3_2cones.append({"cone_2": list(e), "surviving_monomials": [list(m) for m in surv], "o3_count": deg})

        out.update({
            "u0": list(u0),
            "g_step_M": g_step,
            "chi_top_O7_bulk": chi_o7,
            "cross_2cones_meet_X": cross_2,
            "o3_from_g2_2cones": o3_2cones,
            "N_O3": n_o3,
            "O5_curves_count": 0,
            "total_fixed_chi": chi_o7 + n_o3,
            "lefschetz_checksum_match": (chi_o7 + n_o3 == lefschetz_target),
            "L_true": str(Fr(chi_o7 + n_o3, 4)),
        })

    # Also check which P^2 / dP1 rays exist in this FRST
    p2_in_frst = []
    dp1_in_frst = []
    for s in pdata["two_face_rays"]:
        c3 = ring.kappa(s, s, s)
        c2 = ring.c2_dot(s)
        nbrs = sorted(ring.link.get(frozenset([s]), set()))
        if c3 == 9 and c2 == -3 and len(nbrs) == 3:
            p2_in_frst.append({"ray": s, "fixed": perm[s] == s, "link": nbrs})
        elif c3 == 8 and c2 == -4 and len(nbrs) == 4:
            dp1_in_frst.append({"ray": s, "fixed": perm[s] == s, "link": nbrs})
    out["p2_in_frst"] = p2_in_frst
    out["dp1_in_frst"] = dp1_in_frst
    return out
