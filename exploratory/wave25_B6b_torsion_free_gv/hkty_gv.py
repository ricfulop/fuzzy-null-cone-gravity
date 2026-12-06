"""Exact-Fraction multi-parameter HKTY Picard-Fuchs Frobenius genus-0 GV solver,
multi-cover Li_2 exponential series, and multi-shell F-term saddle evaluator
for Wave 25 Lane B6b.
"""

from __future__ import annotations

import math
from fractions import Fraction
from typing import Any

import mpmath as mp

from toric_geometry import (
    enumerate_dual_kahler_cone,
    extreme_rays_of_kahler_cone,
    lp_max_p_ref_for_action,
)


def solve_hkty_gv_nd(
    glsm_B: list[list[int]],
    kappa: list[list[list[int]]],
    w_q_list: list[tuple[int, tuple[int, ...]]],
    p_ref: list[int],
    S_max: int,
) -> dict[str, Any]:
    """Compute exact integer genus-0 GV invariants n_q for q in w_q_list via HKTY Frobenius.

    Handles both non-negative and negative GLSM charge entries ell_r(q) < 0
    using exact Gamma-residue logarithmic derivatives around rho = 0.
    Uses exact Python Fraction arithmetic throughout.
    """
    N = len(glsm_B)
    d = len(glsm_B[0])
    weights = {q: w for w, q in w_q_list}
    q_list = [q for _, q in w_q_list]
    zero_pt = tuple([0] * d)

    max_m0 = max(
        [sum(sum(glsm_B[r][a] * q[a] for a in range(d)) for r in range(N)) for q in q_list] + [0]
    )
    max_lv = max(
        [abs(sum(glsm_B[r][a] * q[a] for a in range(d))) for q in q_list for r in range(N)] + [max_m0, 10]
    )
    H1 = [Fraction(0)]
    H2 = [Fraction(0)]
    for n in range(1, max_lv + 5):
        H1.append(H1[-1] + Fraction(1, n))
        H2.append(H2[-1] + Fraction(1, n * n))

    def poly_mul(P: tuple, Q: tuple) -> tuple:
        c0 = P[0] * Q[0]
        c1 = [P[0] * Q[1][a] + Q[0] * P[1][a] for a in range(d)]
        c2 = [[Fraction(0)] * d for _ in range(d)]
        for a in range(d):
            for b in range(a, d):
                val = P[0] * Q[2][a][b] + Q[0] * P[2][a][b] + P[1][a] * Q[1][b]
                if a != b:
                    val += P[1][b] * Q[1][a]
                c2[a][b] = val
        return (c0, c1, c2)

    def poly_exp(lin: list[Fraction], quad: list[list[Fraction]]) -> tuple:
        return (
            Fraction(1),
            list(lin),
            [
                [quad[a][b] + (lin[a] * lin[b] / 2 if a == b else lin[a] * lin[b]) for b in range(d)]
                for a in range(d)
            ],
        )

    B_num = [sum(glsm_B[r][a] for r in range(N)) for a in range(d)]
    w0: dict[tuple[int, ...], Fraction] = {}
    w1: list[dict[tuple[int, ...], Fraction]] = [{} for _ in range(d)]
    w2: list[list[dict[tuple[int, ...], Fraction]]] = [[{} for _ in range(d)] for _ in range(d)]

    for q in q_list:
        ls = [sum(glsm_B[r][a] * q[a] for a in range(d)) for r in range(N)]
        m0 = sum(ls)
        if m0 < 0:
            continue
        if sum(1 for val in ls if val < 0) > 2:
            continue
        lin = [H1[m0] * B_num[a] for a in range(d)]
        quad = [[Fraction(0)] * d for _ in range(d)]
        for a in range(d):
            for b in range(a, d):
                fac = Fraction(1, 2) if a == b else Fraction(1)
                quad[a][b] -= fac * H2[m0] * B_num[a] * B_num[b]

        pref = Fraction(math.factorial(m0))
        lin_facs: list[list[int]] = []
        for r, lv in enumerate(ls):
            Br = glsm_B[r]
            if lv >= 0:
                pref /= math.factorial(lv)
                for a in range(d):
                    lin[a] -= H1[lv] * Br[a]
                    for b in range(a, d):
                        fac = Fraction(1, 2) if a == b else Fraction(1)
                        quad[a][b] += fac * H2[lv] * Br[a] * Br[b]
            else:
                mr = -lv
                pref *= ((-1) ** (mr - 1)) * math.factorial(mr - 1)
                lin_facs.append(Br)
                for a in range(d):
                    lin[a] -= H1[mr - 1] * Br[a]
                    for b in range(a, d):
                        fac = Fraction(1, 2) if a == b else Fraction(1)
                        # Exact Gamma(1+eps)/Gamma(1-m_r+eps): ln prod_{j=1}^{m_r-1}(1 - eps/j) = -H1*eps - (H2/2)*eps^2 (XB6B-m1)
                        quad[a][b] -= fac * H2[mr - 1] * Br[a] * Br[b]

        poly = poly_exp(lin, quad)
        for v in lin_facs:
            poly = poly_mul(poly, (Fraction(0), [Fraction(x) for x in v], [[Fraction(0)] * d for _ in range(d)]))

        if poly[0] != 0:
            w0[q] = pref * poly[0]
        for a in range(d):
            if poly[1][a] != 0:
                w1[a][q] = pref * poly[1][a]
            for b in range(a, d):
                val = pref * poly[2][a][b]
                if val != 0:
                    w2[a][b][q] = val
                    w2[b][a][q] = val

    def add_q(k1: tuple[int, ...], k2: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(k1[i] + k2[i] for i in range(d))

    def sub_q(k1: tuple[int, ...], k2: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(k1[i] - k2[i] for i in range(d))

    def mul_s(A: dict[tuple[int, ...], Fraction], B: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
        res: dict[tuple[int, ...], Fraction] = {}
        for k1, v1 in A.items():
            w1v = weights[k1]
            for k2, v2 in B.items():
                if w1v + weights[k2] <= S_max:
                    k = add_q(k1, k2)
                    res[k] = res.get(k, Fraction(0)) + v1 * v2
        return {k: v for k, v in res.items() if v != 0}

    def inv_s(A: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
        a0 = A[zero_pt]
        res: dict[tuple[int, ...], Fraction] = {zero_pt: Fraction(1) / a0}
        by_w: dict[int, list[tuple[tuple[int, ...], Fraction]]] = {}
        for k, v in A.items():
            if k != zero_pt:
                by_w.setdefault(weights[k], []).append((k, v))
        qs_by_w: dict[int, list[tuple[int, ...]]] = {}
        for wt, qq in w_q_list:
            if wt > 0:
                qs_by_w.setdefault(wt, []).append(qq)
        for wt in range(1, S_max + 1):
            for q in qs_by_w.get(wt, []):
                s = Fraction(0)
                for ww in range(1, wt + 1):
                    for k1, v1 in by_w.get(ww, []):
                        k2 = sub_q(q, k1)
                        if k2 in res:
                            s += v1 * res[k2]
                if s != 0:
                    res[q] = -s / a0
        return res

    inv_w0 = inv_s(w0)
    phi = [mul_s(w1[a], inv_w0) for a in range(d)]

    # Invert mirror map Q_a = z_a exp(phi_a(z)) via graded L_a(Q) = log(z_a / Q_a) = -phi_a(Q * exp(L))
    # Maintain y_pos[a] = exp(L_a(Q)), y_neg[a] = exp(-L_a(Q)) and cached powers (y^k) per weight step.
    def exp_trunc(arg: dict[tuple[int, ...], Fraction], max_w: int) -> dict[tuple[int, ...], Fraction]:
        ep: dict[tuple[int, ...], Fraction] = {zero_pt: Fraction(1)}
        term: dict[tuple[int, ...], Fraction] = {zero_pt: Fraction(1)}
        for m in range(1, max_w + 1):
            nxt: dict[tuple[int, ...], Fraction] = {}
            for k1, v1 in term.items():
                w1v = weights[k1]
                for k2, v2 in arg.items():
                    if w1v + weights[k2] <= max_w:
                        kk = add_q(k1, k2)
                        nxt[kk] = nxt.get(kk, Fraction(0)) + v1 * v2 / m
            term = {kk: vv for kk, vv in nxt.items() if vv != 0}
            if not term:
                break
            for kk, vv in term.items():
                ep[kk] = ep.get(kk, Fraction(0)) + vv
        return {k: v for k, v in ep.items() if v != 0}

    def mul_trunc(A: dict[tuple[int, ...], Fraction], B: dict[tuple[int, ...], Fraction], max_w: int) -> dict[tuple[int, ...], Fraction]:
        res: dict[tuple[int, ...], Fraction] = {}
        for k1, v1 in A.items():
            w1v = weights[k1]
            for k2, v2 in B.items():
                if w1v + weights[k2] <= max_w:
                    kk = add_q(k1, k2)
                    res[kk] = res.get(kk, Fraction(0)) + v1 * v2
        return {k: v for k, v in res.items() if v != 0}

    L_of_Q: list[dict[tuple[int, ...], Fraction]] = [{} for _ in range(d)]
    for wt in range(1, S_max + 1):
        # Precompute y_pos[b], y_neg[b] truncated to weight (wt - 1) once per weight step
        rem_cap = wt - 1
        y_pow_cache: dict[tuple[int, int, int], dict[tuple[int, ...], Fraction]] = {}

        def get_y_pow(b: int, exp_k: int, cap_w: int) -> dict[tuple[int, ...], Fraction]:
            if exp_k == 0 or cap_w == 0:
                return {zero_pt: Fraction(1)}
            key = (b, exp_k, cap_w)
            if key in y_pow_cache:
                return y_pow_cache[key]
            base_arg = {
                kk: (exp_k * vv) for kk, vv in L_of_Q[b].items() if weights[kk] <= cap_w
            }
            val = exp_trunc(base_arg, cap_w) if base_arg else {zero_pt: Fraction(1)}
            y_pow_cache[key] = val
            return val

        # Collect distinct q across all phi[a] with 1 <= w(q) <= wt
        q_needed = {
            q
            for a in range(d)
            for q in phi[a]
            if 1 <= weights[q] <= wt
        }
        z_prod_at_wt: dict[tuple[int, ...], Fraction] = {}
        for q in q_needed:
            rem_w = wt - weights[q]
            if rem_w == 0:
                z_prod_at_wt[q] = Fraction(1)
                continue
            cur = {zero_pt: Fraction(1)}
            for b in range(d):
                if q[b] != 0:
                    cur = mul_trunc(cur, get_y_pow(b, q[b], rem_w), rem_w)
            # We only need the total coefficients of weight == rem_w! Wait: multiplying shifted by q gives total weight wt.
            # Store dict of weight==rem_w entries? Wait: different q produce different shifted nq = q + kk!
            z_prod_at_wt[q] = cur  # type: ignore[assignment]

        new_L: list[dict[tuple[int, ...], Fraction]] = [{} for _ in range(d)]
        for a in range(d):
            for q, coeff in phi[a].items():
                wq = weights[q]
                if wq == 0 or wq > wt:
                    continue
                rem_w = wt - wq
                if rem_w == 0:
                    new_L[a][q] = new_L[a].get(q, Fraction(0)) - coeff
                else:
                    prod = z_prod_at_wt[q]  # type: ignore[index]
                    for kk, vv in prod.items():  # type: ignore[attr-defined]
                        if weights[kk] == rem_w:
                            nq = add_q(q, kk)
                            new_L[a][nq] = new_L[a].get(nq, Fraction(0)) - coeff * vv
        for a in range(d):
            for k, v in new_L[a].items():
                if v != 0:
                    L_of_Q[a][k] = v

    # Precompute final y^k cache up to S_max for subst_z_to_Q
    final_y_cache: dict[tuple[int, int, int], dict[tuple[int, ...], Fraction]] = {}

    def get_final_y_pow(b: int, exp_k: int, cap_w: int) -> dict[tuple[int, ...], Fraction]:
        if exp_k == 0 or cap_w == 0:
            return {zero_pt: Fraction(1)}
        key = (b, exp_k, cap_w)
        if key in final_y_cache:
            return final_y_cache[key]
        base_arg = {
            kk: (exp_k * vv) for kk, vv in L_of_Q[b].items() if weights[kk] <= cap_w
        }
        val = exp_trunc(base_arg, cap_w) if base_arg else {zero_pt: Fraction(1)}
        final_y_cache[key] = val
        return val

    z_sub_cache: dict[tuple[int, ...], dict[tuple[int, ...], Fraction]] = {}

    def subst_z_to_Q(F_z: dict[tuple[int, ...], Fraction]) -> dict[tuple[int, ...], Fraction]:
        res: dict[tuple[int, ...], Fraction] = {}
        for q, coeff in F_z.items():
            wq = weights[q]
            if wq == 0:
                res[q] = res.get(q, Fraction(0)) + coeff
                continue
            rem_w = S_max - wq
            if q not in z_sub_cache:
                cur = {zero_pt: Fraction(1)}
                for b in range(d):
                    if q[b] != 0:
                        cur = mul_trunc(cur, get_final_y_pow(b, q[b], rem_w), rem_w)
                z_sub_cache[q] = cur
            for kk, vv in z_sub_cache[q].items():
                nq = add_q(q, kk)
                res[nq] = res.get(nq, Fraction(0)) + coeff * vv
        return res

    dF_dt: list[dict[tuple[int, ...], Fraction]] = []
    for c in range(d):
        s_z: dict[tuple[int, ...], Fraction] = {}
        for a in range(d):
            if kappa[a][a][c] != 0:
                term = mul_s(w2[a][a], inv_w0)
                p_sq = mul_s(phi[a], phi[a])
                for k, v in term.items():
                    s_z[k] = s_z.get(k, Fraction(0)) + kappa[a][a][c] * v
                for k, v in p_sq.items():
                    s_z[k] = s_z.get(k, Fraction(0)) - kappa[a][a][c] * v / 2
            for b in range(a + 1, d):
                if kappa[a][b][c] != 0:
                    term = mul_s(w2[a][b], inv_w0)
                    p_ab = mul_s(phi[a], phi[b])
                    for k, v in term.items():
                        s_z[k] = s_z.get(k, Fraction(0)) + kappa[a][b][c] * v
                    for k, v in p_ab.items():
                        s_z[k] = s_z.get(k, Fraction(0)) - kappa[a][b][c] * v
        dF_dt.append(subst_z_to_Q(s_z))

    a_q: dict[tuple[int, ...], Fraction] = {}
    bad_integrability: list[tuple[int, ...]] = []
    for wt, q in w_q_list:
        if wt == 0:
            continue
        vals: set[Fraction] = set()
        zero_bad = False
        for c in range(d):
            v = dF_dt[c].get(q, Fraction(0))
            if q[c] == 0:
                if v != 0:
                    zero_bad = True
            else:
                vals.add(v / q[c])
        if zero_bad or len(vals) > 1:
            bad_integrability.append(q)
        else:
            a_q[q] = next(iter(vals))

    n_gv: dict[tuple[int, ...], int] = {}
    non_integer_gv: list[tuple[tuple[int, ...], str]] = []
    if not bad_integrability:
        for wt, q in w_q_list:
            if wt == 0:
                continue
            sub = Fraction(0)
            g = 0
            for x in q:
                g = math.gcd(g, abs(x))
            for k in range(2, g + 1):
                if g % k == 0:
                    sub += Fraction(n_gv[tuple(x // k for x in q)], k ** 3)
            nq = a_q[q] - sub
            if nq.denominator != 1:
                non_integer_gv.append((q, str(nq)))
            else:
                n_gv[q] = int(nq)

    return {
        "p_ref": list(p_ref),
        "S_max": S_max,
        "total_lattice_classes": len(w_q_list) - 1,
        "bad_integrability_count": len(bad_integrability),
        "non_integer_gv_count": len(non_integer_gv),
        "nonzero_gv_count": sum(1 for v in n_gv.values() if v != 0),
        "n_gv": n_gv,
    }


def run_reference_benchmarks(ref_expected: dict[str, Any]) -> dict[str, Any]:
    """Verify exact HKTY solver against Quintic P^4[5] and P_{1,1,2,2,2}[8]."""
    # 1. Quintic P^4[5] (d=1)
    q_wq = [(n, (n,)) for n in range(5)]
    res_q = solve_hkty_gv_nd([[1], [1], [1], [1], [1]], [[[5]]], q_wq, [1], 4)
    q_exp = ref_expected["quintic_P4_5"]
    q_pass = (
        res_q["bad_integrability_count"] == 0
        and res_q["non_integer_gv_count"] == 0
        and res_q["n_gv"][(1,)] == q_exp["n_1"]
        and res_q["n_gv"][(2,)] == q_exp["n_2"]
        and res_q["n_gv"][(3,)] == q_exp["n_3"]
        and res_q["n_gv"][(4,)] == q_exp["n_4"]
    )

    # 2. P_{1,1,2,2,2}[8] (d=2 with negative ell_r = -2)
    p8_wq = sorted((q1 + q2, (q1, q2)) for q1 in range(5) for q2 in range(5) if q1 + q2 <= 4)
    B8 = [[0, 1], [0, 1], [1, 0], [1, 0], [1, 0], [1, -2]]
    kap8 = [[[0] * 2 for _ in range(2)] for _ in range(2)]
    kap8[0][0][0] = 8
    for p in {(0, 0, 1), (0, 1, 0), (1, 0, 0)}:
        kap8[p[0]][p[1]][p[2]] = 4
    res_p8 = solve_hkty_gv_nd(B8, kap8, p8_wq, [1, 1], 4)
    p8_exp = ref_expected["P11222_8"]
    p8_pass = (
        res_p8["bad_integrability_count"] == 0
        and res_p8["non_integer_gv_count"] == 0
        and res_p8["n_gv"][(0, 1)] == p8_exp["n_0_1"]
        and res_p8["n_gv"][(1, 0)] == p8_exp["n_1_0"]
        and res_p8["n_gv"][(1, 1)] == p8_exp["n_1_1"]
        and res_p8["n_gv"][(2, 0)] == p8_exp["n_2_0"]
        and res_p8["n_gv"][(2, 1)] == p8_exp["n_2_1"]
        and res_p8["n_gv"][(2, 2)] == p8_exp["n_2_2"]
        and res_p8["n_gv"][(3, 0)] == p8_exp["n_3_0"]
        and res_p8["n_gv"][(3, 1)] == p8_exp["n_3_1"]
        and res_p8["n_gv"][(4, 0)] == p8_exp["n_4_0"]
    )

    return {
        "all_pass": bool(q_pass and p8_pass),
        "quintic_P4_5_pass": bool(q_pass),
        "P11222_8_pass": bool(p8_pass),
        "quintic_n1_to_n4": [res_q["n_gv"][(k,)] for k in range(1, 5)],
        "p11222_8_sample": {
            "n_0_1": res_p8["n_gv"][(0, 1)],
            "n_1_0": res_p8["n_gv"][(1, 0)],
            "n_1_1": res_p8["n_gv"][(1, 1)],
            "n_2_0": res_p8["n_gv"][(2, 0)],
            "n_2_1": res_p8["n_gv"][(2, 1)],
            "n_4_0": res_p8["n_gv"][(4, 0)],
        },
    }


def audit_mori_semigroup_vs_dual_cone(
    mori_gens: list[list[int]],
    erays: list[tuple[int, ...]],
    p_witness: list[Fraction],
    n_gv: dict[tuple[int, ...], int],
    M: list[int],
    actions: tuple[Fraction, ...] = (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10)),
) -> dict[str, Any]:
    """Compare @voxel #1346 Mori-generator semigroup classes vs full saturated dual-Kahler cone."""
    max_s = max(actions)
    gens_w = [(sum((Fraction(q[i]) * p_witness[i] for i in range(4)), Fraction(0)), tuple(q)) for q in mori_gens]
    sg = {(0, 0, 0, 0)}
    frontier = [(Fraction(0), (0, 0, 0, 0))]
    while frontier:
        nf = []
        for cs, cq in frontier:
            for gs, gq in gens_w:
                if cs + gs <= max_s:
                    nq = tuple(cq[i] + gq[i] for i in range(4))
                    if nq not in sg:
                        sg.add(nq)
                        nf.append((cs + gs, nq))
        frontier = nf

    out_by_action: dict[str, Any] = {}
    for s_target in actions:
        sg_classes = sorted(
            q for q in sg if sum((Fraction(q[i]) * p_witness[i] for i in range(4)), Fraction(0)) == s_target
        )
        # Check dual cone classes in n_gv
        dual_classes = sorted(
            q
            for q in n_gv
            if sum((Fraction(q[i]) * p_witness[i] for i in range(4)), Fraction(0)) == s_target
            and all(sum(q[i] * er[i] for i in range(4)) >= 0 for er in erays)
        )
        sg_rows = [
            {"q": list(q), "M_dot_q": sum(M[i] * q[i] for i in range(4)), "n_q": n_gv[q]}
            for q in sg_classes
        ]
        extra_dual = [
            {"q": list(q), "M_dot_q": sum(M[i] * q[i] for i in range(4)), "n_q": n_gv[q]}
            for q in dual_classes
            if q not in sg_classes
        ]
        out_by_action[str(s_target)] = {
            "semigroup_count": len(sg_classes),
            "dual_cone_count": len(dual_classes),
            "semigroup_classes": sg_rows,
            "extra_saturated_dual_classes": extra_dual,
            "net_S_exact_gv": sum(r["M_dot_q"] * r["n_q"] for r in sg_rows + extra_dual),
        }
    return out_by_action


def verify_negative_ell_quad_sign_o3(m_r: int = 2) -> dict[str, Any]:
    """Verify XB6B-m1: exact O(eps^3) coefficient of Gamma(1+eps)/Gamma(1-m_r+eps) at m_r >= 2."""
    if m_r < 2:
        raise ValueError(f"m_r must be >= 2, got {m_r}")
    h1 = sum((Fraction(1, j) for j in range(1, m_r)), Fraction(0))
    h2 = sum((Fraction(1, j * j) for j in range(1, m_r)), Fraction(0))
    # Gamma(1+eps)/Gamma(1-m_r+eps) = (-1)^{m_r-1} (m_r-1)! * eps * prod_{j=1}^{m_r-1}(1 - eps/j)
    # Exact log derivative: -h1*eps - (h2/2)*eps^2 + O(eps^3), so [eps^3] after eps prefactor is quad + h1^2/2
    o3_exact = -h2 / 2 + (h1 * h1) / 2
    o3_buggy_plus_h2 = h2 / 2 + (h1 * h1) / 2
    # Also compute exact polynomial coefficient of eps^2 in prod_{j=1}^{m_r-1}(1 - eps/j)
    poly = [Fraction(1), Fraction(0), Fraction(0)]
    for j in range(1, m_r):
        inv_j = Fraction(-1, j)
        poly = [
            poly[0],
            poly[1] + inv_j * poly[0],
            poly[2] + inv_j * poly[1],
        ]
    return {
        "m_r": m_r,
        "exact_prod_eps2_coeff": str(poly[2]),
        "fixed_minus_h2_o3_coeff": str(o3_exact),
        "buggy_plus_h2_o3_coeff": str(o3_buggy_plus_h2),
        "matches_exact_o3": poly[2] == o3_exact and o3_exact != o3_buggy_plus_h2,
    }


def exact_dual_lp_max_p_ref(
    mori_gens: list[list[int]] | list[tuple[int, ...]],
    p_witness: list[Fraction],
    s_cap: Fraction,
    p_ref: list[int],
) -> Fraction:
    """Exact-Fraction max(q . p_ref) over {q in cone(mori_gens) : q . p_witness <= s_cap}."""
    best = Fraction(0)
    for g in mori_gens:
        gp = sum((Fraction(g[i]) * p_witness[i] for i in range(len(p_ref))), Fraction(0))
        if gp <= 0:
            raise ValueError(f"Non-positive Mori pairing {gp} for generator {g}")
        gr = Fraction(sum(int(g[i]) * int(p_ref[i]) for i in range(len(p_ref))))
        val = s_cap * gr / gp
        if val > best:
            best = val
    return best


def _solve_80digit_li2_saddle(
    terms: list[tuple[Fraction, int]],
    c0_init: Fraction,
    gs_2shell: float,
    s1_q: Fraction,
    A1_int: int,
    weak_gs_max: float,
    small_w0_thr: float,
    rel_shift_max: float,
    *,
    solve_covariant_dw: bool = False,
) -> dict[str, Any]:
    """80-digit multi-shell Li_2 Newton solver using -mp.log1p(-e) (XB6B-M1 & XB6B-m2)."""
    with mp.workdps(80):
        two_pi_i = 2j * mp.pi
        tau = mp.mpc(mp.mpf(c0_init.numerator) / mp.mpf(c0_init.denominator), mp.mpf(1) / mp.mpf(gs_2shell))
        converged = False
        for _ in range(50):
            f_val = mp.mpc(0)
            fp_val = mp.mpc(0)
            for sq_frac, coeff_int in terms:
                sq_mp = mp.mpf(sq_frac.numerator) / mp.mpf(sq_frac.denominator)
                c_mp = mp.mpf(coeff_int)
                e = mp.exp(two_pi_i * sq_mp * tau)
                if abs(e) >= mp.mpf("0.99"):
                    break
                f_val += sq_mp * c_mp * (-mp.log1p(-e))
                fp_val += (two_pi_i * sq_mp * sq_mp * c_mp * e) / (1 - e)
            else:
                if abs(fp_val) > mp.mpf("1e-120"):
                    step = f_val / fp_val
                    tau -= step
                    if abs(step) < mp.mpf("1e-65"):
                        converged = True
                        break
        if not converged or tau.imag <= 0:
            return {
                "converged": False,
                "gs": None,
                "w0_dkm": None,
                "tau_re": None,
                "tau_im": None,
                "residual": None,
                "hessian_abs": None,
                "gs_rel_shift_vs_2shell": None,
                "stable_pass": False,
            }

        f_chk = mp.mpc(0)
        fp_chk = mp.mpc(0)
        w_sum = mp.mpc(0)
        for sq_frac, coeff_int in terms:
            sq_mp = mp.mpf(sq_frac.numerator) / mp.mpf(sq_frac.denominator)
            c_mp = mp.mpf(coeff_int)
            e = mp.exp(two_pi_i * sq_mp * tau)
            f_chk += sq_mp * c_mp * (-mp.log1p(-e))
            fp_chk += (two_pi_i * sq_mp * sq_mp * c_mp * e) / (1 - e)
            w_sum += c_mp * mp.polylog(2, e)
        s1_mp = mp.mpf(s1_q.numerator) / mp.mpf(s1_q.denominator)
        lead_scale = abs(mp.mpf(A1_int) * two_pi_i * s1_mp * s1_mp * mp.exp(two_pi_i * s1_mp * tau))
        norm_hess = float(abs(fp_chk) / lead_scale) if lead_scale > 0 else 0.0
        ms_gs = float(1 / tau.imag)
        ms_w0_dkm = float(abs(w_sum) / ((2 * mp.pi) ** 2))
        ms_tau_re = float(tau.real)
        ms_tau_im = float(tau.imag)
        ms_residual = float(abs(f_chk) / lead_scale) if lead_scale > 0 else float(abs(f_chk))
        ms_rel_shift = abs(ms_gs - gs_2shell) / gs_2shell
        ms_stable = (
            ms_residual < 1e-25
            and norm_hess > 1e-2
            and ms_rel_shift <= rel_shift_max
            and ms_gs <= weak_gs_max
            and ms_w0_dkm <= small_w0_thr
        )
        out: dict[str, Any] = {
            "converged": True,
            "gs": ms_gs,
            "w0_dkm": ms_w0_dkm,
            "tau_re": ms_tau_re,
            "tau_im": ms_tau_im,
            "residual": ms_residual,
            "hessian_abs": norm_hess,
            "gs_rel_shift_vs_2shell": ms_rel_shift,
            "stable_pass": ms_stable,
        }
        if solve_covariant_dw:
            x, y = tau.real, tau.imag

            def _eval_dw(xv: mp.mpf, yv: mp.mpf) -> mp.mpc:
                t = mp.mpc(xv, yv)
                dwt = mp.mpc(0)
                wt = mp.mpc(0)
                for sq_frac, coeff_int in terms:
                    sq_mp = mp.mpf(sq_frac.numerator) / mp.mpf(sq_frac.denominator)
                    c_mp = mp.mpf(coeff_int)
                    e = mp.exp(two_pi_i * sq_mp * t)
                    dwt += sq_mp * c_mp * (-mp.log1p(-e))
                    wt += c_mp * mp.polylog(2, e)
                return dwt + wt / (mp.pi * yv)

            dw_conv = False
            h = mp.mpf("1e-30")
            for _ in range(35):
                f0 = _eval_dw(x, y)
                fx = (_eval_dw(x + h, y) - _eval_dw(x - h, y)) / (2 * h)
                fy = (_eval_dw(x, y + h) - _eval_dw(x, y - h)) / (2 * h)
                det = fx.real * fy.imag - fx.imag * fy.real
                if abs(det) < mp.mpf("1e-140"):
                    break
                dx = (f0.real * fy.imag - f0.imag * fy.real) / det
                dy = (fx.real * f0.imag - fx.imag * f0.real) / det
                x -= dx
                y -= dy
                if abs(dx) + abs(dy) < mp.mpf("1e-45"):
                    dw_conv = True
                    break
            if dw_conv and y > 0:
                t_dw = mp.mpc(x, y)
                w_dw = sum(
                    ci * mp.polylog(2, mp.exp(two_pi_i * (mp.mpf(sf.numerator) / mp.mpf(sf.denominator)) * t_dw))
                    for sf, ci in terms
                )
                out["covariant_DW"] = {
                    "converged": True,
                    "tau_re": float(x),
                    "tau_im": float(y),
                    "gs": float(1 / y),
                    "w0_dkm": float(abs(w_dw) / ((2 * mp.pi) ** 2)),
                    "abs_DW": float(abs(_eval_dw(x, y))),
                }
            else:
                out["covariant_DW"] = {"converged": False}
        return out


def evaluate_witness_hkty_racetrack(
    chamber_id: str,
    poly_id: str,
    idx: int,
    witness: dict[str, Any],
    erays: list[tuple[int, ...]],
    nz_gv: dict[tuple[int, ...], int],
    p_ref: list[int],
    S_max: int,
    weak_gs_max: float,
    small_w0_thr: float,
    rel_shift_max: float,
    max_shells: int,
    mori_gens: list[list[int]] | list[tuple[int, ...]] | None = None,
) -> dict[str, Any]:
    """Evaluate exact HKTY GV shells, Li_2 multi-cover coefficients, 2-shell & multi-shell saddles
    for BOTH opposite-sign (Re(tau)=0) and same-sign (Re(tau)=1/(2*(s2-s1))) DKMMR racetracks (XB6B-M1).
    """
    M = [int(x) for x in witness["M"]]
    K_pub = [int(x) for x in witness["K_pub"]]
    p = [Fraction(x) for x in witness["p"]]
    q_pfv = Fraction(witness["Q_PFV"])
    L_budget = Fraction(witness["L_budget"])
    all_even_both = bool(witness["all_even_M"]) and bool(witness["all_even_K"])
    case_i_cap = Fraction(73, 2)
    case_i_compatible = q_pfv <= case_i_cap
    case_i_margin = case_i_cap - q_pfv

    # Group nonzero GV curve classes by exact rational action s = q . p
    shells: dict[Fraction, list[tuple[tuple[int, ...], int, int]]] = {}
    for q, nq in nz_gv.items():
        s = sum((Fraction(q[i]) * p[i] for i in range(4)), Fraction(0))
        if s <= 0:
            raise ValueError(f"Non-positive action {s} on {chamber_id}#{idx}")
        mq = sum(M[i] * q[i] for i in range(4))
        shells.setdefault(s, []).append((q, nq, mq))

    active_shells: list[dict[str, Any]] = []
    cancelled_shells: list[dict[str, Any]] = []
    for s in sorted(shells):
        items = shells[s]
        net_s = sum(nq * mq for _, nq, mq in items)
        nz_terms = sum(1 for _, nq, mq in items if nq * mq != 0)
        entry = {
            "s": s,
            "s_str": str(s),
            "s_float": float(s),
            "S_exact": net_s,
            "nonzero_M_dot_q_terms": nz_terms,
            "sample_terms": [
                {"q": list(q), "n_q": nq, "M_dot_q": mq, "contrib": nq * mq}
                for q, nq, mq in items[:6]
                if mq != 0
            ],
        }
        if net_s != 0:
            active_shells.append(entry)
        elif nz_terms > 0:
            cancelled_shells.append(entry)

    # Multi-cover Li_2 exponential coefficients C_s = sum_{k>=1, s/k in shells} S_{s/k} / k^2
    shell_S_map = {e["s"]: Fraction(e["S_exact"]) for e in active_shells}
    max_active_s = active_shells[min(len(active_shells), max_shells) - 1]["s"] if active_shells else Fraction(0)
    exp_coeff_map: dict[Fraction, Fraction] = {}
    for s_base, s_val in shell_S_map.items():
        k = 1
        while k * s_base <= max_active_s:
            ks = k * s_base
            exp_coeff_map[ks] = exp_coeff_map.get(ks, Fraction(0)) + s_val / Fraction(k * k)
            k += 1
    exp_coeffs_out = [
        {"s": str(s), "s_float": float(s), "C_li2": str(exp_coeff_map[s]), "C_li2_float": float(exp_coeff_map[s])}
        for s in sorted(exp_coeff_map)
        if exp_coeff_map[s] != 0
    ]

    s1_e = active_shells[0] if len(active_shells) >= 1 else None
    s2_e = active_shells[1] if len(active_shells) >= 2 else None
    cancelled_before_s1 = (
        [c["s_str"] for c in cancelled_shells if c["s"] < s1_e["s"]] if s1_e is not None else []
    )
    cancelled_between_s1_s2 = (
        [c["s_str"] for c in cancelled_shells if s1_e["s"] < c["s"] < s2_e["s"]]
        if (s1_e is not None and s2_e is not None)
        else []
    )

    opposite_sign_2shell = False
    same_sign_2shell = False
    racetrack_regime = "no_2shell_racetrack"
    c0_init_str: str | None = None
    gs_2shell = None
    w0_dkm_2shell = None
    w0_unit_2shell = None
    lp_max_ref_s2 = None
    lp_max_ref_s2_exact: str | None = None
    lp_complete_s2 = False
    lp_max_ref_multi = None
    lp_max_ref_multi_exact: str | None = None
    lp_complete_multi = False

    ms_li2: dict[str, Any] = {
        "gs": None,
        "w0_dkm": None,
        "tau_re": None,
        "tau_im": None,
        "residual": None,
        "hessian_abs": None,
        "gs_rel_shift_vs_2shell": None,
        "stable_pass": False,
    }
    all_shell_li2: dict[str, Any] | None = None

    if s1_e is not None and s2_e is not None:
        s1_q, A1 = s1_e["s"], int(s1_e["S_exact"])
        s2_q, A2 = s2_e["s"], int(s2_e["S_exact"])
        opposite_sign_2shell = (A1 * A2) < 0
        same_sign_2shell = (A1 * A2) > 0
        s1, s2 = float(s1_q), float(s2_q)

        # LP completeness at s2 and at multi-shell cutoff max_active_s (both exact Fraction & linprog)
        lp_max_ref_s2 = lp_max_p_ref_for_action(erays, p, s2 + 1e-9, p_ref)
        lp_max_ref_multi = lp_max_p_ref_for_action(erays, p, float(max_active_s) + 1e-9, p_ref)
        if mori_gens is not None:
            ex_s2 = exact_dual_lp_max_p_ref(mori_gens, p, s2_q, p_ref)
            ex_multi = exact_dual_lp_max_p_ref(mori_gens, p, max_active_s, p_ref)
            lp_max_ref_s2_exact = str(ex_s2)
            lp_max_ref_multi_exact = str(ex_multi)
            lp_complete_s2 = ex_s2 <= Fraction(S_max)
            lp_complete_multi = ex_multi <= Fraction(S_max)
        else:
            lp_complete_s2 = lp_max_ref_s2 <= float(S_max) + 1e-6
            lp_complete_multi = lp_max_ref_multi <= float(S_max) + 1e-6

        eff_ratio = (s2 * abs(A2)) / (s1 * abs(A1))
        if (opposite_sign_2shell or same_sign_2shell) and eff_ratio > 1.0 and s2 > s1:
            racetrack_regime = "opposite_sign_re_tau_0" if opposite_sign_2shell else "same_sign_nonzero_re_tau"
            c0_init = Fraction(0) if opposite_sign_2shell else Fraction(1, 2) / (s2_q - s1_q)
            c0_init_str = str(c0_init)
            gs_2shell = (2.0 * math.pi * (s2 - s1)) / math.log(eff_ratio)
            expo = -2.0 * math.pi * s1 / gs_2shell
            w0_unit_2shell = abs(A1 * (1.0 - s1 / s2)) * math.exp(expo) if expo > -700.0 else 0.0
            w0_dkm_2shell = w0_unit_2shell / ((2.0 * math.pi) ** 2)

            # 80-digit multi-shell Li_2 Newton-Raphson solver using -mp.log1p(-e) (XB6B-M1 & XB6B-m2)
            ms_terms = [(e["s"], int(e["S_exact"])) for e in active_shells[:max_shells]]
            want_extra = gs_2shell <= weak_gs_max and w0_dkm_2shell <= small_w0_thr
            ms_sol = _solve_80digit_li2_saddle(
                ms_terms,
                c0_init,
                gs_2shell,
                s1_q,
                A1,
                weak_gs_max,
                small_w0_thr,
                rel_shift_max,
                solve_covariant_dw=want_extra,
            )
            ms_li2 = ms_sol
            if want_extra:
                all_terms = [(e["s"], int(e["S_exact"])) for e in active_shells]
                all_shell_li2 = _solve_80digit_li2_saddle(
                    all_terms,
                    c0_init,
                    gs_2shell,
                    s1_q,
                    A1,
                    weak_gs_max,
                    small_w0_thr,
                    rel_shift_max,
                    solve_covariant_dw=True,
                )
                all_shell_li2["active_shells_count"] = len(all_terms)

    passes_2shell = bool(
        gs_2shell is not None
        and w0_dkm_2shell is not None
        and gs_2shell <= weak_gs_max
        and w0_dkm_2shell <= small_w0_thr
    )

    return {
        "chamber_id": chamber_id,
        "polytope_id": poly_id,
        "witness_index": idx,
        "Q_PFV": str(q_pfv),
        "Q_PFV_float": float(q_pfv),
        "L_budget": str(L_budget),
        "margin": str(L_budget - q_pfv),
        "case_i_su7xso3_tadpole_compatible": case_i_compatible,
        "case_i_margin": str(case_i_margin),
        "all_even_both": all_even_both,
        "p": [str(x) for x in p],
        "M": M,
        "K_pub": K_pub,
        "s1": s1_e["s_str"] if s1_e else None,
        "s1_float": s1_e["s_float"] if s1_e else None,
        "S_s1_exact_gv": s1_e["S_exact"] if s1_e else None,
        "s2": s2_e["s_str"] if s2_e else None,
        "s2_float": s2_e["s_float"] if s2_e else None,
        "S_s2_exact_gv": s2_e["S_exact"] if s2_e else None,
        "opposite_sign_2shell": opposite_sign_2shell,
        "same_sign_2shell": same_sign_2shell,
        "racetrack_regime": racetrack_regime,
        "axion_shift_c0_init": c0_init_str,
        "cancelled_gv_shells_below_s1": cancelled_before_s1,
        "cancelled_gv_shells_between_s1_s2": cancelled_between_s1_s2,
        "active_gv_shells_top": [
            {"s": e["s_str"], "s_float": e["s_float"], "S_exact": e["S_exact"], "nonzero_terms": e["nonzero_M_dot_q_terms"]}
            for e in active_shells[:max_shells]
        ],
        "exp_coeffs_li2": exp_coeffs_out,
        "two_shell_gs": gs_2shell,
        "two_shell_w0_dkm": w0_dkm_2shell,
        "two_shell_w0_unit": w0_unit_2shell,
        "passes_2shell_weak_gs_small_w0": passes_2shell,
        "lp_max_ref_s2": lp_max_ref_s2,
        "lp_max_ref_s2_exact": lp_max_ref_s2_exact,
        "lp_complete_s2": lp_complete_s2,
        "lp_max_ref_multi": lp_max_ref_multi,
        "lp_max_ref_multi_exact": lp_max_ref_multi_exact,
        "lp_complete_multi": lp_complete_multi,
        "multi_shell_li2": ms_li2,
        "all_active_shell_li2": all_shell_li2,
    }
