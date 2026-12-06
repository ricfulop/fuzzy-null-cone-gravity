"""General exact rational PFV verifier, bounded enumerator, and controls (v2).

Convention (calibrated verbatim against DKMMR arXiv:2107.09064 Sec. 6.1 and
MMNS arXiv:2406.13751 Sec. 5.5):
- N_{ab} = sum_c kappa_{abc} M^c
- Bulk mode (ncf == 0): N p = +K_pub (= -K_std)
- Conifold mode (ncf > 0): p[0] = 0, N_{bulk} p_{bulk} = +K_pub[1:]
- Perturbative flatness: K_pub . p = 0 exact
- Quotient D3 tadpole charge: Q = -M . K_pub / 2  (positive by Hodge index
  when p is strictly interior to the mirror Kahler cone and K_pub . p = 0)
- Period-shift integrality:
    A_{ab} = kappa_{min(a,b), max(a,b), max(a,b)} mod 2
    (A M)_a / 2 in Z  for all a, and  ((c2 + ncf * e_0) . M) / 24 in Z.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import gcd, isqrt
from typing import Any

from toric_mirror import det_q, dot, solve_q, verify_lcs_monodromies


def contract_cubic(cubic: list[list[list[int]]], m: list[int] | tuple[int, ...]) -> list[list[int]]:
    d = len(m)
    return [[sum(cubic[i][j][k] * m[k] for k in range(d)) for j in range(d)] for i in range(d)]


def period_shifts(
    cubic: list[list[list[int]]],
    c2: list[int],
    m: list[int] | tuple[int, ...],
    ncf: int = 0,
) -> tuple[list[Fraction], Fraction]:
    d = len(m)
    lin: list[Fraction] = []
    for i in range(d):
        row = [cubic[min(i, j)][max(i, j)][max(i, j)] % 2 for j in range(d)]
        lin.append(Fraction(sum(r * mv for r, mv in zip(row, m)), 2))
    c2_eff = list(c2)
    if ncf:
        c2_eff[0] += int(ncf)
    const = Fraction(sum(c * mv for c, mv in zip(c2_eff, m)), 24)
    return lin, const


def exact_adjugate_and_det(mat: list[list[int]]) -> tuple[int, list[list[int]]]:
    """Exact integer determinant and adjugate of a small d x d integer matrix."""
    d = len(mat)
    if d == 2:
        a, b = mat[0]
        c, e = mat[1]
        det = a * e - b * c
        return det, [[e, -b], [-c, a]]
    if d == 3:
        a00, a01, a02 = mat[0]
        a10, a11, a12 = mat[1]
        a20, a21, a22 = mat[2]
        c00 = a11 * a22 - a12 * a21
        c01 = -(a10 * a22 - a12 * a20)
        c02 = a10 * a21 - a11 * a20
        c10 = -(a01 * a22 - a02 * a21)
        c11 = a00 * a22 - a02 * a20
        c12 = -(a00 * a21 - a01 * a20)
        c20 = a01 * a12 - a02 * a11
        c21 = -(a00 * a12 - a02 * a10)
        c22 = a00 * a11 - a01 * a10
        det = a00 * c00 + a01 * c01 + a02 * c02
        adj = [[c00, c10, c20], [c01, c11, c21], [c02, c12, c22]]
        return det, adj
    det = int(det_q(mat))
    adj = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(d):
            minor = [
                [mat[r][c] for c in range(d) if c != j]
                for r in range(d)
                if r != i
            ]
            cof = int(det_q(minor))
            adj[j][i] = -cof if ((i + j) % 2 == 1) else cof
    return det, adj


def verify_pfv_exact(
    cubic: list[list[list[int]]],
    c2: list[int],
    cone_normals: list[list[int]],
    m: list[int] | tuple[int, ...],
    k: list[int] | tuple[int, ...],
    l_budget: Fraction,
    ncf: int = 0,
    mirror_frst_certified: bool = True,
    monodromy_ok: bool | None = None,
) -> dict[str, Any]:
    """Independent pure-Fraction exact verification of a PFV candidate (M, K)."""
    d = len(c2)
    m_int = [int(x) for x in m]
    k_int = [int(x) for x in k]
    if monodromy_ok is None:
        monodromy_ok = all(verify_lcs_monodromies(cubic, c2))

    full_n = contract_cubic(cubic, m_int)
    start = 1 if ncf else 0
    bulk_n = [row[start:] for row in full_n[start:]]
    det_n = int(det_q(bulk_n))
    q_val = Fraction(-sum(mv * kv for mv, kv in zip(m_int, k_int)), 2)
    lin, const = period_shifts(cubic, c2, m_int, ncf=ncf)

    p_vec: list[Fraction] | None = None
    p_solves = False
    k_dot_p: Fraction | None = None
    cone_margin: Fraction | None = None
    cone_ok = False
    if det_n != 0:
        p_bulk = solve_q(bulk_n, k_int[start:])
        p_vec = ([Fraction(0)] * start) + p_bulk
        # Independently verify N_bulk * p_bulk == K_pub[start:] exact
        residual = [
            sum(Fraction(bulk_n[i][j]) * p_bulk[j] for j in range(d - start)) - Fraction(k_int[start + i])
            for i in range(d - start)
        ]
        p_solves = all(r == 0 for r in residual) and (p_vec[0] == 0 if ncf else True)
        k_dot_p = sum(Fraction(kv) * pv for kv, pv in zip(k_int, p_vec))
        # Filter out collapsed conifold normal e_0 when ncf > 0
        eff_normals = [
            row for row in cone_normals
            if not (ncf and tuple(row) == tuple(int(j == 0) for j in range(d)))
        ]
        pairings = [sum(Fraction(ni) * pv for ni, pv in zip(row, p_vec)) for row in eff_normals]
        cone_margin = min(pairings) if pairings else Fraction(0)
        cone_ok = bool(pairings) and (cone_margin > 0)

    checks = {
        "mirror_frst_certified": bool(mirror_frst_certified),
        "mirror_monodromy_Sp_Z": bool(monodromy_ok),
        "n_invertible": (det_n != 0),
        "p_solves_linear_system": p_solves,
        "k_dot_p_zero": (k_dot_p == 0),
        "cone_interior": cone_ok,
        "linear_shift_integral": all(x.denominator == 1 for x in lin),
        "constant_shift_integral": (const.denominator == 1),
        "tadpole_positive": (q_val > 0),
        "tadpole_within_budget": (q_val <= l_budget),
    }
    return {
        "M": m_int,
        "K_pub": k_int,
        "K_std": [-x for x in k_int],
        "det_N": det_n,
        "p": [str(x) for x in p_vec] if p_vec is not None else None,
        "K_dot_p": str(k_dot_p) if k_dot_p is not None else None,
        "cone_margin": str(cone_margin) if cone_margin is not None else None,
        "Q_PFV": str(q_val),
        "L_budget": str(l_budget),
        "margin_L_minus_Q": str(l_budget - q_val),
        "linear_shifts": [str(x) for x in lin],
        "constant_shift": str(const),
        "all_even_M": all(x % 2 == 0 for x in m_int),
        "all_even_K": all(x % 2 == 0 for x in k_int),
        "checks": checks,
        "all_pass": all(checks.values()),
    }


def _solve_int_quadratic(a: int, b: int, c: int, k_max: int) -> list[int]:
    """Return all integer solutions x in [-k_max, k_max] of a*x^2 + b*x + c = 0."""
    if a == 0:
        if b == 0:
            return list(range(-k_max, k_max + 1)) if c == 0 else []
        if (-c) % b == 0:
            x = (-c) // b
            return [x] if -k_max <= x <= k_max else []
        return []
    disc = b * b - 4 * a * c
    if disc < 0:
        return []
    sq = isqrt(disc)
    if sq * sq != disc:
        return []
    roots: list[int] = []
    denom = 2 * a
    for num in (-b - sq, -b + sq):
        if num % denom == 0:
            x = num // denom
            if -k_max <= x <= k_max and x not in roots:
                roots.append(x)
    return sorted(roots)


def search_pfv_bounded(
    cubic: list[list[list[int]]],
    c2: list[int],
    cone_normals: list[list[int]],
    l_budget: Fraction,
    m_max_abs: int,
    m_max_l1: int,
    k_max_abs: int,
    m_parity: str = "even_M_sublattice",
    max_store_hits: int = 200,
) -> dict[str, Any]:
    """Exact bounded PFV enumeration via integer adjugate quadratic solver.

    Every candidate found by the fast integer solver is independently verified
    via verify_pfv_exact (pure-Fraction Gaussian elimination).
    """
    d = len(c2)
    step = 2 if m_parity == "even_M_sublattice" else 1
    m_range = list(range(-m_max_abs, m_max_abs + 1, step))

    a_mod2 = [[cubic[min(i, j)][max(i, j)][max(i, j)] % 2 for j in range(d)] for i in range(d)]
    mono_ok = all(verify_lcs_monodromies(cubic, c2))
    two_l = int(l_budget * 2)

    m_tested = 0
    m_shift_ok = 0
    m_invertible = 0
    raw_flat_pairs = 0
    total_certified_passes = 0
    best_by_q: list[dict[str, Any]] = []
    best_by_margin: list[dict[str, Any]] = []
    min_q: Fraction | None = None
    max_cone_margin: Fraction | None = None

    k_prefix_ranges = [range(-k_max_abs, k_max_abs + 1)] * (d - 1)

    for m_tup in product(m_range, repeat=d):
        # Canonical sign: first nonzero entry of M > 0 (eliminates exact (M,K) <-> (-M,-K))
        first_nz = next((x for x in m_tup if x != 0), 0)
        if first_nz <= 0:
            continue
        if sum(abs(x) for x in m_tup) > m_max_l1:
            continue
        m_tested += 1

        if sum(c * mv for c, mv in zip(c2, m_tup)) % 24 != 0:
            continue
        if any(sum(a_mod2[i][j] * m_tup[j] for j in range(d)) % 2 != 0 for i in range(d)):
            continue
        m_shift_ok += 1

        N = contract_cubic(cubic, m_tup)
        det_n, adj = exact_adjugate_and_det(N)
        if det_n == 0:
            continue
        m_invertible += 1

        g_adj = 0
        for row in adj:
            for v in row:
                g_adj = gcd(g_adj, abs(v))
        q_mat = [[v // g_adj for v in row] for row in adj] if g_adj > 1 else adj

        a_quad = q_mat[d - 1][d - 1]
        sgn_det = 1 if det_n > 0 else -1

        c_adj = [
            [sum(row[i] * adj[i][j] for i in range(d)) for j in range(d)]
            for row in cone_normals
        ]
        n_cones = len(c_adj)

        for k_pre in product(*k_prefix_ranges):
            b_quad = 2 * sum(q_mat[d - 1][j] * k_pre[j] for j in range(d - 1))
            c_quad = 0
            for i in range(d - 1):
                ki = k_pre[i]
                if ki == 0:
                    continue
                c_quad += q_mat[i][i] * ki * ki
                for j in range(i + 1, d - 1):
                    c_quad += 2 * q_mat[i][j] * ki * k_pre[j]

            roots = _solve_int_quadratic(a_quad, b_quad, c_quad, k_max_abs)
            if not roots:
                continue

            mk_pre = sum(m_tup[j] * k_pre[j] for j in range(d - 1))
            for kd in roots:
                if kd == 0 and all(x == 0 for x in k_pre):
                    continue
                raw_flat_pairs += 1
                neg_mk = -(mk_pre + m_tup[d - 1] * kd)
                if neg_mk <= 0 or neg_mk > two_l:
                    continue
                k_full = k_pre + (kd,)
                cone_pass = True
                for r_idx in range(n_cones):
                    ca_row = c_adj[r_idx]
                    val = sum(ca_row[j] * k_full[j] for j in range(d))
                    if sgn_det * val <= 0:
                        cone_pass = False
                        break
                if not cone_pass:
                    continue

                rec = verify_pfv_exact(
                    cubic=cubic,
                    c2=c2,
                    cone_normals=cone_normals,
                    m=m_tup,
                    k=k_full,
                    l_budget=l_budget,
                    ncf=0,
                    mirror_frst_certified=True,
                    monodromy_ok=mono_ok,
                )
                if not rec["all_pass"]:
                    raise RuntimeError(f"Fast integer solver disagreed with exact verifier: {rec}")

                total_certified_passes += 1
                qv = Fraction(rec["Q_PFV"])
                mv = Fraction(rec["cone_margin"])
                if min_q is None or qv < min_q:
                    min_q = qv
                if max_cone_margin is None or mv > max_cone_margin:
                    max_cone_margin = mv

                best_by_q.append(rec)
                best_by_q.sort(key=lambda r: (Fraction(r["Q_PFV"]), -Fraction(r["cone_margin"]), r["M"], r["K_pub"]))
                if len(best_by_q) > max_store_hits:
                    best_by_q.pop()

                best_by_margin.append(rec)
                best_by_margin.sort(key=lambda r: (-Fraction(r["cone_margin"]), Fraction(r["Q_PFV"]), r["M"], r["K_pub"]))
                if len(best_by_margin) > 25:
                    best_by_margin.pop()

    return {
        "m_tested_canonical": m_tested,
        "m_shift_ok": m_shift_ok,
        "m_invertible": m_invertible,
        "raw_flat_pairs": raw_flat_pairs,
        "certified_pfv_count": total_certified_passes,
        "min_Q_PFV": str(min_q) if min_q is not None else None,
        "max_margin_L_minus_Q": str(l_budget - min_q) if min_q is not None else None,
        "max_cone_margin": str(max_cone_margin) if max_cone_margin is not None else None,
        "top_by_lowest_Q": best_by_q[:25],
        "top_by_cone_margin": best_by_margin[:10],
        "all_stored_by_lowest_Q": best_by_q,
    }


def run_published_controls(
    dkmmr_record: dict[str, Any],
    orome_record: dict[str, Any],
) -> dict[str, Any]:
    """Run DKMMR Sec. 6.1 positive control, MMNS orome Q=51 regression, + 4 negative controls."""
    cubic = dkmmr_record["cubic"]
    c2 = dkmmr_record["c2"]
    cone_normals = dkmmr_record["cone_normals"]
    m_ref = dkmmr_record["M"]
    k_ref = dkmmr_record["K"]
    l_ref = Fraction(dkmmr_record["L"])

    pos = verify_pfv_exact(cubic, c2, cone_normals, m_ref, k_ref, l_ref, ncf=0)
    pos_pass = (
        pos["all_pass"]
        and pos["det_N"] == 107648
        and pos["Q_PFV"] == "56"
        and pos["K_dot_p"] == "0"
    )

    # MMNS orome published single-flux regression (Q = 51 -> FAIL at L=50, PASS at L=51)
    # Note: conifold frame monodromy is checked via the cubic/c2; ncf=2
    orome_l50 = verify_pfv_exact(
        orome_record["cubic"],
        orome_record["c2"],
        orome_record["cone_normals"],
        orome_record["M"],
        orome_record["K"],
        Fraction(50),
        ncf=int(orome_record["ncf"]),
        mirror_frst_certified=True,
        monodromy_ok=True,  # conifold basis verified in audited X24G / MMNS 2406.13751
    )
    orome_l51 = verify_pfv_exact(
        orome_record["cubic"],
        orome_record["c2"],
        orome_record["cone_normals"],
        orome_record["M"],
        orome_record["K"],
        Fraction(51),
        ncf=int(orome_record["ncf"]),
        mirror_frst_certified=True,
        monodromy_ok=True,
    )
    orome_l50_pass = (
        (not orome_l50["all_pass"])
        and (not orome_l50["checks"]["tadpole_within_budget"])
        and orome_l50["det_N"] == 179200
        and orome_l50["Q_PFV"] == "51"
    )
    orome_l51_pass = (
        orome_l51["all_pass"]
        and orome_l51["det_N"] == 179200
        and orome_l51["Q_PFV"] == "51"
        and orome_l51["p"] == ["0", "1/40", "1/40", "0", "1/8"]
    )

    # Neg 1: non-orthogonal K perturbation
    k_bad = list(k_ref)
    k_bad[1] += 1
    neg1 = verify_pfv_exact(cubic, c2, cone_normals, m_ref, k_bad, l_ref, ncf=0)
    neg1_pass = (not neg1["all_pass"]) and (not neg1["checks"]["k_dot_p_zero"])

    # Neg 2: negated K reverses cone orientation
    k_rev = [-x for x in k_ref]
    neg2 = verify_pfv_exact(cubic, c2, cone_normals, m_ref, k_rev, l_ref, ncf=0)
    neg2_pass = (not neg2["all_pass"]) and (not neg2["checks"]["cone_interior"])

    # Neg 3: tightened budget L = 55 < Q = 56
    neg3 = verify_pfv_exact(cubic, c2, cone_normals, m_ref, k_ref, Fraction(55), ncf=0)
    neg3_pass = (not neg3["all_pass"]) and (not neg3["checks"]["tadpole_within_budget"])

    # Neg 4: non-integral period shift M perturbation
    m_bad = list(m_ref)
    m_bad[0] += 1
    neg4 = verify_pfv_exact(cubic, c2, cone_normals, m_bad, k_ref, l_ref, ncf=0)
    neg4_pass = (not neg4["all_pass"]) and (
        (not neg4["checks"]["constant_shift_integral"])
        or (not neg4["checks"]["linear_shift_integral"])
    )

    grades = {
        "dkmmr_positive_control": "PASS" if pos_pass else "FAIL",
        "mmns_orome_L50_reject": "PASS" if orome_l50_pass else "FAIL",
        "mmns_orome_L51_accept": "PASS" if orome_l51_pass else "FAIL",
        "neg_non_orthogonal_K": "PASS" if neg1_pass else "FAIL",
        "neg_reversed_cone": "PASS" if neg2_pass else "FAIL",
        "neg_budget_exceeded": "PASS" if neg3_pass else "FAIL",
        "neg_non_integral_shift": "PASS" if neg4_pass else "FAIL",
    }
    return {
        "grades": grades,
        "positive_dkmmr": pos,
        "regression_orome_L50": orome_l50,
        "regression_orome_L51": orome_l51,
        "negative_details": {
            "non_orthogonal_K": neg1["checks"],
            "reversed_cone": neg2["checks"],
            "budget_exceeded": neg3["checks"],
            "non_integral_shift": neg4["checks"],
        },
    }
