"""Unit G0 for Wave 25 Lane A3g:
Exact Symbolic Convex Jacobi-to-Legendre Reduction (beta = 3, 5; all k >= 0),
Exact Closed-Form Abel-Transform Power Recurrence B_m(q), 45-Digit Mehler-Dirichlet
Fubini Collapse Verification, and 4 Live Negative Mutation Controls.
"""
from __future__ import annotations

import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import grade_g0_identities  # noqa: E402

RESULTS_DIR = HERE / "results"
OUT_JSON = RESULTS_DIR / "g0_identities.json"


def symbolic_jacobi_to_legendre_weights(beta: int) -> dict[int, sp.Expr]:
    """Iteratively compute exact symbolic rational functions gamma_r^{(beta)}(k) in k such that:
        (1 - u)^beta * P_k^{(0, beta)}(1 - 2 u) = sum_{r=0}^beta gamma_r^{(beta)}(k) * P_{k+r}(1 - 2 u)
    using the exact contiguous identity:
        (1 - u) * P_m^{(0, b)}(1 - 2 u) = ((m + b)/(2 m + b + 1)) P_m^{(0, b-1)}(1 - 2 u)
                                        + ((m + 1)/(2 m + b + 1)) P_{m+1}^{(0, b-1)}(1 - 2 u).
    """
    k = sp.Symbol("k", integer=True, nonnegative=True)
    coeffs: dict[int, sp.Expr] = {0: sp.Integer(1)}
    for b in range(beta, 0, -1):
        nxt: dict[int, sp.Expr] = {}
        for r, c in coeffs.items():
            m = k + r
            c0 = sp.Rational(1, 1) * (m + b) / (2 * m + b + 1)
            c1 = sp.Rational(1, 1) * (m + 1) / (2 * m + b + 1)
            nxt[r] = sp.together(nxt.get(r, sp.Integer(0)) + c * c0)
            nxt[r + 1] = sp.together(nxt.get(r + 1, sp.Integer(0)) + c * c1)
        coeffs = nxt
    return {r: sp.factor(v) for r, v in sorted(coeffs.items())}


def verify_convex_jacobi_to_legendre(beta: int) -> dict[str, object]:
    """Symbolically prove positivity and unit-sum for all k >= 0, and exact polynomial
    identity in u for k in {0, 1, 2, 3, 4, 5, 10, 20}."""
    k = sp.Symbol("k", integer=True, nonnegative=True)
    u = sp.Symbol("u")
    weights = symbolic_jacobi_to_legendre_weights(beta)

    sum_expr = sp.simplify(sum(weights.values()) - 1)
    unit_sum_exact = (sum_expr == 0)

    all_positive_for_all_k = True
    exported: dict[str, dict[str, object]] = {}
    for r, expr in weights.items():
        num, den = sp.fraction(sp.together(expr))
        num_poly = sp.Poly(sp.expand(num), k)
        den_poly = sp.Poly(sp.expand(den), k)
        num_coeffs = [int(c) for c in num_poly.all_coeffs()]
        den_coeffs = [int(c) for c in den_poly.all_coeffs()]
        # If every coefficient of num(k) and den(k) is >= 0 and constant term > 0, strictly positive for all k >= 0!
        num_pos = all(c >= 0 for c in num_coeffs) and num_coeffs[-1] > 0
        den_pos = all(c >= 0 for c in den_coeffs) and den_coeffs[-1] > 0
        if not (num_pos and den_pos):
            all_positive_for_all_k = False
        exported[f"r_{r}"] = {
            "expr": str(expr),
            "num_expanded": str(sp.expand(num)),
            "den_expanded": str(sp.expand(den)),
            "num_coeffs_desc": num_coeffs,
            "den_coeffs_desc": den_coeffs,
            "strictly_positive_all_k_ge_0": bool(num_pos and den_pos),
        }

    # Symbolic Jensen transfer (@pumice #4237 / @lumen #4249): prove E[r] < beta/2 for ALL k >= 0!
    e_r = sp.together(sum(r * expr for r, expr in weights.items()))
    gap_er = sp.together(sp.Rational(beta, 2) - e_r)
    g_num, g_den = sp.fraction(gap_er)
    g_nc = [int(c) for c in sp.Poly(sp.expand(g_num), k).all_coeffs()]
    g_dc = [int(c) for c in sp.Poly(sp.expand(g_den), k).all_coeffs()]
    e_r_le_beta_half_all_k = bool(
        all(c >= 0 for c in g_nc) and g_nc[-1] > 0 and all(c >= 0 for c in g_dc) and g_dc[-1] > 0
    )

    # Exact Fraction check of Jensen inverse-cube ratio at k in {0, 55, 56, 200} + seam k=55 weights (@helix #4257)
    jensen_ratios: dict[str, float] = {}
    jensen_all_ge_one = True
    for kv in (0, 55, 56, 200):
        lhs_j = sum(sp.Rational(weights[r].subs(k, kv)) / (sp.Rational(2 * (kv + r) + 1, 2) ** 3) for r in range(beta + 1))
        rhs_j = sp.Integer(1) / (sp.Rational(2 * kv + beta + 1, 2) ** 3)
        ratio = sp.Rational(lhs_j / rhs_j)
        if ratio < 1:
            jensen_all_ge_one = False
        jensen_ratios[f"k_{kv}"] = float(ratio)

    seam_k55_weights = [str(sp.Rational(weights[r].subs(k, 55))) for r in range(beta + 1)]

    # Exact polynomial identity check in u across k = 0..5, 10, 20
    z = 1 - 2 * u
    poly_checks_ok = True
    checked_ks = [0, 1, 2, 3, 4, 5, 10, 20]
    for kv in checked_ks:
        lhs = sp.expand((1 - u) ** beta * sp.jacobi(kv, 0, beta, z))
        rhs = sp.expand(
            sum(weights[r].subs(k, kv) * sp.legendre(kv + r, z) for r in range(beta + 1))
        )
        if sp.expand(lhs - rhs) != 0:
            poly_checks_ok = False

    return {
        "beta": beta,
        "term_count": beta + 1,
        "unit_sum_exact_all_k": bool(unit_sum_exact),
        "all_weights_positive_all_k_ge_0": bool(all_positive_for_all_k),
        "e_r_strictly_lt_beta_over_2_all_k_ge_0": e_r_le_beta_half_all_k,
        "beta_over_2_minus_e_r_num_coeffs_desc": g_nc,
        "beta_over_2_minus_e_r_den_coeffs_desc": g_dc,
        "jensen_inv_cube_ratios_ge_1": jensen_all_ge_one,
        "jensen_inv_cube_ratios": jensen_ratios,
        "seam_k55_weights": seam_k55_weights,
        "exact_poly_u_checks_ok": bool(poly_checks_ok),
        "checked_k_values": checked_ks,
        "all_exact": bool(
            unit_sum_exact
            and all_positive_for_all_k
            and e_r_le_beta_half_all_k
            and jensen_all_ge_one
            and poly_checks_ok
        ),
        "weights": exported,
    }


def abel_power_table_mp(m_max: int, q: mp.mpf) -> list[mp.mpf]:
    """Exact closed-form Abel transforms B_m(q) = int_q^{1/2} p^{m+1} / sqrt(p^2 - q^2) dp
    for m = 0..m_max via exact 2-term recurrence:
      B_0(q) = sqrt(1/4 - q^2),
      B_1(q) = (1/4) sqrt(1/4 - q^2) + (1/2) q^2 ln((1 + sqrt(1 - 4 q^2)) / (2 q)),
      B_m(q) = (2^{-m} sqrt(1/4 - q^2) + m q^2 B_{m-2}(q)) / (m + 1)  for m >= 2.
    """
    d = mp.mpf("0.25") - q * q
    if d <= 0:
        return [mp.mpf(0)] * (m_max + 1)
    r = mp.sqrt(d)
    vals = [r]
    if m_max == 0:
        return vals
    b1 = mp.mpf("0.25") * r + (mp.mpf("0.5") * q * q * mp.log((1 + 2 * r) / (2 * q)) if q > 0 else mp.mpf(0))
    vals.append(b1)
    q2 = q * q
    for j in range(2, m_max + 1):
        bj = (mp.ldexp(r, -j) + j * q2 * vals[j - 2]) / (j + 1)
        vals.append(bj)
    return vals


def abel_power_exact_mp(m: int, q: mp.mpf) -> mp.mpf:
    return abel_power_table_mp(m, q)[m]


def _w_poly_coeffs_mp(x: mp.mpf, beta: int, alpha: mp.mpf, a0: mp.mpf, a1: mp.mpf, n_max: int = 65) -> list[mp.mpf]:
    """Exact power-series coefficients w_m(x) of W_beta(x, p) = sum_{m=0}^{2*n_max+4} w_m(x) p^m
    on p in [0, 1/2], x in [0, 1] (u = x p^2 <= 1/4, truncation error < 4^{-65} < 1e-39)."""
    from math import comb
    k_even = [mp.mpf(0)] * (n_max + 1)
    xp = mp.mpf(1)
    x2 = x * x
    for n in range(n_max + 1):
        c_b = comb(n + beta - 1, n) + comb(n + beta - 2, n)
        c_bp1 = comb(n + beta, n) + comb(n + beta - 1, n)
        val = c_b * xp - alpha * a0 * c_bp1 * xp * x2
        if n >= 1:
            c_prev = comb(n - 1 + beta, n - 1) + comb(n - 1 + beta - 1, n - 1)
            val -= alpha * a1 * c_prev * xp * x  # x^{n-1} * x^2 = x^{n+1}
        k_even[n] = val
        xp *= x
    # Multiply by (1 - 2p)^4 = 1 - 8p + 24p^2 - 32p^3 + 16p^4
    phi_c = (1, -8, 24, -32, 16)
    w = [mp.mpf(0)] * (2 * n_max + 5)
    for n, kn in enumerate(k_even):
        base = 2 * n
        for d, pc in enumerate(phi_c):
            w[base + d] += pc * kn
    return w


def verify_abel_recurrence_and_mehler_fubini() -> dict[str, object]:
    """Verify:
      (1) Exact Abel power recurrence B_m(q) vs 45-digit quadrature for m = 0..10.
      (2) Direct 2D quadrature cross-check of closed-form Abel series A_beta(x, q) across 4 points.
      (3) Exact Mehler-Dirichlet Fubini collapse (A3f p*(1-2p)^4 normalization) across all 48 (func, beta, l, x) points:
            I_l^{(beta)}(x) = int_0^{1/2} p W_beta(x, p) P_l(1 - 2 x p^2) dp
                            = (1 / pi) * (theta_0(x) / sqrt(x)) * int_0^1 cos((l + 1/2) theta_0(x) tau) Phi_{beta, x}(tau) dtau
          to < 1e-35, AND exact convex sum match G_{beta, k}(x) / x^3.
    """
    mp.mp.dps = 45

    # (1) Abel recurrence check
    max_abel_err = mp.mpf(0)
    for q_str in ("0.05", "0.21", "0.43"):
        q = mp.mpf(q_str)
        s_max = mp.sqrt(mp.mpf("0.25") - q * q)
        tbl = abel_power_table_mp(10, q)
        for m in range(11):
            exact_v = tbl[m]
            quad_v = mp.quad(lambda s, mm=m, qq=q: (qq * qq + s * s) ** (mp.mpf(mm) / 2), [0, s_max])
            err = abs(exact_v - quad_v) / abs(exact_v)
            if err > max_abel_err:
                max_abel_err = err

    def W_beta(x: mp.mpf, p: mp.mpf, beta: int, alpha: mp.mpf, a0: mp.mpf, a1: mp.mpf) -> mp.mpf:
        u = x * p * p
        phi = (1 - 2 * p) ** 4
        mu = a0 + a1 * p * p
        return phi * (2 - u) / ((1 - u) ** beta) * (1 - alpha * mu * x * x / (1 - u))

    def A_beta_quad(x: mp.mpf, q: mp.mpf, beta: int, alpha: mp.mpf, a0: mp.mpf, a1: mp.mpf) -> mp.mpf:
        d = mp.mpf("0.25") - q * q
        if d <= 0:
            return mp.mpf(0)
        s_max = mp.sqrt(d)
        return mp.quad(lambda s: W_beta(x, mp.sqrt(q * q + s * s), beta, alpha, a0, a1), [0, s_max])

    def A_beta_series(w_coeffs: list[mp.mpf], q: mp.mpf) -> mp.mpf:
        bs = abel_power_table_mp(len(w_coeffs) - 1, q)
        return mp.fsum(c * b for c, b in zip(w_coeffs, bs))

    funcs = [
        ("pure_positive_alpha_7_10", mp.mpf(7) / 10, mp.mpf(1), mp.mpf(0)),
        ("ortho_c1_free_alpha_3_10", mp.mpf(3) / 10, mp.mpf(56) / 29, mp.mpf(-1008) / 29),
    ]

    # (2) Direct quadrature cross-check of A_beta_series == A_beta_quad to < 1e-35
    for fname, al, a0, a1 in funcs:
        for beta in (3, 5):
            x = mp.mpf("0.8")
            wc = _w_poly_coeffs_mp(x, beta, al, a0, a1, n_max=65)
            q = mp.mpf("0.17")
            v_ser = A_beta_series(wc, q)
            v_qd = A_beta_quad(x, q, beta, al, a0, a1)
            err = abs(v_ser - v_qd) / abs(v_qd)
            if err > max_abel_err:
                max_abel_err = err

    # (3) All 48 Mehler-Dirichlet Fubini checks using fast closed-form A_beta_series
    fubini_rows: list[dict[str, object]] = []
    max_fubini_err = mp.mpf(0)
    for fname, al, a0, a1 in funcs:
        for beta in (3, 5):
            for x_str in ("0.01", "0.5", "1.0"):
                x = mp.mpf(x_str)
                wc = _w_poly_coeffs_mp(x, beta, al, a0, a1, n_max=65)
                th0 = 2 * mp.asin(mp.sqrt(x) / 2)
                sx = mp.sqrt(x)
                for l_val in (0, 1, 5, 20):
                    lhs = mp.quad(
                        lambda p, xx=x, bb=beta, ll=l_val, a_=al, b0=a0, b1=a1: p
                        * W_beta(xx, p, bb, a_, b0, b1)
                        * mp.legendre(ll, 1 - 2 * xx * p * p),
                        [0, mp.mpf("0.5")],
                    )
                    om = (mp.mpf(l_val) + mp.mpf("0.5")) * th0
                    rhs = (th0 / (mp.pi * sx)) * mp.quad(
                        lambda tau, w_=om, th=th0, s_=sx, wcs=wc: mp.cos(w_ * tau)
                        * A_beta_series(wcs, mp.sin(th * tau / 2) / s_),
                        [0, mp.mpf("0.25"), mp.mpf("0.5"), 1],
                    )
                    rel = abs(lhs - rhs) / abs(lhs)
                    if rel > max_fubini_err:
                        max_fubini_err = rel
                    fubini_rows.append(
                        {
                            "functional": fname,
                            "beta": beta,
                            "ell": l_val,
                            "x": x_str,
                            "lhs": float(lhs),
                            "rhs": float(rhs),
                            "rel_err": float(rel),
                        }
                    )

    # (3) Direct A3f G_{beta, k}(x) / x^3 vs convex sum_{r=0}^beta gamma_r^{(beta)}(k) I_{k+r}^{(beta)}(x)
    w_sym = {3: symbolic_jacobi_to_legendre_weights(3), 5: symbolic_jacobi_to_legendre_weights(5)}
    k_sym = sp.Symbol("k", integer=True, nonnegative=True)
    max_convex_kernel_err = mp.mpf(0)
    for fname, al, a0, a1 in funcs:
        for beta in (3, 5):
            for kv in (0, 5, 55):
                x = mp.mpf("0.75")
                direct = mp.quad(
                    lambda p, xx=x, bb=beta, kk=kv, a_=al, b0=a0, b1=a1: p
                    * ((1 - 2 * p) ** 4)
                    * (2 - xx * p * p)
                    * (1 - a_ * (b0 + b1 * p * p) * xx * xx / (1 - xx * p * p))
                    * mp.jacobi(kk, 0, bb, 1 - 2 * xx * p * p),
                    [0, mp.mpf("0.5")],
                )
                conv = mp.mpf(0)
                for r in range(beta + 1):
                    gr = sp.Rational(w_sym[beta][r].subs(k_sym, kv))
                    gr_mp = mp.mpf(int(gr.p)) / mp.mpf(int(gr.q))
                    il = mp.quad(
                        lambda p, xx=x, bb=beta, ll=kv + r, a_=al, b0=a0, b1=a1: p
                        * W_beta(xx, p, bb, a_, b0, b1)
                        * mp.legendre(ll, 1 - 2 * xx * p * p),
                        [0, mp.mpf("0.5")],
                    )
                    conv += gr_mp * il
                rel = abs(direct - conv) / abs(direct)
                if rel > max_convex_kernel_err:
                    max_convex_kernel_err = rel

    # (4) 4 Live Negative Mutation Controls
    mutations: dict[str, bool] = {}
    # Mut 1: Perturb gamma_0^{(3)}(k) by +1/100 -> unit sum breaks
    w3 = symbolic_jacobi_to_legendre_weights(3)
    w3_mut = dict(w3)
    w3_mut[0] = w3_mut[0] + sp.Rational(1, 100)
    mutations["mut1_perturbed_gamma0_breaks_unit_sum"] = bool(sp.simplify(sum(w3_mut.values()) - 1) != 0)

    # Mut 2: Flip sign of gamma_1^{(5)}(k) -> polynomial identity breaks at k=2
    w5 = symbolic_jacobi_to_legendre_weights(5)
    u = sp.Symbol("u")
    lhs_k2 = sp.expand((1 - u) ** 5 * sp.jacobi(2, 0, 5, 1 - 2 * u))
    rhs_k2_mut = sp.expand(
        sum(
            ((-1 if r == 1 else 1) * w5[r].subs(k_sym, 2)) * sp.legendre(2 + r, 1 - 2 * u)
            for r in range(6)
        )
    )
    mutations["mut2_flipped_gamma1_breaks_poly_identity"] = bool(sp.expand(lhs_k2 - rhs_k2_mut) != 0)

    # Mut 3: Drop theta_0(x)/sqrt(x) factor in Mehler-Dirichlet at x=1 -> fails by ~4.7%
    row_x1 = next(r for r in fubini_rows if r["functional"] == "pure_positive_alpha_7_10" and r["beta"] == 5 and r["ell"] == 5 and r["x"] == "1.0")
    th0_1 = float(mp.pi / 3)
    err_no_jac = abs(row_x1["lhs"] - row_x1["rhs"] / th0_1) / abs(row_x1["lhs"])
    mutations["mut3_dropped_theta0_jacobian_fails"] = bool(err_no_jac > 1e-2)

    # Mut 4: Corrupt Abel recurrence m -> m+1 at m=4, q=0.21
    q_m = mp.mpf("0.21")
    r_m = mp.sqrt(mp.mpf("0.25") - q_m * q_m)
    b2_true = abel_power_exact_mp(2, q_m)
    b4_true = abel_power_exact_mp(4, q_m)
    b4_mut = (mp.ldexp(r_m, -4) + 5 * q_m * q_m * b2_true) / 5
    mutations["mut4_corrupted_abel_recurrence_fails"] = bool(abs(b4_mut - b4_true) / abs(b4_true) > 1e-2)

    mutations_killed = sum(1 for v in mutations.values() if v is True)
    return {
        "max_abel_recurrence_rel_err": float(max_abel_err),
        "max_mehler_fubini_rel_err": float(max_fubini_err),
        "max_convex_kernel_rel_err": float(max_convex_kernel_err),
        "fubini_checks_count": len(fubini_rows),
        "fubini_sample_rows": fubini_rows[:8],
        "mutations": mutations,
        "mutations_killed": mutations_killed,
    }


def run_g0() -> dict[str, object]:
    b3 = verify_convex_jacobi_to_legendre(3)
    b5 = verify_convex_jacobi_to_legendre(5)
    mf = verify_abel_recurrence_and_mehler_fubini()
    max_err = max(
        float(mf["max_abel_recurrence_rel_err"]),
        float(mf["max_mehler_fubini_rel_err"]),
        float(mf["max_convex_kernel_rel_err"]),
    )
    grade = grade_g0_identities(
        beta3_convex_exact=bool(b3["all_exact"]),
        beta5_convex_exact=bool(b5["all_exact"]),
        mehler_fubini_max_rel_err=max_err,
        mutations_killed=int(mf["mutations_killed"]),
    )
    return {
        "unit": "G0_jacobi_legendre_mehler_identities",
        "grade": grade,
        "convex_jacobi_to_legendre_beta3": b3,
        "convex_jacobi_to_legendre_beta5": b5,
        "abel_and_mehler_fubini": mf,
        "overall_max_rel_err": max_err,
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_g0()
    OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "wrote": str(OUT_JSON),
        "grade": res["grade"],
        "overall_max_rel_err": res["overall_max_rel_err"],
        "mutations_killed": res["abel_and_mehler_fubini"]["mutations_killed"],
    }, indent=2, allow_nan=False))
    return 0 if res["grade"] == "VERIFIED_PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
