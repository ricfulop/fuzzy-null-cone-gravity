"""X-A1-Ex2 audit P2b: independent exact recomputation of the E1 Table 2 failure classes (target d8fe83d7).

Zero target imports. Inputs: the printed Table 2 rows (transcribed in p2a_table2_constraints.py from the alphaXiv
extraction sha256 bb580c6f..., cross-checked against the PDF by @xenon #3640) and HMRV Eqs. (3.5), (3.10), (3.51).
Target values are read only as JSON from results/e1_table2_audit.json via `git show` with the gate's sha check.

Checks
  K  Eq. (3.10) kernels, with u = -y m^2, reduce to the m^4-normalised forms used by E1 (sympy, exact).
  N  The (3.5) normalisation cos(t) mu0 + 4 sin(t) mu1 = -1 and the log integral reproduce (3.54) and (3.55).
  X  Exact moments mu0, mu1, psi2, psi4, psi6, d3_ex, delta = psi2_ex - mu1, A = 3 c1 - c2 equal E1's strings.
  R  Rounding attribution: |psi4_pub| against the largest shift the 4-decimal print of d1..d3 can cause.
  S  Small-y series of K1 = Ig1 - I01 and K2 = Ig2 - I02 (sign '-I_0', as E1 adopts): coefficients of
     x (B), l^2 x^2 (psi4), l^2 x^3 (psi6), which fix the necessary conditions psi4 = 0, psi6 <= 0, psi2 = mu1.
  E  Exact x = 1 endpoints: bug4 int phi0 p^4/(1+p^2), bug5 (l = 2) mu0 + int phi_g p^2/(1+p^2), and the
     companion K1 condition -int phi0 p^4/(1-p^2) that E1 does not test, certified with interval pi and ln 2.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with sympy --with mpmath \
       python p2b_e1_exact_layer.py
"""
import hashlib
import json
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
TOP = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True).stdout.strip()
GATE = json.loads((HERE / "design_gate.json").read_text())
TPATH, TCOMMIT = GATE["target"]["path"], GATE["target"]["commit"]
TABLE2 = {  # printed HMRV Table 2 (theta: c1, c2, c3, d1, d2, d3), identical to p2a_table2_constraints.py
    "pi/2": ("58.8508", "-95.2201", "-166.4664", "-855.8213", "3129.6066", "-2676.5321"),
    "5pi/8": ("59.5901", "-96.4164", "-168.5580", "-866.5732", "3168.9249", "-2710.1583"),
    "3pi/4": ("39.0239", "117.0110", "-377.2315", "-175.9453", "643.4036", "-550.2567"),
    "7pi/8": ("16.5636", "49.6517", "-21.65410", "300.0060", "-760.9365", "409.8483"),
    "pi": ("11.0348", "33.0782", "-14.4261", "199.92585", "-507.1523", "273.2191"),
}


def git_show(rel):
    raw = subprocess.run(["git", "show", f"{TCOMMIT}:{TPATH}/{rel}"], cwd=TOP, capture_output=True, check=True).stdout
    assert hashlib.sha256(raw).hexdigest() == GATE["target"]["files_sha256"][rel], f"target pin mismatch {rel}"
    return raw


def mom(n):
    """int_0^1 (1-p)^3 p^n dp = 3! n! / (n+4)! = 6 / ((n+1)(n+2)(n+3)(n+4))."""
    return Fr(6, (n + 1) * (n + 2) * (n + 3) * (n + 4))


def phi_poly(a1, a2, a3):
    """Monomial coefficients of (1-p)^3 (a1 p + a2 p^2 + a3 p^3)."""
    out = [Fr(0)] * 7
    for i, b in enumerate((1, -3, 3, -1)):
        for j, a in enumerate((0, a1, a2, a3)):
            out[i + j] += b * a
    return out


def int_over(poly, sign):
    """Exact int_0^1 P(p)/(1 + sign p^2) dp for sign = +1 (pi/4, ln2/2) or P divisible by (1-p) for sign = -1.

    Returns (rational, coeff_of_pi, coeff_of_ln2)."""
    p = sp.Symbol("p")
    P = sum(sp.Rational(c.numerator, c.denominator) * p**k for k, c in enumerate(poly))
    val = sp.integrate(sp.cancel(P / (1 + sign * p**2)), (p, 0, 1))
    val = sp.expand(sp.nsimplify(val))
    cpi, cl2 = val.coeff(sp.pi), val.coeff(sp.log(2))
    rat = sp.nsimplify(sp.expand(val - cpi * sp.pi - cl2 * sp.log(2)))
    assert rat.is_Rational and cpi.is_Rational and cl2.is_Rational, val
    return Fr(int(rat.p), int(rat.q)), Fr(int(cpi.p), int(cpi.q)), Fr(int(cl2.p), int(cl2.q))


def iv_eval(t):
    mp.iv.dps = 60
    r, a, b = t
    q = lambda f: mp.iv.mpf(f.numerator) / f.denominator
    return q(r) + q(a) * mp.iv.pi + q(b) * mp.iv.log(2)


def check_K():
    """(3.10) -> m^4-normalised kernels. F1 = 2F1(-l,l+1;1;-u/m^2) = P_l(1-2y), F2 = 2F1(2-l,l+3;1;-u/m^2)."""
    u, m, y, L, F1, F2 = sp.symbols("u m y L F1 F2")
    Ig1 = (u + m**2 * F1) / (m**4 * (u + m**2))
    Ig2 = (u + (u - m**2) * F2) / (m**4 * (u - m**2))
    I01 = L * (L + 1) * u**2 / (m**6 * (u + m**2)) + (u - u * F1) / (m**2 * (u + m**2) ** 2)
    I02 = L * (L + 1) * u**2 / (m**6 * (u - m**2)) + u * (m**2 - 7 * u + (u - m**2) * F2) / (m**6 * (u - m**2))
    sub = {u: -y * m**2}
    want = {"Ig1": (F1 - y) / (1 - y), "Ig2": F2 + y / (1 + y),
            "I01": L * (L + 1) * y**2 / (1 - y) - y * (1 - F1) / (1 - y) ** 2,
            "I02": -L * (L + 1) * y**2 / (1 + y) + y * (1 + 7 * y - (1 + y) * F2) / (1 + y)}
    got = {"Ig1": Ig1, "Ig2": Ig2, "I01": I01, "I02": I02}
    ok = {k: sp.simplify(m**4 * got[k].subs(sub) - want[k]) == 0 for k in want}
    # Jacobi identification and the l = 2 identity I02(l=2, y=1) = 0 (P_0^{(0,4)} = 1)
    yy = sp.Symbol("yy")
    jac = all(sp.simplify(sp.hyper([2 - l, l + 3], [1], yy).rewrite(sp.jacobi) if False else
                          sp.expand_func(sp.hyper([2 - l, l + 3], [1], yy)) - sp.jacobi(l - 2, 0, 4, 1 - 2 * yy)) == 0
              for l in range(2, 9))
    leg = all(sp.simplify(sp.expand_func(sp.hyper([-l, l + 1], [1], yy)) - sp.legendre(l, 1 - 2 * yy)) == 0
              for l in range(0, 9))
    i02_l2 = sp.simplify(want["I02"].subs({L: 2, F2: 1}))
    return {"kernels_match": ok, "hyper_is_jacobi_0_4_l2to8": jac, "hyper_is_legendre_l0to8": leg,
            "I02_l2_identically_zero": i02_l2 == 0}


def check_N():
    t, c1, c2, c3 = sp.symbols("t c1 c2 c3")
    m = lambda n: sp.Rational(6, (n + 1) * (n + 2) * (n + 3) * (n + 4))
    mu0 = c1 * m(1) + c2 * m(2) + c3 * m(3)
    mu1 = c1 * m(3) + c2 * m(4) + c3 * m(5)
    # (3.5): Ig|low = -1/(M_P^2 u) + g2 - 4 beta2 u/M_P^2 with u = -p^2; (3.52) g2 = a cos t/M^4, beta2 = a M_P^2 sin t/M^6
    c3sol = sp.solve(sp.Eq(sp.cos(t) * mu0 + 4 * sp.sin(t) * mu1, -1), c3)[0]
    c3pr = -3 * (3 * c1 * (4 * sp.sin(t) + 7 * sp.cos(t)) + c2 * (6 * sp.sin(t) + 7 * sp.cos(t)) + 420) / (
        10 * sp.sin(t) + 9 * sp.cos(t))
    p, e = sp.symbols("p e", positive=True)
    logint = sp.integrate((1 - p) ** 3 * (c1 * p + c2 * p**2 + c3 * p**3) / p**2, (p, e, 1))
    c0 = sp.limit(sp.expand(logint - c1 * sp.log(1 / e)), e, 0)
    c0pr = -(c1 * (1179 * sp.cos(t) + 1208 * sp.sin(t)) - 24 * c2 * (3 * sp.cos(t) + 4 * sp.sin(t)) + 3780) / (
        60 * (9 * sp.cos(t) + 10 * sp.sin(t)))
    return {"normalisation": "cos(t) mu0 + 4 sin(t) mu1 = -1", "c0_from_log_integral": str(sp.expand(c0)),
            "eq354_derived": sp.simplify(c3sol - c3pr) == 0,
            "eq355_derived": sp.simplify(c0.subs(c3, c3pr) - c0pr) == 0}


def check_S():
    """Small-y series (P -> F, sign '-I_0'): K1 = Ig1 - I01, K2 = Ig2 - I02 in powers of y, with L^2 y^2 terms."""
    y, L, F = sp.symbols("y L F")
    K1 = (F - y) / (1 - y) - (L * (L + 1) * y**2 / (1 - y) - y * (1 - F) / (1 - y) ** 2)
    K2 = (F + y / (1 + y)) - (-L * (L + 1) * y**2 / (1 + y) + y * (1 + 7 * y - (1 + y) * F) / (1 + y))
    out = {}
    for name, K, g_sign in (("K1", K1, -1), ("K2", K2, +1)):
        s = sp.expand(sp.series(K, y, 0, 4).removeO())
        # phi_g multiplies the Ig part, phi0 the I0 part; split by tracking each part separately
        Ig = (F - y) / (1 - y) if name == "K1" else F + y / (1 + y)
        I0 = sp.simplify(Ig - K)
        sg = sp.expand(sp.series(Ig, y, 0, 3).removeO())
        s0 = sp.expand(sp.series(I0, y, 0, 4).removeO())
        out[name] = {
            # decayed regime F -> 0 (fixed b, large b): coefficient of y in the Ig part and in the I0 part
            "Ig_y_coeff_at_F0": str(sg.coeff(y, 1).subs(F, 0)),
            "minusI0_y_coeff_at_F0": str(-s0.coeff(y, 1).subs(F, 0)),
            "minusI0_L2y2_coeff": str(sp.expand(-s0.coeff(y, 2)).coeff(L, 2)),
            "minusI0_L2y3_coeff": str(sp.expand(-s0.coeff(y, 3)).coeff(L, 2)),
            "full_series_has_L": bool(s.has(L)),
        }
    return out


def main():
    target = json.loads(git_show("results/e1_table2_audit.json"))["rays"]
    K, N, S = check_K(), check_N(), check_S()
    rays, summary = {}, {"x_match": 0, "r_not_rounding": 0, "bug4_neg": [], "bug5_neg": [], "k1x1_neg": [],
                         "delta_pos": [], "delta_neg": []}
    for name, row in TABLE2.items():
        c1, c2, c3, d1, d2, d3 = (Fr(v) for v in row)
        mu0 = c1 * mom(1) + c2 * mom(2) + c3 * mom(3)
        mu1 = c1 * mom(3) + c2 * mom(4) + c3 * mom(5)
        psi = lambda k, a3: d1 * mom(1 + k) + d2 * mom(2 + k) + a3 * mom(3 + k)
        psi4_pub = psi(4, d3)
        d3_ex = -(d1 * mom(5) + d2 * mom(6)) / mom(7)
        psi2_ex, psi6_ex = psi(2, d3_ex), psi(6, d3_ex)
        delta, A = psi2_ex - mu1, 3 * c1 - c2
        t = target[name]
        x_ok = (str(mu0) == t["mu0_exact"] and str(mu1) == t["mu1_exact"] and str(A) == t["lead_3c1_minus_c2"]
                and str(psi4_pub) == t["bug2_psi4_rounding"]["psi4_published_exact"]
                and str(delta) == t["bug3_psi2_ne_mu1"]["psi2_minus_mu1_exact"]
                and abs(float(d3_ex) - t["bug2_psi4_rounding"]["d3_exact_for_psi4_zero"]) < 1e-9
                and abs(float(psi6_ex) - t["bug3_psi2_ne_mu1"]["psi6_after_psi4_fix_float"]) < 1e-15)
        summary["x_match"] += x_ok
        # R: worst-case psi4 shift from +-5e-5 (5e-6 for the 5-decimal d1 at theta = pi) print rounding
        half = [Fr(1, 2 * 10 ** (len(v.split(".")[1]))) for v in row[3:]]
        r_bound = sum(h * mom(4 + k) for h, k in zip(half, (1, 2, 3)))
        ratio = abs(psi4_pub) / r_bound
        summary["r_not_rounding"] += ratio > 1
        # E: exact x = 1 endpoints (sign '-I_0', psi4-fixed phi0)
        ph0, phg = phi_poly(d1, d2, d3_ex), phi_poly(c1, c2, c3)
        b4 = iv_eval(int_over([Fr(0)] * 4 + ph0, +1))                      # -P2(1): K2 l^2 coefficient at x = 1
        r5 = int_over([Fr(0)] * 2 + phg, +1)
        b5 = iv_eval((r5[0] + mu0, r5[1], r5[2]))                            # K2(l = 2, x = 1)
        k1 = iv_eval(int_over([Fr(0)] * 4 + ph0, -1))                        # K1 l^2 coefficient at x = 1 is -k1
        sgn = lambda iv: 1 if iv.a > 0 else (-1 if iv.b < 0 else 0)
        if sgn(b4) < 0:
            summary["bug4_neg"].append(name)
        if sgn(b5) < 0:
            summary["bug5_neg"].append(name)
        if sgn(k1) > 0:
            summary["k1x1_neg"].append(name)
        (summary["delta_pos"] if delta > 0 else summary["delta_neg"]).append(name)
        rays[name] = {
            "exact_match_E1": x_ok, "mu0": str(mu0), "mu1": str(mu1), "A_3c1_minus_c2": str(A),
            "psi4_published": str(psi4_pub), "psi4_published_float": float(psi4_pub),
            "psi4_print_rounding_bound": float(r_bound), "psi4_over_rounding_bound": float(ratio),
            "d3_published": row[5], "d3_for_psi4_zero": float(d3_ex), "d3_shift": float(d3_ex - Fr(row[5])),
            "psi2_ex": float(psi2_ex), "delta_psi2_minus_mu1": str(delta), "delta_float": float(delta),
            "psi6_ex": float(psi6_ex), "psi6_ex_nonpositive": psi6_ex <= 0,
            "valley_channel": "K2 (Ig2 - I02)" if delta > 0 else "K1 (Ig1 - I01)",
            "asymptotic_b_threshold_A_psi6_over_delta2": float(abs(A * psi6_ex) / delta**2),
            "bug4_int_phi0_p4_over_1pp2": [float(b4.a), float(b4.b)], "bug4_certified_negative": sgn(b4) < 0,
            "bug5_K2_l2_x1": [float(b5.a), float(b5.b)], "bug5_certified_negative": sgn(b5) < 0,
            "k1_x1_int_phi0_p4_over_1mp2": [float(k1.a), float(k1.b)],
            "k1_x1_l2_coeff_certified_negative": sgn(k1) > 0,
        }
    p2b_pass = (all(K["kernels_match"].values()) and K["hyper_is_jacobi_0_4_l2to8"] and K["hyper_is_legendre_l0to8"]
                and K["I02_l2_identically_zero"] and N["eq354_derived"] and N["eq355_derived"]
                and summary["x_match"] == 5 and sorted(summary["bug4_neg"]) == sorted(["pi/2", "5pi/8", "3pi/4"])
                and sorted(summary["bug5_neg"]) == sorted(["pi/2", "5pi/8"]))
    out = {"schema": "wave25_XA1_ex2_audit_p2b_v1", "target_commit": TCOMMIT, "kernels_3p10": K,
           "normalisation_3p54_3p55": N, "small_y_series": S, "rays": rays, "summary": summary,
           "P2b_pass": bool(p2b_pass)}
    (HERE / "p2b_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({"K": K, "N": N, "S": S, "summary": summary, "P2b_pass": p2b_pass}, indent=1))
    for n, r in rays.items():
        print(n, r["psi4_over_rounding_bound"], r["d3_shift"], r["valley_channel"], r["psi6_ex"],
              r["k1_x1_int_phi0_p4_over_1mp2"], r["bug4_int_phi0_p4_over_1pp2"], r["bug5_K2_l2_x1"])


if __name__ == "__main__":
    main()
