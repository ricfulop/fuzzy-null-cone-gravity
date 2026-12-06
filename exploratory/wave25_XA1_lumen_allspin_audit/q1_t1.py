"""Q1: independent re-check of @lumen 45fde00c T1 (7 foundational identities).  Zero target imports.

Method differs from the target where possible: identities 4-5 are checked as exact Fraction polynomial identities in y
over a much wider l range (target: sympy, l <= 10); identity 6 at 50 digits at sampled alpha including r''(1) (target
asserts four conditions symbolically); identity 7 by direct grid evaluation of the sinc inequality, the true
sup of sqrt(z)|J_1(z)| by root-finding, and Nicholson monotonicity on a grid.
"""
import hashlib
import json
import subprocess
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

import mpmath as mp
import sympy as sp

GATE = json.loads(Path("design_gate.json").read_text())
COMMIT = GATE["target"]["commit"]
T1_RES = "exploratory/wave25_A1_rtail_allspin_cert/results/t1_results.json"
RUNGS = ["28.01", "28.1", "29", "30"]
LMAX = 80


def target_t1():
    raw = subprocess.run(["git", "show", f"{COMMIT}:{T1_RES}"], check=True, capture_output=True).stdout
    assert hashlib.sha256(raw).hexdigest() == GATE["target"]["files_sha256"][T1_RES], "target pin mismatch"
    return json.loads(raw)


# ------------------------------------------------------------ exact polynomial helpers (coefficient lists in y)
def jac(n, a, b):
    """P_n^(a,b)(1 - 2y) as y-coefficients: (a+1)_n/n! 2F1(-n, n+a+b+1; a+1; y)."""
    lead = Fr(1)
    for i in range(n):
        lead = lead * (a + 1 + i) / (i + 1)
    out, t = [], lead
    for k in range(n + 1):
        out.append(t)
        t = t * (-(n - k)) * (n + a + b + 1 + k) / ((a + 1 + k) * (k + 1))
    return out


def leg(n):
    return jac(n, 0, 0)


def padd(*ps):
    m = max(len(p) for p in ps)
    out = [Fr(0)] * m
    for p in ps:
        for i, c in enumerate(p):
            out[i] += c
    return trim(out)


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                out[i + j] += u * v
    return trim(out)


def pscale(a, s):
    return trim([c * s for c in a])


def pdiff(a):
    return trim([i * c for i, c in enumerate(a)][1:]) or [Fr(0)]


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def c5(l):
    l = Fr(l)
    return {-2: (l + 1) * (l + 2) / (4 * (2 * l - 1) * (2 * l + 1)), -1: (l + 2) / (2 * (2 * l + 1)),
            0: 3 * (l - 1) * (l + 2) / (2 * (2 * l - 1) * (2 * l + 3)), 1: (l - 1) / (2 * (2 * l + 1)),
            2: l * (l - 1) / (4 * (2 * l + 1) * (2 * l + 3))}


def phi_coeffs(c1):
    a = [Fr(0), c1, (Fr(2100) - 51 * c1) / 8, Fr(63) * (c1 - 60) / 8]
    return pmul([Fr(1), Fr(-3), Fr(3), Fr(-1)], a)


def mu_direct(c1, j):
    return sum(c / (n + 2 * j + 1) for n, c in enumerate(phi_coeffs(c1)))


def mu_closed(c1, j):
    return Fr(15 * (j - 1)) * ((c1 - 84) * j - 84) / (2 * (j + 1) * (j + 2) * (j + 3) * (2 * j + 3) * (2 * j + 5) * (2 * j + 7))


# ------------------------------------------------------------ identity 1 + 2
def id1_id2(tgt):
    rows = {}
    for r in RUNGS:
        c1 = Fr(r)
        mus = [mu_direct(c1, j) for j in range(301)]
        closed_ok = all(mus[j] == mu_closed(c1, j) for j in range(301))
        sign_ok = mus[0] == 1 and mus[1] == 0 and all(m < 0 for m in mus[2:])
        decay_ok = all(-mus[j + 1] < -mus[j] for j in range(2, 300))
        a1 = -mus[2]
        a2_reg2 = -mus[2] - (-mus[3]) * Fr(3, 20)
        a2_k6 = sum(-mus[2 * m] + mus[2 * m + 1] for m in range(1, 7))
        t = tgt["mu_j_and_a1_a2"]["per_rung"][str(c1)]
        rows[r] = {"closed_form_eq_direct_j_le_300": closed_ok, "sign_ok": sign_ok, "strict_decay_j_le_300": decay_ok,
                   "abs_mu2": str(a1), "a2_region2": str(a2_reg2), "a2_K6": str(a2_k6),
                   "match_target": (str(a1), str(-mus[3]), str(a2_reg2), str(a2_k6)) ==
                                   (t["abs_mu2"], t["abs_mu3"], t["a2_region2_lower_coeff"], t["a2_global_lower_coeff_K6"])}
        # numeric validity of the A2 lower bounds on a grid (A2 = int phi y/(1+y) dp, closed-form free)
        mp.mp.dps = 30
        cm = mp.mpf(c1.numerator) / c1.denominator
        ph = lambda p: (1 - p) ** 3 * (cm * p + (2100 - 51 * cm) / 8 * p**2 + 63 * (cm - 60) / 8 * p**3)
        worst_reg2, worst_glob, worst_a1 = mp.inf, mp.inf, mp.inf
        for k in range(1, 81):
            x = mp.mpf(k) / 80
            A2 = mp.quad(lambda p: ph(p) * x * p * p / (1 + x * p * p), [0, 1])
            A1 = -mp.quad(lambda p: ph(p) * x * p * p / (1 - x * p * p), [0, 0.5, 1])
            worst_glob = min(worst_glob, A2 / x**2 - mp.mpf(a2_k6.numerator) / a2_k6.denominator)
            worst_a1 = min(worst_a1, A1 / x**2 - mp.mpf(a1.numerator) / a1.denominator)
            if x <= mp.mpf(3) / 20:
                worst_reg2 = min(worst_reg2, A2 / x**2 - mp.mpf(a2_reg2.numerator) / a2_reg2.denominator)
        rows[r].update({"grid_min_A1_minus_bound": float(worst_a1), "grid_min_A2_minus_reg2_bound": float(worst_reg2),
                        "grid_min_A2_minus_K6_bound": float(worst_glob)})
    # universal decay re-derived: numerator of |mu_j| - |mu_{j+1}| in (t = j-2, d = 84-c1) has positive coefficients
    j, d, t = sp.symbols("j d t", nonnegative=True)
    c1s = 84 - d
    mc = lambda jj: -15 * (jj - 1) * ((c1s - 84) * jj - 84) / (2 * (jj + 1) * (jj + 2) * (jj + 3) * (2 * jj + 3) * (2 * jj + 5) * (2 * jj + 7))
    num, den = sp.fraction(sp.together(mc(j) - mc(j + 1)))
    pn = sp.Poly(sp.expand(num.subs(j, t + 2)), t, d)
    pd = sp.Poly(sp.expand(den.subs(j, t + 2)), t, d)
    universal = all(c > 0 for c in pn.coeffs()) and all(c > 0 for c in pd.coeffs())
    # mutation: c1 = 90 > 84 must break the sign claim at large j
    mut = all(mu_closed(Fr(90), jj) < 0 for jj in range(2, 200))
    return {"per_rung": rows, "universal_strict_decay_poly_positive": universal, "mutation_c1_90_all_negative": mut}


# ------------------------------------------------------------ identity 3 (Ig1 SL boundary)
def id3():
    p, x, c1 = sp.symbols("p x c1")
    phi = (1 - p) ** 3 * (c1 * p + (sp.Rational(2100) - 51 * c1) / 8 * p**2 + sp.Rational(63, 8) * (c1 - 60) * p**3)
    f1 = phi / (1 - p**2 * x)
    T = -sp.diff(p * (1 - p**2 * x) * sp.diff(sp.cancel(f1 / p), p), p)
    return {"f1_p0": sp.simplify(f1.subs(p, 0)) == 0, "f1_p1": sp.simplify(f1.subs(p, 1)) == 0,
            "df1_p1": sp.simplify(sp.diff(f1, p).subs(p, 1)) == 0,
            "x1_removable": sp.simplify(sp.cancel(phi / (1 - p**2)).subs(p, 1)) == 0,
            "T_p0_eq_75(c1-28)/8": sp.simplify(T.subs(p, 0) - sp.Rational(75, 8) * (c1 - 28)) == 0,
            "T_p1_zero": sp.simplify(T.subs(p, 1)) == 0}


# ------------------------------------------------------------ identities 4, 5 (exact Fraction polynomials)
def id4_id5():
    bad4, bad5a, bad5b, bad5c = [], [], [], []
    one_m_y4 = [Fr(1), Fr(-4), Fr(6), Fr(-4), Fr(1)]
    for l in range(2, LMAX + 1):
        lhs = pmul(one_m_y4, jac(l - 2, 0, 4))
        cc = c5(l)
        rhs = padd(*[pscale(leg(l + jo), cj) for jo, cj in cc.items()])
        if lhs != rhs or sum(cc.values()) != 1 or not all(v > 0 for v in cc.values()):
            bad4.append(l)
    for n in range(0, LMAX + 1):
        # 5a: d^2/dy^2 [y^2 P_n^(2,2)] = (n+1)(n+2) P_n^(0,4)
        if pdiff(pdiff([Fr(0), Fr(0)] + jac(n, 2, 2))) != pscale(jac(n, 0, 4), (n + 1) * (n + 2)):
            bad5a.append(n)
        # 5b: y(1-y) P_n^(2,2)(1-2y) = [2 z P'_{n+2}(z) - (n+2)(n+3) P_{n+2}] / ((n+3)(n+4)),  dP/dz = -(1/2) dP/dy
        P = leg(n + 2)
        two_z_dPdz = pmul([Fr(1), Fr(-2)], pscale(pdiff(P), Fr(-1)))
        rhs = pscale(padd(two_z_dPdz, pscale(P, -(n + 2) * (n + 3))), Fr(1, (n + 3) * (n + 4)))
        if pmul([Fr(0), Fr(1), Fr(-1)], jac(n, 2, 2)) != rhs:
            bad5b.append(n)
        # 5c: (1 - z^2) P'_m(z) = m(m+1)/(2m+1) (P_{m-1} - P_{m+1}),  m = n+2;  1 - z^2 = 4y(1-y)
        m = n + 2
        lhs = pmul([Fr(0), Fr(4), Fr(-4)], pscale(pdiff(leg(m)), Fr(-1, 2)))
        if lhs != pscale(padd(leg(m - 1), pscale(leg(m + 1), -1)), Fr(m * (m + 1), 2 * m + 1)):
            bad5c.append(n)
    # independent symbolic sum and positivity for real l >= 2
    l = sp.symbols("l", positive=True)
    cs = [(l + 1) * (l + 2) / (4 * (2 * l - 1) * (2 * l + 1)), (l + 2) / (2 * (2 * l + 1)),
          3 * (l - 1) * (l + 2) / (2 * (2 * l - 1) * (2 * l + 3)), (l - 1) / (2 * (2 * l + 1)), l * (l - 1) / (4 * (2 * l + 1) * (2 * l + 3))]
    sum_one = sp.simplify(sum(cs) - 1) == 0
    # mutation: swapping c_{+2} and c_{-2} must break the identity at l = 6
    cc = c5(6)
    cc[2], cc[-2] = cc[-2], cc[2]
    mut_broken = pmul(one_m_y4, jac(4, 0, 4)) != padd(*[pscale(leg(6 + jo), cj) for jo, cj in cc.items()])
    return {"l_range_id4": [2, LMAX], "n_range_id5": [0, LMAX], "id4_failures": bad4, "id5a_failures": bad5a,
            "id5b_failures": bad5b, "id5c_failures": bad5c, "id4_sum_one_symbolic": sum_one,
            "mutation_swapped_coeffs_breaks": mut_broken}


# ------------------------------------------------------------ identity 6 (phase elimination), 50 digits
def id6():
    mp.mp.dps = 50
    rows = []
    for c1s in ("28.01", "30"):
        cm = mp.mpf(Fr(c1s).numerator) / Fr(c1s).denominator
        ph = lambda p: (1 - p) ** 3 * (cm * p + (2100 - 51 * cm) / 8 * p**2 + 63 * (cm - 60) / 8 * p**3)
        for al in (mp.mpf("0.05"), mp.mpf("0.4"), mp.mpf("0.9"), mp.mpf("1.3")):
            U = al / mp.sin(al)
            for kp in (1, 4):
                def r(v):
                    pv = mp.sin(al * v) / mp.sin(al)
                    W = mp.sqrt(al * v / mp.tan(al * v)) if v != 0 else mp.mpf(1)
                    return ph(pv) / mp.cos(al * v) ** (2 * kp) * U * W - U**3 * ph(v)
                # r is analytic at v = 0 (p odd, W even in v); symmetric differences at 0 are valid
                vals = {"r(0)": r(mp.mpf(0)), "r2(0)": mp.diff(r, mp.mpf(0), 2), "r(1)": r(mp.mpf(1)),
                        "r1(1)": mp.diff(r, mp.mpf(1), 1), "r2(1)": mp.diff(r, mp.mpf(1), 2),
                        "r1(0)": mp.diff(r, mp.mpf(0), 1)}
                rows.append({"c1": c1s, "alpha": float(al), "k": kp, **{k: float(v) for k, v in vals.items()}})
    tol = 1e-30
    ok = all(abs(rw["r(0)"]) < tol and abs(rw["r2(0)"]) < tol and abs(rw["r(1)"]) < tol and abs(rw["r1(1)"]) < tol
             and abs(rw["r2(1)"]) < tol for rw in rows)
    # control: r'(0) is NOT zero in general (so the check is not vacuous)
    control = min(abs(rw["r1(0)"]) for rw in rows) > 1e-3
    return {"rows": rows, "five_conditions_hold": ok, "control_r1_0_nonzero": control}


# ------------------------------------------------------------ identity 7 (MD kernel inequality and J1 bound)
def id7(tgt):
    mp.mp.dps = 30
    th = mp.mpf("1.2")
    margin = mp.mpf(1) / 12 - (1 - th**2 / 3 - th * mp.cot(th)) / (2 * th**2)
    sinc = lambda z: mp.sin(z) / z if z != 0 else mp.mpf(1)
    Fmin = mp.inf
    for i in range(1, 61):
        t = mp.mpf("1.2") * i / 60
        for k in range(0, 60):
            u = mp.mpf(k) / 60
            F = sinc(t * u) ** 2 * sinc(t) - (sinc(t * (1 + u) / 2) * sinc(t * (1 - u) / 2)) ** 3
            Fmin = min(Fmin, F / (t**2 * (1 - u**2)))
    pk_ok = all(3 * (((1 + u) / 2) ** (2 * k) + ((1 - u) / 2) ** (2 * k)) - (2 * u ** (2 * k) + 1) >= -k * (1 - u * u) - 1e-15
                for k in range(1, 41) for u in [mp.mpf(i) / 200 for i in range(201)])
    g = lambda z: mp.sqrt(z) * mp.besselj(1, z)
    zstar = mp.findroot(lambda z: mp.diff(g, z), 2.0)
    sup_true = g(zstar)
    grid_max = max(abs(g(mp.mpf(i) / 100)) for i in range(1, 1001))
    nich = [mp.mpf(z) * (mp.besselj(1, z) ** 2 + mp.bessely(1, z) ** 2) for z in range(10, 1001, 5)]
    nich_dec = all(a > b for a, b in zip(nich, nich[1:]))
    m10 = mp.sqrt(nich[0])
    t = tgt["mehler_dirichlet_and_j1_bounds"]
    return {"md_margin_th_1p2": float(margin), "target_md_margin": t["md_monotone_analytic_margin_up_to_theta_1p2"],
            "md_margin_matches": abs(float(margin) - float(t["md_monotone_analytic_margin_up_to_theta_1p2"])) < 1e-10,
            "F_over_t2_1mu2_grid_min": float(Fmin), "F_nonneg_on_grid": Fmin > 0, "Pk_lower_bound_k_le_40": pk_ok,
            "sqrtz_J1_true_sup": float(sup_true), "argmax_z": float(zstar), "grid_max_0_10": float(grid_max),
            "nicholson_zM1sq_decreasing_10_1000": nich_dec, "M1_10_bound": float(m10),
            "target_max_0_10_upper": t["bessel_j1_max_on_0_10_upper"], "target_at_10": t["bessel_j1_nicholson_at_10_upper"],
            "bound_83_over_100_holds": sup_true < mp.mpf(83) / 100 and m10 < mp.mpf(83) / 100,
            "target_upper_is_upper": float(t["bessel_j1_max_on_0_10_upper"]) >= float(sup_true)}


def main():
    tgt = target_t1()
    res = {"target_commit": COMMIT, "label": "Q1: independent T1 identity audit"}
    res["id1_id2"] = id1_id2(tgt)
    print("id1/2 done", flush=True)
    res["id3"] = id3()
    res["id4_id5"] = id4_id5()
    print("id4/5 done", flush=True)
    res["id6"] = id6()
    res["id7"] = id7(tgt)
    pr = res["id1_id2"]["per_rung"].values()
    res["summary"] = {
        "id1_pass": all(r["closed_form_eq_direct_j_le_300"] and r["sign_ok"] and r["strict_decay_j_le_300"] for r in pr)
                    and res["id1_id2"]["universal_strict_decay_poly_positive"] and not res["id1_id2"]["mutation_c1_90_all_negative"],
        "id2_pass": all(r["match_target"] and r["grid_min_A1_minus_bound"] >= 0 and r["grid_min_A2_minus_reg2_bound"] >= 0
                        and r["grid_min_A2_minus_K6_bound"] >= 0 for r in pr),
        "id3_pass": all(res["id3"].values()),
        "id4_pass": not res["id4_id5"]["id4_failures"] and res["id4_id5"]["id4_sum_one_symbolic"]
                    and res["id4_id5"]["mutation_swapped_coeffs_breaks"],
        "id5_pass": not (res["id4_id5"]["id5a_failures"] or res["id4_id5"]["id5b_failures"] or res["id4_id5"]["id5c_failures"]),
        "id6_pass": res["id6"]["five_conditions_hold"] and res["id6"]["control_r1_0_nonzero"],
        "id7_pass": res["id7"]["md_margin_matches"] and res["id7"]["F_nonneg_on_grid"] and res["id7"]["Pk_lower_bound_k_le_40"]
                    and res["id7"]["nicholson_zM1sq_decreasing_10_1000"] and res["id7"]["bound_83_over_100_holds"]
                    and res["id7"]["target_upper_is_upper"],
    }
    Path("q1_t1_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res["summary"]))
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk.startswith("grid") or kk == "match_target"}
                      for k, v in res["id1_id2"]["per_rung"].items()}))
    print(json.dumps({k: v for k, v in res["id7"].items()}))


if __name__ == "__main__":
    main()
