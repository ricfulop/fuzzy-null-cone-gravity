"""Cross-family audit of @vertex 0a69325c, regions T1 and T2 (probes P1-P5 of design_gate.json).

Zero imports from the target.  Target constants (K_eff, C_inv2, C_inv32, T1 lower bounds) are read from the
target's results JSON, extracted with `git show` at the pinned commit and checked against the gate's sha256.
Writes audit_t1t2_results.json.
"""
import hashlib
import json
import subprocess
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import eval_jacobi, eval_legendre, roots_legendre

from pathlib import Path
GATE = json.loads(Path("design_gate.json").read_text())
COMMIT = GATE["target"]["commit"]
RES_PATH = "exploratory/wave25_XA1_rtail_unconditional/results/rtail_unconditional_results.json"
CONT_PATH = "exploratory/wave25_XA1_rtail_unconditional/results/continuum_28p0034_to_30.json"
RUNGS = ["28.0034", "28.01", "28.1", "29", "30"]


def git_show(path):
    return subprocess.run(["git", "show", f"{COMMIT}:{path}"], check=True, capture_output=True).stdout


def target_constants():
    raw = git_show(RES_PATH)
    assert hashlib.sha256(raw).hexdigest() == GATE["target"]["files_sha256"][RES_PATH], "target pin mismatch"
    res = json.loads(raw)["ladder_rungs"]
    cont = json.loads(git_show(CONT_PATH))["endpoint_28p0034_details"]
    out = {}
    for r in RUNGS:
        d = cont if r == "28.0034" else res[r]
        out[r] = {"T1": d["T1"], "T2": d["T2"]}
    return out


def phi_coeffs(c1):
    a = [Fr(0), c1, (Fr(2100) - 51 * c1) / 8, Fr(63) * (c1 - 60) / 8]
    cube = [Fr(1), Fr(-3), Fr(3), Fr(-1)]
    out = [Fr(0)] * 7
    for i, u in enumerate(cube):
        for j, v in enumerate(a):
            out[i + j] += u * v
    return out


# ---------------------------------------------------------------- P1
def p1_t1(c1s, tc):
    c1 = Fr(c1s)
    ph = phi_coeffs(c1)
    p = sp.symbols("p")
    expr = sum(sp.Rational(c.numerator, c.denominator) * p**k for k, c in enumerate(ph))
    roots = sorted(float(r) for r in sp.Poly(expr, p).real_roots() if 0 < float(r) < 1)
    edges = [0.0] + roots + [1.0]
    mp.mp.dps = 40
    f = sp.lambdify(p, expr * p**2, "mpmath")
    integ = sum(abs(mp.quad(f, [mp.mpf(a), mp.mpf(b)])) for a, b in zip(edges[:-1], edges[1:]))
    I = float(integ)
    x = 1e-6
    lb1 = 1 - (200 * 201 + 1 / (1 - x)) * x * I
    lb2 = 1 - 198 * 203 * x * I
    t = tc[c1s]["T1"]
    return {"c1": c1s, "phi_sign_changes_in_(0,1)": roots, "int_abs_phi_p2": I,
            "target_int_abs_phi_p2_ub": t["int_abs_phi_p2_ub"],
            "target_ub_is_upper": t["int_abs_phi_p2_ub"] >= I,
            "target_ub_rel_slack": (t["int_abs_phi_p2_ub"] - I) / I,
            "lb_ig1": lb1, "lb_ig2": lb2, "target_lb_ig1": t["ig1_certified_lb"], "target_lb_ig2": t["ig2_certified_lb"],
            "target_lbs_conservative": t["ig1_certified_lb"] <= lb1 + 1e-12 and t["ig2_certified_lb"] <= lb2 + 1e-12,
            "markov_max_abs_dP_200_at_1": int(sp.diff(sp.legendre(200, p), p).subs(p, 1)) == 200 * 201 // 2}


# ---------------------------------------------------------------- P2
def p2_lowering(nmax=12):
    p, x = sp.symbols("p x")
    z = 1 - 2 * x * p**2
    bad = []
    for n in range(nmax + 1):
        for k in range(1, 5):
            lhs = sp.diff(p ** (2 * k) * sp.jacobi(n, k, 4 - k, z), p)
            rhs = 2 * (n + k) * p ** (2 * k - 1) * sp.jacobi(n, k - 1, 5 - k, z)
            if sp.expand(lhs - rhs) != 0:
                bad.append([n, k])
    return {"n_range": [0, nmax], "k_range": [1, 4], "n_checked": 4 * (nmax + 1), "failures": bad}


# ---------------------------------------------------------------- P3
def jacobi_y_coeffs(n, a, b):
    """Exact coefficients c_k with P_n^(a,b)(1-2y) = sum_k c_k y^k  (= (a+1)_n/n! 2F1(-n, n+a+b+1; a+1; y))."""
    lead = Fr(1)
    for i in range(n):
        lead = lead * (a + 1 + i) / (i + 1)
    out, term = [], lead
    for k in range(n + 1):
        out.append(term)
        term = term * (-(n - k)) * (n + a + b + 1 + k) / ((a + 1 + k) * (k + 1))
    return out


def int_poly_times_jacobi(poly, jc, x):
    """Exact int_0^1 poly(p) * P(1 - 2 x p^2) dp with P given by y-coefficients jc."""
    tot = Fr(0)
    xk = Fr(1)
    for k, ck in enumerate(jc):
        s = sum(c / (m + 2 * k + 1) for m, c in enumerate(poly) if c)
        tot += ck * xk * s
        xk *= x
    return tot


def p3_closed_form():
    rows = []
    for c1s in ("28.01", "28.0034"):
        c1 = Fr(c1s)
        ph = phi_coeffs(c1)
        a6 = Fr(15, 8) * (63 * c1 - 3780)
        a4 = -Fr(15, 8) * (210 * c1 - 10584)
        a2 = Fr(1125, 8) * (c1 - 28)
        h4 = [Fr(0), Fr(0), a2, Fr(0), a4, Fr(0), a6]
        for l in list(range(2, 15)) + [201, 202, 500, 1001]:
            n = l - 2
            j04 = jacobi_y_coeffs(n, 0, 4)
            j40 = jacobi_y_coeffs(n, 4, 0)
            for x in (Fr(1, 10), Fr(3, 40), Fr(1, 2), Fr(1)):
                direct = int_poly_times_jacobi(ph, j04, x)
                p40_bdy = sum(c * (x ** k) for k, c in enumerate(j40))
                cf = (15 * (c1 - 84) * p40_bdy + int_poly_times_jacobi(h4, j40, x)) / (16 * (l - 1) * l * (l + 1) * (l + 2))
                rows.append({"c1": c1s, "l": l, "x": str(x), "exact_equal": direct == cf, "value": float(direct)})
    # cross-check the exact Jacobi coefficients against sympy for small n
    z = sp.symbols("z")
    yv = sp.Rational(3, 7)
    coeff_ok = all(sp.jacobi(n, a, b, 1 - 2 * yv) == sum(sp.Rational(c.numerator, c.denominator) * yv**k
                   for k, c in enumerate(jacobi_y_coeffs(n, a, b))) for n in range(0, 10) for a, b in ((0, 4), (4, 0)))
    return {"rows": rows, "n_rows": len(rows), "all_exact_equal": all(r["exact_equal"] for r in rows),
            "jacobi_coeffs_match_sympy": bool(coeff_ok)}


# ---------------------------------------------------------------- P4
def p4_wigner():
    from sympy.physics.quantum.spin import Rotation
    th = sp.symbols("theta", real=True)
    rows = []
    for l in range(2, 9):
        d = Rotation.d(l, 2, -2, th).doit()
        cand = sp.sin(th / 2) ** 4 * sp.jacobi(l - 2, 4, 0, sp.cos(th))
        vals = [abs(complex(d.subs(th, t)) ) - abs(float(cand.subs(th, t))) for t in (0.3, 1.1, 2.0, 2.9)]
        rows.append({"l": l, "max_abs_mismatch": max(abs(v) for v in vals)})
    zz = sp.symbols("z")
    szego = all(sp.jacobi(n, 4, 0, 1) == comb(n + 4, 4) for n in range(0, 30))
    grid = np.linspace(-1, 1, 4001)
    szego_max = all(np.max(np.abs(eval_jacobi(n, 4, 0, grid))) <= comb(n + 4, 4) * (1 + 1e-12) for n in (5, 50, 199, 500))
    return {"wigner_rows": rows, "wigner_ok": all(r["max_abs_mismatch"] < 1e-10 for r in rows),
            "szego_value_at_1": szego, "szego_max_on_grid": bool(szego_max)}


# ---------------------------------------------------------------- P5
def p5_falsify(tc, ells=(201, 202, 203, 204, 205, 206, 300, 500, 1000, 2000), nx=200):
    out = {}
    for c1s in RUNGS:
        c1 = float(c1s)
        K = tc[c1s]["T2"]["ig1_K_ibp_ub"]
        C2, C32 = tc[c1s]["T2"]["ig2_C_inv2_ub"], tc[c1s]["T2"]["ig2_C_inv32_ub"]
        worst1, worst2 = 0.0, 0.0
        arg1, arg2 = None, None
        for l in ells:
            t, w = roots_legendre(l + 80)
            p, w = (t + 1) / 2, w / 2
            ph = (1 - p) ** 3 * (c1 * p + (2100 - 51 * c1) / 8 * p**2 + 63 * (c1 - 60) / 8 * p**3) * w
            nu = l + 0.5
            if l % 2 == 0:
                for x in np.linspace(1 / 8, 1, nx):
                    y = p * p * x
                    v = abs(np.dot(ph, eval_legendre(l, 1 - 2 * y) / (1 - y)))  # GL nodes avoid p = 1
                    bound = K / (nu**2.5 * x**1.25)
                    if v / bound > worst1:
                        worst1, arg1 = v / bound, [l, float(x)]
            for x in np.linspace(3 / 40, 1, nx):
                y = p * p * x
                v = abs(np.dot(ph, eval_jacobi(l - 2, 0, 4, 1 - 2 * y)))
                bound = C2 / x**2 + C32 / x**1.5
                if v / bound > worst2:
                    worst2, arg2 = v / bound, [l, float(x)]
        out[c1s] = {"ig1_max_ratio_to_bound": worst1, "ig1_at": arg1, "ig2_max_ratio_to_bound": worst2, "ig2_at": arg2}
    return out


def main():
    tc = target_constants()
    res = {"target_commit": COMMIT, "label": "audit probes P1-P5 (P6 separate)"}
    import time
    t0 = time.time()
    res["P1"] = [p1_t1(r, tc) for r in RUNGS]
    print("P1 done", round(time.time() - t0), flush=True)
    res["P2"] = p2_lowering()
    print("P2 done", round(time.time() - t0), res["P2"]["failures"], flush=True)
    res["P3"] = p3_closed_form()
    print("P3 done", round(time.time() - t0), res["P3"]["all_exact_equal"], flush=True)
    res["P4"] = p4_wigner()
    print("P4 done", round(time.time() - t0), res["P4"]["wigner_ok"], flush=True)
    res["P5"] = p5_falsify(tc)
    res["summary"] = {
        "P1_pass": all(r["target_ub_is_upper"] and r["target_lbs_conservative"] and r["markov_max_abs_dP_200_at_1"]
                       for r in res["P1"]),
        "P2_pass": not res["P2"]["failures"],
        "P3_pass": res["P3"]["all_exact_equal"] and res["P3"]["jacobi_coeffs_match_sympy"],
        "P4_pass": res["P4"]["wigner_ok"] and res["P4"]["szego_value_at_1"] and res["P4"]["szego_max_on_grid"],
        "P5_pass": all(v["ig1_max_ratio_to_bound"] <= 1 and v["ig2_max_ratio_to_bound"] <= 1 for v in res["P5"].values()),
    }
    with open("audit_t1t2_results.json", "w") as fh:
        json.dump(res, fh, indent=2, allow_nan=False)
    print(json.dumps(res["summary"]))
    print(json.dumps(res["P5"], indent=1))
    print("P3", res["P3"]["n_rows"], res["P3"]["all_exact_equal"], res["P3"]["jacobi_coeffs_match_sympy"])


if __name__ == "__main__":
    main()
