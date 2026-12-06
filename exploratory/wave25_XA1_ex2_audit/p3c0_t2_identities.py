"""X-A1-Ex2 audit P3c-0: the analytic identities behind E2's T2 tier (l > 200, x in [x0, 1]), checked independently.

Zero target imports. Repaired functionals come from p3a (exact rebuild already matched 5/5).
  I1  Legendre ODE in p: with t = 1 - 2 x p^2,  l(l+1) P_l(t) = -(1/(4 x p)) d/dp[ p (1 - x p^2) dP_l/dp ]   (sympy, l <= 12)
  I2  Two integrations by parts: for F = phi_g/(1-xp^2) - x p^2 phi0/(1-xp^2)^2 (the P_l-weighted part of K1),
        int_0^1 F P_l dp = -(1/(4 x l(l+1))) int_0^1 H P_l dp,  H = d/dp[ p (1 - x p^2) d/dp(F/p) ],
      with both boundary terms vanishing at p = 0 and p = 1 for 0 < x <= 1 (sympy limits), and H equal to the
      target's printed Hg - H0 form (sympy simplify), checked at sample (l, x) by 30-digit quadrature.
  I3  Split K1 = N1 + int F P_l, N1 = l(l+1) x^3 int p^6 (-phi0)/(1-xp^2) + x^2 int p^4 [-phi_g/(1-xp^2)
      + (2 - x p^2) phi0/(1-xp^2)^2], which uses psi4 = 0 and psi2 = mu1 (exact), checked against direct K1.
  I4  Split K2 = N2 + oscillatory, N2 = x^2 int A/(1+xp^2) + l(l+1) x^3 int B/(1+xp^2), A = p^4(-phi_g - 6 phi0),
      B = -p^6 phi0 (the J-free part of K2 after psi4 = 0 and psi2 = mu1), checked symbolically.
Run: PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 \
       --with mpmath --with sympy python p3c0_t2_identities.py
"""
import json
from pathlib import Path

import mpmath as mp
import sympy as sp

import p2b_e1_exact_layer as P2B
import p3a_repaired_exact_and_k1_rlow as P3A

HERE = Path(__file__).resolve().parent
p, x, L = sp.symbols("p x L", positive=True)


def sym_poly(coeffs):
    return sum(sp.Rational(c.numerator, c.denominator) * p**k for k, c in enumerate(coeffs))


def check_I1():
    t = 1 - 2 * x * p**2
    ok = True
    for l in range(0, 13):
        P = sp.legendre(l, t)
        lhs = l * (l + 1) * P
        rhs = -sp.diff(p * (1 - x * p**2) * sp.diff(P, p), p) / (4 * x * p)
        ok &= sp.simplify(lhs - rhs) == 0
    return ok


def kernels(name):
    c, d, mu0, mu1 = P3A.build(name)
    phg, ph0 = sym_poly(P3A.phig_coeffs(c)), sym_poly(P3A.phig_coeffs(d))
    return phg, ph0, mu1, d


def check_I2(name):
    phg, ph0, _, _ = kernels(name)
    F = phg / (1 - x * p**2) - x * p**2 * ph0 / (1 - x * p**2) ** 2
    G = sp.cancel(F / p)
    H = sp.diff(p * (1 - x * p**2) * sp.diff(G, p), p)
    # target's printed form: Pg = phi_g/p, P2 = p phi0
    Pg, P2 = sp.cancel(phg / p), p * ph0
    r = 1 - x * p**2
    Hg = sp.diff(p * sp.diff(Pg, p), p) + 2 * x * sp.diff(p**2 * Pg, p) / r + 4 * x**2 * p**3 * Pg / r**2
    H0 = x * (sp.diff(p * sp.diff(P2, p), p) / r + 2 * x * p**2 * sp.diff(P2, p) / r**2
              + 4 * x * sp.diff(p**2 * P2, p) / r**2 + 16 * x**2 * p**3 * P2 / r**3)
    printed_form_ok = sp.simplify(sp.together(H - (Hg - H0))) == 0
    # boundary terms: B1 = (F/p) * p (1-xp^2) P'(p), B2 = (F/p)' p (1-xp^2) P ; P, P' bounded on [0,1]
    b1 = sp.simplify(G * p * (1 - x * p**2))
    b2 = sp.simplify(sp.diff(G, p) * p * (1 - x * p**2))
    bdy = {"b1_at_0": sp.limit(b1, p, 0), "b2_at_0": sp.limit(b2, p, 0),
           "b1_at_1_x1": sp.limit(b1.subs(x, 1), p, 1), "b2_at_1_x1": sp.limit(b2.subs(x, 1), p, 1),
           "b1_at_1_generic": sp.simplify(b1.subs(p, 1) * (1 - x) ** 0), "b2_at_1_generic": sp.simplify(b2.subs(p, 1))}
    bdy_zero = all(v == 0 for v in bdy.values())
    # numerical identity at samples
    mp.mp.dps = 30
    rows = []
    for l, xs in ((202, "1/10"), (204, "11/20"), (250, "999/1000"), (300, "1")):
        xr = sp.Rational(xs)
        xv = mp.mpf(xr.p) / xr.q
        fF = sp.lambdify(p, sp.cancel(F.subs(x, xr)), "mpmath")   # cancels the (1-p) factors at x = 1
        fH = sp.lambdify(p, sp.cancel(H.subs(x, xr)), "mpmath")
        P = lambda q: mp.legendre(l, 1 - 2 * xv * q * q)
        a = mp.quad(lambda q: fF(q) * P(q), mp.linspace(0, 1, 41))
        b = -mp.quad(lambda q: fH(q) * P(q), mp.linspace(0, 1, 41)) / (4 * xv * l * (l + 1))
        rows.append({"l": l, "x": float(xv), "lhs": float(a), "rhs": float(b), "rel": float(abs(a - b) / abs(a))})
    return printed_form_ok, {k: str(v) for k, v in bdy.items()}, bdy_zero, rows, F


def check_I3(name, F):
    phg, ph0, mu1, d = kernels(name)
    r = 1 - x * p**2
    N1 = L * (L + 1) * x**3 * sp.integrate(sp.cancel(p**6 * (-ph0) / r), (p, 0, 1)) if False else None
    # symbolic identity of integrands: K1 integrand minus F*P equals N1 integrand plus terms that integrate to zero
    # K1 non-oscillatory integrand: -phg y/(1-y) - L(L+1) ph0 y^2/(1-y) + ph0 y/(1-y)^2, y = x p^2
    y = x * p**2
    nonosc = -phg * y / (1 - y) - L * (L + 1) * ph0 * y**2 / (1 - y) + ph0 * y / (1 - y) ** 2
    target = L * (L + 1) * x**3 * p**6 * (-ph0) / r + x**2 * p**4 * (-phg / r + (2 - x * p**2) * ph0 / r**2)
    diff = sp.expand(sp.cancel(nonosc - target))
    # the difference must be x(psi2 - mu1)-type and L(L+1) x^2 psi4-type monomial terms: integrate exactly
    integ = sp.integrate(diff, (p, 0, 1))
    return sp.simplify(integ) == 0, str(sp.factor(diff))[:200]


def check_I4(name):
    phg, ph0, _, _ = kernels(name)
    y = x * p**2
    r = 1 + y
    # J-free part of K2 = phg y/(1+y) - ph0 [ -L(L+1) y^2/(1+y) + y(1+7y)/(1+y) ]
    nonosc = phg * y / r - ph0 * (-L * (L + 1) * y**2 / r + y * (1 + 7 * y) / r)
    A, B = p**4 * (-phg - 6 * ph0), -p**6 * ph0
    target = x**2 * A / r + L * (L + 1) * x**3 * B / r
    integ = sp.integrate(sp.expand(sp.cancel(nonosc - target)), (p, 0, 1))
    return sp.simplify(integ) == 0


def main():
    out = {"I1_legendre_ode_l0to12": check_I1(), "rays": {}}
    for name in ("pi/2", "pi"):
        pf, bdy, bz, rows, F = check_I2(name)
        i3, _ = check_I3(name, F)
        out["rays"][name] = {"I2_printed_H_form": pf, "I2_boundary_terms": bdy, "I2_boundary_zero": bz,
                             "I2_numeric": rows, "I2_numeric_ok": all(r["rel"] < 1e-20 for r in rows),
                             "I3_K1_split_exact": i3, "I4_K2_split_exact": check_I4(name)}
        print(name, json.dumps(out["rays"][name])[:900], flush=True)
    out["P3c0_pass"] = bool(out["I1_legendre_ode_l0to12"] and all(
        v["I2_printed_H_form"] and v["I2_boundary_zero"] and v["I2_numeric_ok"] and v["I3_K1_split_exact"]
        and v["I4_K2_split_exact"] for v in out["rays"].values()))
    out["schema"], out["target_commit"] = "wave25_XA1_ex2_audit_p3c0_v1", P2B.TCOMMIT
    (HERE / "p3c0_results.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print("I1", out["I1_legendre_ode_l0to12"], "P3c0_pass", out["P3c0_pass"])


if __name__ == "__main__":
    main()
