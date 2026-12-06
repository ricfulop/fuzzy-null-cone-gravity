"""G0 exact-algebra checks for HMRV (arXiv:2203.08164v2) Example 1 functional.

Units M = 1. phi(p) = (1-p)^3 (c1 p + (2100-51 c1)/8 p^2 + 63 (c1-60)/8 p^3).
Writes g0_results.json (RFC-8259 strict).
"""
import json
import sympy as sp

p, c1, mir, b = sp.symbols("p c1 m_IR b", positive=True)
phi = (1 - p) ** 3 * (c1 * p + sp.Rational(2100) / 8 * p**2 - sp.Rational(51, 8) * c1 * p**2
                      + sp.Rational(63, 8) * (c1 - 60) * p**3)


def g0a():
    return sp.simplify(sp.integrate(phi, (p, 0, 1)))


def g0b():
    return sp.simplify(sp.integrate(phi * p**2, (p, 0, 1)))


def g0c():
    # Lambda1[-1/(MP^2 u)] with u = -p^2  ->  (1/MP^2) int_{m_IR}^1 phi / p^2 dp
    val = sp.integrate(sp.expand(phi / p**2), (p, mir, 1))
    series = sp.series(val, mir, 0, 1).removeO()
    expected = c1 * sp.log(1 / mir) + 42 - sp.Rational(91, 30) * c1
    return sp.simplify(sp.expand_log(series - expected, force=True))


def g0d():
    # Large-l fixed-b limit: P_l(1 - 2p^2/m^2) -> J0(b p), b = 2l/m (M=1).
    # Leading large-b term of int_0^1 phi(p) J0(b p) dp comes from the endpoint p=0
    # (the p=1 endpoint is suppressed by the (1-p)^3 zero).  Using the Mellin
    # asymptotics int_0^inf p^n J0(bp) dp = 2^n Gamma((n+1)/2)/Gamma((1-n)/2) / b^(n+1),
    # the odd powers p^1, p^3 survive (even powers give 1/Gamma(nonpositive half-int)?).
    poly = sp.Poly(sp.expand(phi), p)
    total = 0
    for (n,), coef in poly.terms():
        mell = 2**n * sp.gamma(sp.Rational(n + 1, 2)) / sp.gamma(sp.Rational(1 - n, 2))
        total += coef * mell / b ** (n + 1)
    lead = sp.limit(total * b**3, b, sp.oo)
    sub = sp.limit((total - lead / b**3) * b**5, b, sp.oo)
    return sp.simplify(lead), sp.simplify(sub), sp.simplify(total)


G0D_NOTE = 'p=0 endpoint (Mellin) expansion; p=1 endpoint oscillatory terms are O(b^-9/2) per HMRV (3.49) and are not part of G0d'


if __name__ == "__main__":
    a = g0a()
    bb = g0b()
    c = g0c()
    lead, sub, tot = g0d()
    out = {
        "G0a_int_phi": str(a),
        "G0a_pass": bool(sp.simplify(a - 1) == 0),
        "G0b_int_phi_p2": str(bb),
        "G0b_pass": bool(bb == 0),
        "G0c_residual_vs_eq_3_44": str(c),
        "G0c_pass": bool(c == 0),
        "G0d_J0_transform_b_minus3_coeff": str(lead),
        "G0d_pass": bool(sp.simplify(lead - sp.Rational(75, 8) * (c1 - 28)) == 0),
        "G0d_J0_transform_b_minus5_coeff": str(sub),
        "G0d_J0_transform_full": str(tot),
    }
    with open("g0_results.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(json.dumps(out, indent=2))
