"""Exact lemma: mu_j = int_0^1 phi(p) p^(2j) dp < 0 for every integer j >= 2 (ladder c1 values).

mu_j = sum_n a_n/(n+2j+1) = N(j)/D(j), D(j) = prod_{n=1..6}(n+2j+1) > 0.  N is a polynomial in j with exact
rational coefficients; we certify N(j) < 0 for all real j >= 2 by Descartes on N(2+t), t >= 0 (all coefficients < 0).
Consequence: A(x) := -int phi y/(1-y) dp = -sum_{j>=2} mu_j x^j >= |mu_2| x^2 > 0 on (0,1], where y = p^2 x.
Writes tail_lemma_a.json.
"""
import json
from fractions import Fraction as Fr

import sympy as sp

import g1_exact_ig1 as g

J, T = sp.symbols("j t")


def lemma(c1s):
    ph = g.phi_coeffs(Fr(c1s))
    expr = sum(sp.Rational(a.numerator, a.denominator) / (n + 2 * J + 1) for n, a in enumerate(ph) if a != 0)
    num, den = sp.fraction(sp.together(expr))
    den_poly = sp.Poly(sp.expand(den.subs(J, 2 + T)), T)
    num_poly = sp.Poly(sp.expand(num.subs(J, 2 + T)), T)
    den_pos = all(c > 0 for c in den_poly.all_coeffs())
    num_neg = all(c < 0 for c in num_poly.all_coeffs() if c != 0)
    # sign flip if den all negative
    if all(c < 0 for c in den_poly.all_coeffs()):
        den_pos, num_neg = True, all(c > 0 for c in num_poly.all_coeffs() if c != 0)
    mu2 = g.moments(Fr(c1s), 2)[2]
    return {"c1": c1s, "denominator_positive_for_j_ge_2": den_pos, "numerator_negative_for_j_ge_2": num_neg,
            "lemma_holds": den_pos and num_neg, "mu2": str(mu2), "mu2_float": float(mu2)}


if __name__ == "__main__":
    out = [lemma(s) for s in ["28.0033", "28.01", "28.1", "29", "30"]]
    for r in out:
        print(r)
    with open("tail_lemma_a.json", "w") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
