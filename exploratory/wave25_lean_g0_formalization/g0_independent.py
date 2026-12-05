"""Independent exact-rational re-derivation of the G0 identities (Lean-G0 lane).

Functional (M = 1), HMRV arXiv:2203.08164v2 Example 1:
    phi(p) = (1 - p)^3 * (c1 p + (2100 - 51 c1)/8 p^2 + 63 (c1 - 60)/8 p^3).

Written from scratch with fractions.Fraction. No sympy and no builder code is
imported or executed. Every number is affine in c1, stored as the pair (a, b)
meaning a + b*c1.

Outputs (RFC-8259 strict, allow_nan=False):
    g0_identities.json   exact values, expected values, PASS/FAIL per in-scope item
    g0d_numeric_check.json   NUMERICAL observation only (not a gate)
"""
import json
import math
import pathlib
from fractions import Fraction as F

HERE = pathlib.Path(__file__).resolve().parent

ZERO = (F(0), F(0))

# Bracket B(p) = sum_k B_k p^k, each B_k affine in c1 (a, b) meaning a + b*c1.
BRACKET_DEFAULT = {
    0: ZERO,
    1: (F(0), F(1)),                 # c1 p
    2: (F(2100, 8), F(-51, 8)),      # (2100 - 51 c1)/8 p^2
    3: (F(-3780, 8), F(63, 8)),      # 63 (c1 - 60)/8 p^3
}


def aff_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def aff_scale(q, x):
    return (q * x[0], q * x[1])


def expand_phi(bracket=None):
    """phi(p) = (1 - p)^3 B(p), coefficients phi[n] affine in c1."""
    if bracket is None:
        bracket = BRACKET_DEFAULT
    deg = max(bracket) + 3
    phi = {n: ZERO for n in range(deg + 1)}
    for j in range(4):
        binom_sign = math.comb(3, j) * (-1) ** j
        for k, bk in bracket.items():
            phi[k + j] = aff_add(phi[k + j], aff_scale(F(binom_sign), bk))
    return phi


def integral_0_1(phi, shift):
    """int_0^1 phi(p) p^shift dp = sum_n phi_n / (n + shift + 1)."""
    total = ZERO
    for n, x in phi.items():
        total = aff_add(total, aff_scale(F(1, n + shift + 1), x))
    return total


def inverse_square_pieces(phi):
    """Pieces of int_m^1 phi(p)/p^2 dp as m -> 0.

    Returns (has_inverse_square_term, log_coefficient, constant_part).
    The p^-1 term integrates to log(1/m) exactly. A p^(n-2) term with n >= 2
    integrates to (1 - m^(n-1))/(n-1), so its m^0 part is 1/(n-1).
    """
    has_inverse_square = phi.get(0, ZERO) != ZERO
    log_coefficient = phi.get(1, ZERO)
    constant = ZERO
    for n, x in phi.items():
        if n >= 2:
            constant = aff_add(constant, aff_scale(F(1, n - 1), x))
    return has_inverse_square, log_coefficient, constant


def mellin_constant(n):
    """M_n of the p=0 Mellin expansion: closed Gamma-ratio form written in rationals."""
    if n == 0:
        return F(1)
    if n % 2 == 1:
        return F(0)
    k = n // 2
    sign = -1 if k % 2 else 1
    return F(sign * (2 ** n) * math.factorial(n) ** 2, 16 ** k * math.factorial(k) ** 2)


def mellin_series(phi, max_n):
    """Coefficients of b^-(n+1) in the p=0 Mellin expansion, n = 0..max_n."""
    return {n: aff_scale(mellin_constant(n), phi.get(n, ZERO)) for n in range(max_n + 1)}


def fmt(x):
    """Exact rational as a string 'p/q' (Fraction normalised)."""
    return f"{x.numerator}/{x.denominator}"


def fmt_aff(x):
    return {"const": fmt(x[0]), "c1": fmt(x[1])}


def check(value, expected):
    return value == expected


def compute_identities(bracket=None):
    phi = expand_phi(bracket)
    has_inv_sq, log_coeff, const_part = inverse_square_pieces(phi)
    mel = mellin_series(phi, 6)
    results = {
        "phi_coefficients": {str(n): fmt_aff(phi.get(n, ZERO)) for n in range(8)},
        "G0a": fmt_aff(integral_0_1(phi, 0)),
        "G0b": fmt_aff(integral_0_1(phi, 2)),
        "G0c_no_inverse_square": fmt_aff(phi.get(0, ZERO)),
        "G0c_log": fmt_aff(log_coeff),
        "G0c_const": fmt_aff(const_part),
        "mellin_constants": {f"M{n}": fmt(mellin_constant(n)) for n in range(7)},
        "G0d_b1": fmt_aff(mel[0]),
        "G0d_b3": fmt_aff(mel[2]),
        "G0d_b5": fmt_aff(mel[4]),
        "G0d_b7": fmt_aff(mel[6]),
        "G0d_odd_orders_zero": all(mel[n] == ZERO for n in (1, 3, 5)),
        "has_inverse_square_term": has_inv_sq,
    }
    return results


EXPECTED = {
    "G0a": ((F(1), F(0))),
    "G0b": ((F(0), F(0))),
    "G0c_log": ((F(0), F(1))),
    "G0c_const": ((F(42), F(-91, 30))),
    "G0c_no_inverse_square": ZERO,
    "G0d_b1": ZERO,
    "G0d_b3": ((F(-525, 2), F(75, 8))),
    "G0d_b5": ((F(19845), F(-1575, 4))),
    "G0d_b7": ((F(-850500, 8), F(14175, 8))),
}
EXPECTED_MELLIN = {"M0": F(1), "M2": F(-1), "M4": F(9), "M6": F(-225)}


def evaluate(bracket=None):
    res = compute_identities(bracket)
    verdict = {}
    for key, exp in EXPECTED.items():
        got = (F(res[key]["const"]), F(res[key]["c1"]))
        verdict[key] = check(got, exp)
    for key, exp in EXPECTED_MELLIN.items():
        verdict["mellin_" + key] = check(F(res["mellin_constants"][key]), exp)
    verdict["G0d_odd_orders_zero"] = res["G0d_odd_orders_zero"] is True
    verdict["no_inverse_square_term"] = res["has_inverse_square_term"] is False
    return res, verdict


def numeric_mellin_cross_check():
    """mpmath: M_n = 2^n Gamma((n+1)/2) / Gamma((1-n)/2) against the rational formula."""
    import mpmath as mp

    mp.mp.dps = 40
    rows = {}
    for n in range(0, 7):
        numeric = 2 ** n * mp.gamma(mp.mpf(n + 1) / 2) * mp.rgamma(mp.mpf(1 - n) / 2)
        exact = mellin_constant(n)
        rel = abs(mp.mpf(exact.numerator) / exact.denominator - numeric)
        rows[f"M{n}"] = {"exact": fmt(exact), "numeric": mp.nstr(numeric, 20),
                         "abs_difference": mp.nstr(rel, 5)}
    return rows


def main():
    res, verdict = evaluate()
    mpm = numeric_mellin_cross_check()
    out = {
        "schema": "wave25_lean_g0_identities_v1",
        "units": "M = 1",
        "phi_convention": "phi(p) = (1-p)^3 (c1 p + (2100-51 c1)/8 p^2 + 63 (c1-60)/8 p^3)",
        "exact": res,
        "expected": {k: (fmt_aff(v) if isinstance(v, tuple) else fmt(v)) for k, v in EXPECTED.items()},
        "checks": verdict,
        "all_in_scope_pass": all(verdict.values()),
        "mpmath_mellin_cross_check": mpm,
    }
    (HERE / "g0_identities.json").write_text(
        json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(out["checks"], indent=2, sort_keys=True))
    print("all_in_scope_pass =", out["all_in_scope_pass"])
    return 0 if out["all_in_scope_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
