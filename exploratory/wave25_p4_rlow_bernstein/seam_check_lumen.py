"""Seam check of this window's kernels against the tail kernels of lumen's all-spin claim (7a67b56, #1488/#1562).

For spins just beyond the window (Q1 at l = 202; Q2 at l = 201) and a stress spin (l = 500), compare:
  - P4's exact Q1 polynomial (p4_core.Q1_coeffs) with the direct integral  integral phi(p) Pi_l(p^2 x) dp, and
  - P4's Q2 lower polynomial Q2cert (K = 200) and upper bound U (p4_core.Q2_bounds) with the direct integral
    integral phi(p) [F_l(p^2 x) + s/(1+s)] dp, s = p^2 x, F_l = 2F1(2-l, l+3; 1; s).
The direct integrals use mpmath hyp2f1 and quadrature at 40 digits, independent of p4_core. phi is the same
closed form for both sides. Read-only; prints one line per check. Usage: python3 -B seam_check_lumen.py
"""
import pathlib
import sys
import time
from fractions import Fraction as F

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p4_core as core  # noqa: E402

mp.mp.dps = 40


def phi(p, c1):
    A = (2100 - 51 * c1) / 8
    B = 63 * (c1 - 60) / 8
    return (1 - p) ** 3 * p * (c1 + p * A + p ** 2 * B)


def pi_true(l, s):
    return (mp.hyp2f1(-l, l + 1, 1, s) - s) / (1 - s)


def q1_direct(l, c1, x):
    return mp.quad(lambda p: phi(p, c1) * pi_true(l, p * p * x), [0, 1])


def q2_direct(l, c1, x):
    def integrand(p):
        s = p * p * x
        return phi(p, c1) * (mp.hyp2f1(2 - l, l + 3, 1, s) + s / (1 + s))

    return mp.quad(integrand, [0, 1])


def evaluate(coeffs, x):
    """Horner evaluation of a list of exact Fractions at an exact Fraction x, returned as an mpf."""
    acc = F(0)
    for a in reversed(coeffs):
        acc = acc * x + a
    return mp.mpf(acc.numerator) / acc.denominator


def main():
    c1s = {"28.01": F(2801, 100), "30": F(30)}
    xs = {"1/4": F(1, 4), "1/2": F(1, 2)}
    all_ok = True
    t0 = time.time()
    for c1_name, c1 in c1s.items():
        for x_name, x in xs.items():
            # Q1 at l = 202 (even), direct integral vs P4 polynomial.
            l = 202
            p4_q1 = evaluate(core.Q1_coeffs(l, c1), x)
            direct = q1_direct(l, mp.mpf(c1.numerator) / c1.denominator, mp.mpf(x.numerator) / x.denominator)
            diff = abs(p4_q1 - direct)
            ok = diff < mp.mpf("1e-25")
            all_ok = all_ok and ok
            print(f"Q1 l={l} c1={c1_name} x={x_name}: |P4 - direct| = {mp.nstr(diff, 3)} ok={ok}")
            # Q2 at l = 201, lower <= direct <= upper.
            l = 201
            lower, upper, _ = core.Q2_bounds(l, c1)
            lo = evaluate(lower, x)
            hi = evaluate(upper, x)
            direct = q2_direct(l, mp.mpf(c1.numerator) / c1.denominator, mp.mpf(x.numerator) / x.denominator)
            ok = lo <= direct + mp.mpf("1e-25") and direct <= hi + mp.mpf("1e-25")
            all_ok = all_ok and ok
            print(f"Q2 l={l} c1={c1_name} x={x_name}: lower={mp.nstr(lo, 12)} direct={mp.nstr(direct, 12)} "
                  f"upper={mp.nstr(hi, 12)} ok={ok}")
    # Stress spin l = 500 at c1 = 28.01. The code's upper padding sits at index D+1 = 499 rather than K+1 = 201.
    # These checks do not test that index: at x = 1 both placements give psi, and at x = 1/2 and 9/10 the padding
    # is far below the margin. They pass because the remainder R is negative or below resolution there, so they
    # would also pass with no padding term at all (D29).
    c1 = c1s["28.01"]
    l = 500
    for x_name, x_val in (("1/2", F(1, 2)), ("9/10", F(9, 10)), ("1", F(1))):
        lower, upper, _ = core.Q2_bounds(l, c1)
        lo = evaluate(lower, x_val)
        hi = evaluate(upper, x_val)
        direct = q2_direct(l, mp.mpf(c1.numerator) / c1.denominator, mp.mpf(x_val.numerator) / x_val.denominator)
        ok = lo <= direct + mp.mpf("1e-25") and direct <= hi + mp.mpf("1e-25")
        all_ok = all_ok and ok
        print(f"Q2 l={l} (stress) c1=28.01 x={x_name}: lower={mp.nstr(lo, 12)} direct={mp.nstr(direct, 12)} "
              f"upper={mp.nstr(hi, 12)} direct-upper={mp.nstr(direct - hi, 5)} "
              f"direct-lower={mp.nstr(direct - lo, 5)} ok={ok}")
    print(f"all checks ok: {all_ok}; wall time {time.time() - t0:.1f} s")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
