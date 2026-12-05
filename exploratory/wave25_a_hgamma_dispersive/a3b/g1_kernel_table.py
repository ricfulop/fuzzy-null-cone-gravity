"""A3b G1 (D38): partial-wave kernels for the six gamma h channel classes and the PSD statement.

For each Jacob-Wick class (lambda_in, lambda_out) the high-energy side of a fixed-t sum rule is
  Im F = sum_J n_J Im a^J_{lambda_out, lambda_in}(s) d^J_{lambda_out, lambda_in}(theta) / P_JW(s, t),  cos theta = 1 + 2t/s.
This script records, per class, the spinor prefactor P (all-outgoing helicities), |P_JW| as a function of (s, t), and
checks exactly (sympy, J <= JMAX) that d^J / [sin(theta/2)^|l-l'| cos(theta/2)^|l+l'|] is a polynomial in cos theta, so
each kernel d^J / P_JW is regular on the cuts (s >= M^2 > |t|). PSD by construction: Im a^J_{l l'} = sum_X a^J_{l X} conj(a^J_{l' X})
(generalized optical theorem), so for every complex vector c, sum_{l l'} conj(c_l) c_l' Im a^J_{l l'} >= 0; checked here on a
random Gram matrix as a harness control. Writes results/a3b_g1_kernel_table.json.
"""
from __future__ import annotations

import os
import sys
import random

import sympy as sp
from sympy.physics.quantum.spin import Rotation

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
JMAX = 10
th, s, t = sp.symbols("theta s t")
x = sp.symbols("x")  # cos theta

# class -> (lambda_in, lambda_out, all-outgoing helicities, prefactor P, |P_JW|)
CLASSES = {
    "elastic_-1": (-1, -1, "(-1,-2,+1,+2)", "<12>^4 [14]^2 [34]^2", s ** 3 * (s + t)),
    "elastic_3": (3, 3, "(-1,+2,+1,-2)", "<14>^4 [12]^2 [32]^2", s * (s + t) ** 3),
    "flip_-1_+1": (-1, 1, "(-1,-2,-1,-2)", "<13>^2 <24>^4", (-t) ** 3),
    "flip_-1_-3": (-1, -3, "(-1,-2,-1,+2)", "<12>^2 <23>^2 ([41]<13>[34])^2", s ** 2 * (s + t) ** 2 * (-t)),
    "flip_-1_3": (-1, 3, "(-1,-2,+1,-2)", "<24>^4 (<12>[23])^2", s * (s + t) * t ** 2),
    "flip_3_-3": (3, -3, "(-1,+2,-1,+2)", "<13>^2 [24]^4", (-t) ** 3),
}


def half_angle(l_in, l_out):
    a, b = abs(l_in - l_out), abs(l_in + l_out)
    return sp.sin(th / 2) ** a * sp.cos(th / 2) ** b, a, b


def is_poly_in_cos(J, l_in, l_out):
    """Exact: with theta = 2 phi, C = cos phi, S = sin phi, d^J reduces mod S^2 + C^2 - 1 to S^a C^b q(C^2) with q a
    polynomial, i.e. d^J / half-angle factor is a polynomial in cos theta = 2 C^2 - 1 (a, b are even here)."""
    ph, S, C = sp.symbols("phi S C")
    _, a, b = half_angle(l_in, l_out)
    e = sp.expand(sp.expand_trig(Rotation.d(J, l_out, l_in, th).doit().subs(th, 2 * ph)))
    e = sp.expand(e.subs({sp.sin(ph): S, sp.cos(ph): C}))
    _, r = sp.reduced(e, [S ** 2 + C ** 2 - 1], S, C)
    r = sp.expand(r)
    if r.has(S) or a % 2 or b % 2:
        return False
    qq, rem = sp.div(sp.Poly(r, C), sp.Poly((1 - C ** 2) ** (a // 2) * C ** b, C))
    if not rem.is_zero:
        return False
    return all(m[0] % 2 == 0 for m in qq.monoms())


def half_angle_in_st(a, b):
    """sin^2(theta/2) = -t/s, cos^2(theta/2) = (s + t)/s = -u/s."""
    return (-t / s) ** sp.Rational(a, 2) * ((s + t) / s) ** sp.Rational(b, 2)


def build():
    rows = {}
    for name, (li, lo, hels, P, absP) in CLASSES.items():
        _, a, b = half_angle(li, lo)
        jmin = max(abs(li), abs(lo))
        poly = all(is_poly_in_cos(J, li, lo) for J in range(jmin, JMAX + 1))
        ratio = sp.simplify(absP / half_angle_in_st(a, b))
        rows[name] = {"lambda_in_out": [li, lo], "all_out_helicities": hels, "prefactor": P,
                      "abs_P_JW": str(sp.factor(absP)), "half_angle_powers_sin_cos": [a, b], "J_min": jmin,
                      "d_over_half_angle_polynomial_in_cos_J_le_%d" % JMAX: poly,
                      "abs_P_over_half_angle": str(sp.factor(ratio)),
                      "P_strips_exactly_half_angle_times_power_of_s": bool(sp.simplify(ratio / s ** sp.degree(sp.factor(ratio), s)) == 1)}
    rng = random.Random(4)
    B = sp.Matrix(4, 6, lambda i, j: sp.Rational(rng.randint(-9, 9), 7) + sp.I * sp.Rational(rng.randint(-9, 9), 5))
    G = B * B.H
    c = sp.Matrix([sp.Rational(rng.randint(-5, 5), 3) + sp.I * rng.randint(-5, 5) for _ in range(4)])
    q = sp.simplify((c.H * G * c)[0])
    return {"unit": "A3b G1: six-class partial-wave kernels, prefactor stripping, PSD statement",
            "J_max_checked": JMAX, "classes": rows,
            "psd_statement": "Im a^J (4x4 over lambda in {-3,-1,1,3}) = sum_X a a^dagger is PSD; any functional with PSD weight matrix per J and s >= M^2 has a nonnegative high side",
            "psd_harness_control_quadratic_form": str(q), "psd_harness_control_nonneg_real": bool(q.is_real and q >= 0)}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_kernel_table.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    for k, r in d["classes"].items():
        print(k, r["lambda_in_out"], r["abs_P_over_half_angle"], r["P_strips_exactly_half_angle_times_power_of_s"],
              r["d_over_half_angle_polynomial_in_cos_J_le_%d" % JMAX])
    print(d["psd_harness_control_nonneg_real"])
