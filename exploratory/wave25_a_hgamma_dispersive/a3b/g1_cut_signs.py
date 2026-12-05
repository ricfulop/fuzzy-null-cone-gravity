"""A3b G1 (D34): orientation of the two cuts, elastic sum-rule signs, and the flip channel at fixed t (engine labels).

Cut formula (annulus |t| < R < |s| < infinity, s cut [s0, inf) and u cut u in [u0, inf)), for any kernel K(s):
  (1/2 pi i) contour_small F K  -  arc_infinity  =  (1/pi) [ int ds Im_s F(s) K(s)  -  int du Im_u F(u) K(-u - t) ].
It is checked here on a toy with one s-channel and one u-channel pole (exact residues).
Consequences, reading Im F <= 0 as a statement about partial waves Im a^J (P_JW < 0 on both cuts, D32); at fixed
t < 0, Im A(s, t) = sum_J (2J+1) Im a^J d^J(theta) is not sign-definite, so these signs bind only after projection (D35):
  n = 1, K = s: the u-cut weight -(-u - t) = u + t is positive for u > -t, so both cuts enter with one sign and
  low side 1/t (< 0 for t < 0) has the sign the high side requires: positive (consistent) sum rule.
  n = 0, K = 1: the cuts enter with opposite signs, so 4 beta^2 equals the difference of the lambda = -1 and
  lambda = 3 elastic spectral integrals: not sign-definite.
Flip -1 <-> +1 (all-minus class, P = <13>^2 <24>^4, |P| = |t|^3 has no s dependence): F_flip = 2 beta/t + c1 +
(4 beta^2 + c2)(s^2 + u^2)/t^2 with the two D28 contacts. Regge boundedness A = o(s^2) admits only kernels
K = O(1/s^3); every such kernel annihilates the s-independent part (its low-pole residues sum to minus the
residue at infinity, which is 0), so beta-linear and c1 are invisible to every Regge-safe fixed-t sum rule, and the
minimal crossing-odd kernel (2s + t)/(s u)^2 (K(s<->u) = -K, hence equal-sign weights on the s and u cuts
in the cut formula, D36) gives 4 (4 beta^2 + c2)/t^2: beta^2 is degenerate with the contact c2.
Writes results/a3b_g1_cut_signs.json.
"""
from __future__ import annotations

import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
s, t, beta, c1, c2, gs, gu, m2 = sp.symbols("s t beta c1 c2 g_s g_u m2")
u = -s - t


def low(expr):
    return sp.simplify(sp.residue(expr, s, 0) + sp.residue(expr, s, -t))


def arc_inf(expr):
    w = sp.symbols("w")
    return sp.simplify(sp.residue(sp.together(expr.subs(s, 1 / w) / w ** 2), w, 0))


U_SIGN = -1  # sign of the u-cut term in the cut formula; the mutation test flips it


def toy_check(K):
    """F = g_s/(m2 - s) + g_u/(m2 - u): Im_s F = pi g_s delta(s - m2), Im_u F = pi g_u delta(u - m2)."""
    F = gs / (m2 - s) + gu / (m2 - u)
    lhs = low(sp.together(F * K)) - arc_inf(sp.together(F * K))
    rhs = gs * K.subs(s, m2) + U_SIGN * gu * K.subs(s, -m2 - t)
    return sp.simplify(lhs - rhs) == 0


def parity(K):
    """+1 if K(s <-> u) = K, -1 if = -K, 0 otherwise (at fixed t)."""
    v = sp.symbols("v")
    Ku = K.subs(s, v).subs(v, -s - t)
    return 1 if sp.simplify(Ku - K) == 0 else (-1 if sp.simplify(Ku + K) == 0 else 0)


def cut_weight_signs(K, E=10 ** 4, tv=-1):
    """Signs of the s-cut weight K(s) and the u-cut weight -K(-u - t) at s = u = E >> |t| (cut formula above)."""
    ws = K.subs({s: E, t: tv})
    wu = -K.subs({s: -E - tv, t: tv})
    return [int(sp.sign(ws)), int(sp.sign(wu))]


def build():
    kernels = {"1": sp.Integer(1), "s": s, "1/s^3": 1 / s ** 3, "(2s+t)/(su)^2": (2 * s + t) / (s * u) ** 2}
    toy = {k: toy_check(K) for k, K in kernels.items()}
    Fel = -1 / (s * t * u) + 4 * beta ** 2 / s
    el = {}
    for n in (0, 1):
        I = sp.together(Fel * s ** n)
        el[f"n{n}"] = {"low_side": str(low(I)), "tree_arc_infinity_incl_beta2": str(arc_inf(I)),
                       "u_cut_weight_sign_large_u": "positive" if (-(s ** n)).subs({s: -10 ** 6 + 1, t: -1}) > 0 else "negative"}
    Ff = 2 * beta / t + c1 + (4 * beta ** 2 + c2) * (s ** 2 + u ** 2) / t ** 2
    flip = {}
    for name, K in {"(2s+t)/(su)^2": (2 * s + t) / (s * u) ** 2, "1/(su)^2": 1 / (s * u) ** 2,
                    "1/s^3": 1 / s ** 3, "1/(s^2 u)": 1 / (s ** 2 * u)}.items():
        I = sp.together(Ff * K)
        flip[name] = {"low_side": str(sp.factor(low(I))),
                      "constant_part_low_side": str(sp.simplify(low(sp.together(K)))),
                      "crossing_parity": parity(K), "cut_weight_signs_s_u": cut_weight_signs(K)}
    return {"unit": "A3b G1: cut orientation, elastic sum-rule signs, flip-channel Regge-safe content",
            "toy_cut_formula_checks": toy, "elastic": el, "flip_F": str(Ff), "flip_regge_safe": flip,
            "findings": {
                "elastic_n1": "both cut weights positive and beta^2 absent; low side 1/t < 0 has the sign of a positive heavy side only where Im F has one sign, i.e. after partial-wave or impact-parameter projection (Im A(s, t < 0) is not sign-definite, D35)",
                "elastic_n0": "4 beta^2 = (1/pi)[int Im_s F - int Im_u F]: difference of lambda = -1 and 3 spectral integrals, not sign-definite",
                "flip": "beta-linear and c1 invisible to every Regge-safe fixed-t kernel; beta^2 only as 4 beta^2 + c2"}}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_cut_signs.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps({k: d[k] for k in ("toy_cut_formula_checks", "elastic", "flip_regge_safe")}, indent=1))
