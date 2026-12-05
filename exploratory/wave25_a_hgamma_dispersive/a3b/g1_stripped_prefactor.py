"""A3b G1 pre-design (D32): little-group-stripped elastic function and its prefactor sign in both cut regions.

Kit form (src/treekit.py _gh): A0(gamma_a^- h_b^- gamma_c^+ h_d^+) = -P/(s t u), P = <ab>^4 [ad]^2 [cd]^2, so
F = A/P is little-group invariant (no crossing phase) with F0 = -1/(s t u), and from D30 F2 = -4 t u F0 = 4/s_ab.
The Jacob-Wick value of P in each physical region follows from the diagonal elastic tree amplitude, whose phase is
convention independent: P_JW = A_tree / F0. This script checks, with exact rationals in each region's own frame
(cos theta = c), that (i) sgn P_JW is the same on the s cut (elastic -1) and the u cut (elastic 3), so Im F has one
sign on both cuts, and (ii) |P_JW| equals s^4 times the half-angle factor of d^J_{lambda,lambda}: cos^2(theta/2) for
lambda = -1 and cos^6(theta/2) for lambda = 3, i.e. P strips exactly the kinematic singularity. Also checks that the
beta^2 part 4/s_ab reproduces both elastic A2 forms. Writes results/a3b_g1_stripped_prefactor.json.
"""
from __future__ import annotations

import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
CS = [Fr(k, 7) for k in range(-6, 7)]  # cos theta, excluding the forward and backward points


def region(s, c):
    t, u = -s * (1 - c) / 2, -s * (1 + c) / 2
    return t, u


def build(s=Fr(3)):
    rows, ok = [], True
    for c in CS:
        t, u = region(s, c)
        half = (1 + c) / 2  # cos^2(theta/2)
        # s cut: elastic -1 in its own frame; legs a = gamma_in, b = h_in, so s_ab = s, F args (s, t, u)
        a0 = s * s / -t
        F0 = -1 / (s * t * u)
        P_s = a0 / F0
        # u cut: elastic 3 in its own frame (s', t, u') with a = gamma_in, b = h_out: s_ab = u', so F args (u', t, s')
        a0_3 = u * u / -t
        F0_3 = -1 / (u * t * s)
        P_u = a0_3 / F0_3
        r = {"cos_theta": str(c), "P_s_cut": str(P_s), "P_u_cut": str(P_u),
             "sign_equal": (P_s < 0) == (P_u < 0),
             "P_s_over_s4cos2": str(abs(P_s) / (s ** 4 * half)),
             "P_u_over_s4cos6": str(abs(P_u) / (s ** 4 * half ** 3)),
             "A2_s_cut_from_F2": (4 / s) * P_s == 4 * u * s * s,
             "A2_u_cut_from_F2": (4 / u) * P_u == 4 * s * u * u}
        ok = ok and r["sign_equal"] and r["P_s_over_s4cos2"] == "1" and r["P_u_over_s4cos6"] == "1" \
            and r["A2_s_cut_from_F2"] and r["A2_u_cut_from_F2"]
        rows.append(r)
    return {"unit": "A3b G1 pre-design: stripped elastic function F = A/P, prefactor sign and half-angle content",
            "F": "F = (kappa^2/4) [ -1/(s t u) + 4 beta^2 / s_ab + ... ]  (engine units MP = 1)",
            "P_sign_both_cuts": "negative" if all(Fr(r["P_s_cut"]) < 0 and Fr(r["P_u_cut"]) < 0 for r in rows) else "mixed",
            "s": str(s), "rows": rows, "all_checks": ok}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_stripped_prefactor.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(d["P_sign_both_cuts"], d["all_checks"], len(d["rows"]))
