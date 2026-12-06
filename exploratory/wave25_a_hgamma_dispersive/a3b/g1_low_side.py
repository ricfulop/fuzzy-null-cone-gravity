"""A3b G1 (D33): exact low-energy sides of the elastic stripped function F at fixed t (engine labels).

F(s, t) = (kappa^2/4) [ -1/(s t u) + 4 beta^2 / s ],  u = -s - t   (D32; elastic s cut lambda = -1, u cut lambda = 3).
Low side B_n(t) = (1/2 pi i) * contour of F s^n over the small circle |s| = R, |t| < R << M^2 (the EFT arc), for
n = 0, 1. The same integrand over the large circle is the arc at infinity: it vanishes for the full amplitude
under Regge boundedness, and for the tree EFT n = 1 it does not (@helix #1767), which is the standard
statement that the tree graviton pole is balanced by the high-energy integral, not by the tree itself.
Writes results/a3b_g1_low_side.json (sympy, exact).
"""
from __future__ import annotations

import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
s, t, beta = sp.symbols("s t beta")
u = -s - t
F0 = -1 / (s * t * u)
F2 = 4 / s
F = F0 + beta ** 2 * F2  # units kappa^2/4 = 1/MP^2 = 1


def small_arc(expr):
    """Sum of residues at the low-energy poles s = 0 and s = -t (u = 0)."""
    return sp.simplify(sp.residue(expr, s, 0) + sp.residue(expr, s, -t))


def large_arc(expr):
    """(1/2 pi i) contour at |s| -> infinity = minus the residue at infinity = coefficient of 1/s at large s."""
    w = sp.symbols("w")
    return sp.simplify(sp.residue(expr.subs(s, 1 / w) / w ** 2, w, 0))


def build():
    out = {}
    for n in (0, 1):
        integrand = sp.together(F * s ** n)
        out[f"n{n}"] = {
            "integrand": str(sp.factor(integrand)),
            "low_side_small_arc": str(small_arc(integrand)),
            "tree_large_arc_beta0": str(large_arc(sp.together(F0 * s ** n))),
            "pole_residues_beta0": {"s=0": str(sp.residue(F0 * s ** n, s, 0)), "u=0": str(sp.residue(F0 * s ** n, s, -t))},
        }
    return {"unit": "A3b G1: exact elastic low-energy sides (engine labels, fixed t, units kappa^2/4 = 1)",
            "F": str(F), "sum_rules": out,
            "reading": {"n0": "low side 4 beta^2: graviton-pole residues 1/t^2 and -1/t^2 cancel; tree arc at infinity 0",
                        "n1": "low side 1/t (graviton pole at u = 0; beta^2 drops out); maps to the frozen G1 -k_pole/(MP^2 u) with u_HMRV = t_engine; its sign against the high-energy integral uses Im F <= 0 on both cuts (P_JW < 0, D32), fixed in G1 proper; tree arc at "
                              "infinity is nonzero, so this sum rule needs Regge boundedness A/s^2 -> 0 at fixed t < 0"}}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_low_side.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps(d["sum_rules"], indent=1))
