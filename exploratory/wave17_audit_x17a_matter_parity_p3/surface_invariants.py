"""Intrinsic invariants of the graph surface C from ambient Chern classes.

C = {Q2 = Q3 = p0 = x = g = 0} in the 7-dimensional ambient A of engine.py,
g = y f1 f2 - s l of class [y] + F1 + F2.  Adjunction gives
  c(T_C) = c(T_A)|_C / ((1+Q2)(1+Q3)(1+H)(1+X)(1+g)),
so chi_top(C) = c2(T_C)[C] and K_C^2 = c1(T_C)^2[C].  For a surface S in a
Calabi-Yau fourfold, c2(Y).S = chi_top(S) - K_S^2 + S.S, an identity that is
independent of the Chow-ring pairing of c2(Y) with [C]; it is used as a
cross-check of c2.C.  Writes surface_invariants.json.
"""
import json
import sys
from pathlib import Path

from sage.all__sagemath_singular import QQ

from engine import RowGeometry

HERE = Path(__file__).resolve().parent


def invariants(row):
    g = RowGeometry(*row)
    ch, v, H = g.ch, g.ch.v, g.H
    X = v["x"]
    gc = v["y"] + v["f1"] + v["f2"]
    Cx = ch.mul(g.Q2, g.Q3, H, X, gc)
    # total Chern class of A truncated at degree 2, divided by the normal classes
    c1A = sum(v.values())
    c2A = 0
    names = list(v)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            c2A = c2A + v[names[i]] * v[names[j]]
    c2A = ch.nf(c2A)
    nrm = [g.Q2, g.Q3, H, X, gc]
    n1 = sum(nrm)
    n2 = 0
    for i in range(len(nrm)):
        for j in range(i + 1, len(nrm)):
            n2 = n2 + nrm[i] * nrm[j]
    # c(T_C) = c(A) * (1 - n1 + (n1^2 - n2) - ...)
    c1C = c1A - n1
    c2C = c2A - c1A * n1 + (n1 * n1 - n2)
    chi = ch.integrate(ch.mul(Cx, c2C))
    K2 = ch.integrate(ch.mul(Cx, c1C, c1C))
    normal = (ch.mul(H, X) + ch.mul(H, gc) + ch.mul(X, gc)
              - ch.mul(g.P, H + X + gc) + ch.mul(g.P, g.P))
    CC = ch.integrate(ch.mul(Cx, normal))
    c2Y = g.chern()[2]
    c2C_pair = ch.integrate(ch.mul(Cx, c2Y))
    hol_euler = (K2 + chi) / 12
    k = (9 - K2)  # number of point blow-ups if C is a blow-up of P^2
    return {"row": list(row), "chi_top_C": str(chi), "K_C_squared": str(K2),
            "chi_O_C_noether": str(hol_euler), "C_dot_C": str(CC),
            "c2Y_dot_C_chow": str(c2C_pair),
            "c2Y_dot_C_adjunction": str(chi - K2 + CC),
            "adjunction_agrees": bool(chi - K2 + CC == c2C_pair),
            "blowup_points_if_rational": str(k)}


def main(rows):
    out = {}
    for row in rows:
        r = invariants(row)
        out["%d,%d,%d,%d" % row] = r
        print(json.dumps(r), flush=True)
    (HERE / "surface_invariants.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    rows = [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or [(2, 1, 5, 2), (3, 1, 5, 2), (1, 2, 5, 3), (1, 3, 7, 3), (3, 1, 5, 1)]
    main(rows)
