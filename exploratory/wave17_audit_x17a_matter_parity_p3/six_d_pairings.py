"""Graph-surface numbers in 17A's six-dimensional fan, twisted per row (Sage Chow ring).

The row-39 smooth instance lives in 17A's fan with c = (-1,-1,-1,-n2,4-s9,4-s7)
(ambient_twist.py), while the row table's numbers come from the audit's
seven-dimensional ambient (engine.RowGeometry).  This script recomputes, in the
twisted six-dimensional fan itself, for the n3 = 1 rows:
  * chi(Y) = int Q P c4(T_Y), c(T_Y) = prod(1 + D_r) / ((1 + Q)(1 + P));
  * [C] = Q H X G with H = [a] (the plane p0), X = [x], G = [y] + F1 + F2,
    and the check [y] + F1 + F2 = [s] + H (g = y f1 f2 - s l is homogeneous);
  * c2(Y).C, C.C = int [C] c2(N), c(N) = (1 + H)(1 + X)(1 + G) / (1 + P);
  * chi_top(C) and K_C^2 from c(T_C) = c(T_A) / ((1 + Q)(1 + H)(1 + X)(1 + G)),
    and the adjunction identity c2.C = chi - K^2 + C.C.
[Q] and [P] are read off from the monomials e0 e1 and x^2 y^2 e0 f1 a^deg(d1),
which ambient_twist.homogeneity certifies to represent the full equations.
Writes six_d_pairings.json.
"""
import json
from pathlib import Path

from ambient_twist import fan_for_row
from engine import Chow
from paper_data import coefficient_degrees

HERE = Path(__file__).resolve().parent
ROWS = ((2, 1, 5, 2), (3, 1, 5, 2), (3, 1, 5, 1))


def truncate(ch, f, deg):
    """Homogeneous pieces of a polynomial in the divisor generators up to deg."""
    parts = [ch.R.zero() for _ in range(deg + 1)]
    for c, m in zip(f.coefficients(), f.monomials()):
        d = m.degree()
        if d <= deg:
            parts[d] += c * m
    return parts


def inverse_series(ch, a, deg):
    """1 / (1 + a) truncated at degree deg, a a divisor class."""
    out, term = ch.R.one(), ch.R.one()
    for _ in range(deg):
        term = ch.mul(term, -a)
        out += term
    return out


def chern_parts(ch, numer, denoms, deg):
    tot = ch.R.one()
    for r in numer:
        tot = ch.mul(tot, 1 + r)
    for a in denoms:
        tot = ch.mul(tot, inverse_series(ch, a, deg))
    return truncate(ch, tot, deg)


def pairings(row):
    rays, cones, *_ = fan_for_row(*row)
    ch = Chow(rays, list(cones))
    v = ch.v
    deg1 = coefficient_degrees(*row)[1]
    Q = v["e0"] + v["e1"]
    P = 2 * v["x"] + 2 * v["y"] + v["e0"] + v["f1"] + deg1 * v["a"]
    H, X = v["a"], v["x"]
    G = v["y"] + v["f1"] + v["f2"]
    divisors = [v[n] for n in ch.names]
    cY = chern_parts(ch, divisors, [Q, P], 4)
    chi = ch.integrate(ch.mul(Q, P, cY[4]))
    C = ch.mul(Q, H, X, G)
    c2C = ch.integrate(ch.mul(C, cY[2]))
    normal = chern_parts(ch, [H, X, G], [P], 2)
    CC = ch.integrate(ch.mul(C, normal[2]))
    cC = chern_parts(ch, divisors, [Q, H, X, G], 2)
    chiC = ch.integrate(ch.mul(C, cC[2]))
    K2 = ch.integrate(ch.mul(C, cC[1], cC[1]))
    c2sq = ch.integrate(ch.mul(Q, P, cY[2], cY[2]))
    return {"row": list(row), "c_ray": list(rays["c"]),
            "g_homogeneous": ch.nf(G - v["s"] - H) == 0,
            "chi_Y": str(chi), "c2_squared": str(c2sq), "c2_dot_C": str(c2C), "C_dot_C": str(CC),
            "chi_top_C": str(chiC), "K_C_squared": str(K2),
            "adjunction_holds": c2C == chiC - K2 + CC, "wu_parity_holds": (c2C - CC) % 2 == 0}


def main():
    out = {}
    for row in ROWS:
        out["%d,%d,%d,%d" % row] = pairings(row)
        print(json.dumps(out["%d,%d,%d,%d" % row]), flush=True)
    (HERE / "six_d_pairings.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
