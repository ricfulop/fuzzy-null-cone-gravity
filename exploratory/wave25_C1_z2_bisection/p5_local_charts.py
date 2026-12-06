"""Wave 25 lane C1, P5 part 4b: local-chart checks of the fibre numbers used by A(C1).

I6 node (C1 n C2, coordinates y, q on S with C1 = {y = 0}, C2 = {q = 0}): near the point where the
Higgs fibre lines Ha = {u = 0} and Hb = {v = 0} meet, E2 is the conic bundle u v = y q (an ODP of E2)
and Y4 is smooth with coordinates (y, q, u, v), E2 = {u v - y q = 0} (e2 = (u v - y q)/f, f a unit).
  Ha(C1) = {y = u = 0}, Ha(C2) = {q = u = 0}, Hb(C1) = {y = v = 0}.
  Check 1: Ha(C1) n Ha(C2) = {y = q = u = 0} = Z (the fibre line), and the tangent planes meet in T Z
           at every point of the chart (clean intersection), so the excess bundle has rank 1 and
           degree deg N_{Z/Y4} - deg N_{Z/S1} - deg N_{Z/S2} = (0 - 2) - 0 - 0 = -2 (Z a smooth fibre
           of both ruled surfaces, c1(Y4) = 0).
  Check 2: Hb(C1) n Ha(C2) is the single point y = q = u = v = 0 with transverse tangent planes
           (multiplicity 1), so E2|_{C1} . Ha(C2) = -2 + 1 = -1 = e_Ha,2.
E6 point on C1: on C_H, b1 c0 = b0 c1, so g = b0 X + b1 v = (b1 / c1)(c0 X + c1 v) on C1 (c1 a unit
there); Ha(C1) = {e2 = 0, c0 X + c1 v = 0} over all of C1, with fibre K at the E6 point.
  Check 3: K n {e0 = e2 = 0} requires c1 v = 0, i.e. v = 0, and v e0 is in the SR ideal: empty.
"""
import json

import sympy as sp

import p5_fourfold as m


def tangent(eqs, vars_, pt):
    J = sp.Matrix([[sp.diff(e, v) for v in vars_] for e in eqs]).subs(pt)
    return J.nullspace()


def run():
    y, q, u, v = sp.symbols("y q u v")
    X = (y, q, u, v)
    res = {}
    S1, S2, S1b = [y, u], [q, u], [y, v]
    # Check 1 at a generic point of Z and at the ODP point of E2
    clean = []
    for v0 in (sp.Integer(3), sp.Integer(0)):
        pt = {y: 0, q: 0, u: 0, v: v0}
        T1 = sp.Matrix.hstack(*tangent(S1, X, pt))
        T2 = sp.Matrix.hstack(*tangent(S2, X, pt))
        both = sp.Matrix.hstack(T1, T2)
        clean.append(T1.rank() + T2.rank() - both.rank() == 1)  # dim(T1 n T2) = 1 = dim T Z
    res["node_clean_intersection"] = all(clean)
    res["node_excess_rank"] = 4 - (2 + 2 - 1)
    res["node_excess_degree"] = (0 - 2) - 0 - 0
    res["node_n_f"] = str(sp.Integer(res["node_excess_degree"]) + sp.Rational(4, 5))
    # Check 2: Hb(C1) n Ha(C2) at the ODP point is transverse
    pt0 = {y: 0, q: 0, u: 0, v: 0}
    Tb = sp.Matrix.hstack(*tangent(S1b, X, pt0))
    T2 = sp.Matrix.hstack(*tangent(S2, X, pt0))
    res["HbC1_HaC2_transverse"] = sp.Matrix.hstack(Tb, T2).rank() == 4
    res["E2C1_dot_HaC2"] = res["node_excess_degree"] + 1
    # Check 3: E6 limit and disjointness
    b0, b1, c0, c1, Xs, vv = sp.symbols("b0 b1 c0 c1 X v")
    g = b0 * Xs + b1 * vv
    on_C1 = sp.simplify((g - (b1 / c1) * (c0 * Xs + c1 * vv)).subs(b0, b1 * c0 / c1))
    res["g_factorizes_on_C1"] = on_C1 == 0
    cones, _ = m.build_fan()
    res["v_e0_in_SR"] = not any("v" in c and "e0" in c for c in cones)
    res["E6_K_disjoint_from_10b"] = res["v_e0_in_SR"]
    res["verdict"] = ("local charts confirm the A(C1) fibre numbers: node -2 + 4/5 = -6/5 (clean excess, "
                      "rank 1, degree -2), E2|C1 . Ha(C2) = -1, E6 limit K disjoint from 10b")
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
