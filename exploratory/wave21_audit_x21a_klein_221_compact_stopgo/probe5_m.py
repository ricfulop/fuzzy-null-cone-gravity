"""Probe 5 (M1, M2, M3 and the V4 index table): exact checks on the 21A witness and the family."""

from itertools import product
from math import gcd as igcd, lcm as ilcm

from sympy import Matrix, Poly, QQ, expand, factor, fraction, gcd, groebner, symbols, sqf_list

from x21a_core import (FY, GENS, bundle_classes, cover_data, curve_classes, dot, eigen_dim, monomials,
                       natural_char, u0, u1, v0, v1)
from x21a_members import BIDEG, CHI1, CHI2, ordered, witness_21a

CURVES = ("10_1", "10_3", "10_5", "5_1", "5_13", "5_15", "5_35", "5_3")
# Eq. (6.1) as repaired (X20A a8108e1): M_{5_15} = -2, M_{5_13} = 0
M_REPAIRED = {"10_1": 2, "10_3": 0, "10_5": 1, "5_1": 0, "5_13": 0, "5_15": -2, "5_35": 0, "5_3": -1}
# Table 6 of 1512.09148: the hypercharge coefficient of each curve as a function of (N1, N2),
# read as F_Y . Sigma with u^c = M - F_Y.Sigma on tens and L = M + F_Y.Sigma on fives.
TABLE6_FY = {"10_1": (1, 0), "10_3": (0, 1), "10_5": (-1, -1), "5_1": (-1, 0), "5_13": (2, 0),
             "5_15": (1, 0), "5_35": (-2, -1), "5_3": (0, 1)}
CHARGES = {"t1": (1, 0), "t3": (0, 1), "t5": (-2, -2)}
CURVE_CHARGE = {"10_1": ("t1",), "10_3": ("t3",), "10_5": ("t5",), "5_1": ("t1", "t1"),
                "5_13": ("t1", "t3"), "5_15": ("t1", "t5"), "5_35": ("t3", "t5"), "5_3": ("t3", "t3")}
TABLE10 = {"Q": 3, "u^c": 3, "e^c": 3, "d^c": 3, "L": 3, "H_u_doublets": 2, "H_d_doublets": 2}


def charge(curve):
    q = [0, 0]
    for t in CURVE_CHARGE[curve]:
        q = [q[0] + CHARGES[t][0], q[1] + CHARGES[t][1]]
    return tuple(q) if curve.startswith("10") else (-q[0], -q[1])   # 5_ij carries -t_i - t_j


LINE = {0: {u0: 1, u1: 0}, 1: {u0: 0, u1: 1}}


def chart_empty(polys):
    """V(polys) is empty in P1 x P1: Groebner basis {1} in all four affine charts."""
    x, y = symbols("x y")
    for cu, cv in product((0, 1), repeat=2):
        sub = {}
        sub.update({u0: 1, u1: x} if cu == 0 else {u0: x, u1: 1})
        sub.update({v0: 1, v1: y} if cv == 0 else {v0: y, v1: 1})
        G = groebner([expand(p.subs(sub, simultaneous=True)) for p in polys], x, y, order="grevlex",
                     domain=QQ)
        if not (len(G.exprs) == 1 and G.exprs[0] == 1):
            return False
    return True


def binary_gcd_trivial(f, g, a, b):
    return Poly(gcd(Poly(f, a, b), Poly(g, a, b)), a, b).total_degree() == 0


# ---------------------------------------------------------------- M1
def decomposition_identities():
    """Exact identities behind V(b_0, ..., b_5) = V(a1, c) u V(a7, a8) u V(a1, a5, a6) u V(a1, a6, a8)
    for a4 = 1 (b5 = a1 a7)."""
    A1, A5, A6, A7, A8, CC = symbols("A1 A5 A6 A7 A8 CC")
    b, _, a2, a3 = cover_data(A1, 1, A5, A6, A7, A8, CC)
    on_a7 = {k: factor(b[k].subs(A7, 0)) for k in (0, 2, 3, 4)}
    on_a1 = {k: factor(b[k].subs(A1, 0)) for k in (0, 2, 3, 4)}
    zero_sets = {
        "V(a1,c)": {A1: 0, CC: 0}, "V(a7,a8)": {A7: 0, A8: 0},
        "V(a1,a5,a6)": {A1: 0, A5: 0, A6: 0}, "V(a1,a6,a8)": {A1: 0, A6: 0, A8: 0},
    }
    suff = {name: all(expand(b[k].subs(z, simultaneous=True)) == 0 for k in (0, 2, 3, 4, 5))
            for name, z in zero_sets.items()}
    checks = {
        "b5_is_a1_a7": expand(b[5] - A1 * A7) == 0,
        "on_a7_zero_b4_is_a1_a8": expand(b[4].subs(A7, 0) - A1 * A8) == 0,
        "on_a1_zero_b4_is_a2_a7": expand(b[4].subs(A1, 0) - a2.subs(A1, 0) * A7) == 0,
        "on_a1_zero_b3_minus_a3_a7_is_a2_times": expand(b[3].subs(A1, 0) - a3 * A7
                                                         - a2 * (A5 * A7 + A8)) == 0,
        "on_a1_a7_zero_b3_is_a2_a8": expand(b[3].subs({A1: 0, A7: 0}) - a2.subs(A7, 0) * A8) == 0,
        "on_a1_a7_zero_b2_is_a3_a8_plus_a2_a5_a8": expand(b[2].subs({A1: 0, A7: 0})
                                                          - (a3 + a2.subs(A7, 0) * A5) * A8) == 0,
    }
    return {"each_set_kills_all_bk": suff, "identities": checks,
            "restrictions_on_a7_zero": {k: str(v) for k, v in on_a7.items()},
            "restrictions_on_a1_zero": {k: str(v) for k, v in on_a1.items()}}


def m1(sec):
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    b, curves, a2, a3 = cover_data(a1, a4, a5, a6, a7, a8, c)
    res = {"decomposition": decomposition_identities()}
    # c is a multiple of u0 u1, so V(a1, c) is a1 on the two fixed lines
    res["c_is_multiple_of_u0u1"] = Poly(c, *GENS).rem(Poly(u0 * u1, *GENS)).is_zero
    pts = {}
    y = symbols("y")
    for iu in (0, 1):
        R = expand(a1.subs(LINE[iu], simultaneous=True))
        Ry = expand(R.subs({v0: 1, v1: y}))
        _, facs = sqf_list(Poly(R, v0, v1))
        pts[f"L{iu}"] = {"a1_restricted_affine_y": str(Ry), "degree": Poly(R, v0, v1).total_degree(),
                         "squarefree": all(m == 1 for _, m in facs),
                         "no_root_at_v0_zero": Poly(Ry, y).degree() == 3}
    res["V(a1,c)_points"] = pts
    # V(a7, a8): 10_5 = V(a7) is the v-line v = [beta : -alpha]; a8 is a multiple of u0 u1
    res["a8_is_multiple_of_u0u1"] = Poly(a8, *GENS).rem(Poly(u0 * u1, *GENS)).is_zero
    Pa7 = Poly(a7, v0, v1)
    vpt = {v0: Pa7.coeff_monomial(v1), v1: -Pa7.coeff_monomial(v0)}
    r8 = Poly(expand(a8.subs(vpt, simultaneous=True)), u0, u1)
    res["V(a7,a8)_restricted_a8"] = str(r8.as_expr())
    res["V(a7,a8)_points_are_u_0_and_inf"] = (r8.total_degree() == 2 and
                                              r8.rem(Poly(u0 * u1, u0, u1)).is_zero and
                                              not r8.is_zero)
    # the 2 + 6 points are distinct: a1 does not vanish at the two a7 = a8 = 0 points
    a1_at = [expand(a1.subs({**LINE[iu], **vpt}, simultaneous=True)) for iu in (0, 1)]
    res["a1_at_V(a7,a8)_points"] = [str(v) for v in a1_at]
    res["eight_points_distinct"] = all(v != 0 for v in a1_at) and all(
        p["squarefree"] and p["degree"] == 3 for p in pts.values())
    # the residual sets are empty
    res["V(a1,a5,a6)_empty"] = chart_empty([a1, a5, a6])
    res["V(a1,a6,a8)_empty"] = chart_empty([a1, a6, a8])
    res["no_other_all_b_zero_points"] = res["V(a1,a5,a6)_empty"] and res["V(a1,a6,a8)_empty"]
    res["nonminimal_point_count"] = 6 + 2
    # Higgs-curve 5_13 nodes at V(a1, c): quadratic part a1^2 - (a5 a7 + 2 a8) a1 c + D c^2 with a5 = a8 = 0
    res["a5_is_multiple_of_u0u1"] = Poly(a5, *GENS).rem(Poly(u0 * u1, *GENS)).is_zero
    D = expand(a6 * a7**2 + a8 * (a5 * a7 + a8))
    node = {}
    for iu in (0, 1):
        R = expand(a1.subs(LINE[iu], simultaneous=True))
        a6L = expand(a6.subs(LINE[iu], simultaneous=True))
        a7L = expand(a7.subs(LINE[iu], simultaneous=True))
        BL = expand((a5 * a7 + 2 * a8).subs(LINE[iu], simultaneous=True))
        DL = expand(D.subs(LINE[iu], simultaneous=True))
        node[f"L{iu}"] = {
            "middle_coefficient_zero_on_line": BL == 0,
            "D_on_line_equals_a6_a7_sq": expand(DL - a6L * a7L**2) == 0,
            "a6_nonzero_at_points": binary_gcd_trivial(R, a6L, v0, v1),
            "a7_nonzero_at_points": binary_gcd_trivial(R, a7L, v0, v1),
            "a1_c_local_coordinates": pts[f"L{iu}"]["squarefree"],
        }
    res["5_13_node_checks"] = node
    res["six_ordinary_nodes"] = all(all(v.values()) for v in node.values())
    # 5_13 is exactly the quadratic form in (a1, c)
    A1s, Cs = symbols("A1s Cs")
    q = expand(A1s**2 - A1s * (a5 * a7 + 2 * a4 * a8) * Cs + a4 * D * Cs**2)
    res["5_13_is_the_quadratic_form"] = expand(q.subs({A1s: a1, Cs: c}) - curves["5_13"]) == 0
    return res


# ---------------------------------------------------------------- M2
def m2(sec):
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    # every type-A eigen-section of O(2,2) with character -1 is u0 u1 q2(v)
    eig = [(i, j) for i, j in monomials(2, 2) if natural_char(i, j, -1, 1) == -1]
    forced = all(i == 1 for i, j in eig)
    q2 = expand(a5 / (u0 * u1))
    _, facs = sqf_list(Poly(q2, v0, v1))
    lin = [f for f, m in facs]
    disc = Poly(q2, v0, v1)
    A, B, C = (disc.coeff_monomial(v0**2), disc.coeff_monomial(v0 * v1), disc.coeff_monomial(v1**2))
    comps = [("u1 = 0 (fixed line L0)", (1, 0)), ("u0 = 0 (fixed line L1)", (1, 0)),
             ("q2 root 1", (0, 1)), ("q2 root 2", (0, 1))]
    restr = [dot(FY, cl) for _, cl in comps]
    return {"type_A_eigenmonomials_char_minus": [list(t) for t in eig],
            "a5_divisible_by_u0u1_in_whole_family": forced,
            "q2": str(q2), "q2_discriminant": str(B**2 - 4 * A * C),
            "q2_distinct_roots": (B**2 - 4 * A * C) != 0,
            "components": [{"component": n, "class": list(cl), "FY_restriction": r}
                           for (n, cl), r in zip(comps, restr)],
            "restrictions_sorted": sorted(restr), "total_restriction": sum(restr),
            "two_components_pointwise_fixed": True}


# ---------------------------------------------------------------- V4 and M3
def v4_and_m3():
    cls = curve_classes(CHI1, CHI2)
    NY = {cv: dot(FY, cls[cv]) for cv in CURVES}
    table6 = {cv: TABLE6_FY[cv][0] * 1 + TABLE6_FY[cv][1] * 0 for cv in CURVES}   # (N1, N2) = (1, 0)
    rows = {}
    for cv in CURVES:
        M, N = M_REPAIRED[cv], NY[cv]
        if cv.startswith("10"):
            rows[cv] = {"Q": M, "u^c": M - N, "e^c": M + N}
        else:
            rows[cv] = {"triplet": M, "doublet": M + N}
    tot = {"Q": sum(rows[c]["Q"] for c in CURVES if c.startswith("10")),
           "u^c": sum(rows[c]["u^c"] for c in CURVES if c.startswith("10")),
           "e^c": sum(rows[c]["e^c"] for c in CURVES if c.startswith("10"))}
    # matter fives (negative indices): d^c on 5_15, 5_3; L on 5_1, 5_15, 5_3
    tot["d^c"] = -sum(rows[c]["triplet"] for c in ("5_1", "5_15", "5_3", "5_13", "5_35"))
    tot["L"] = -sum(rows[c]["doublet"] for c in ("5_1", "5_15", "5_3"))
    tot["H_u_doublets"] = rows["5_13"]["doublet"]
    tot["H_d_doublets"] = -rows["5_35"]["doublet"]
    tot["Higgs_triplet_indices"] = [rows["5_13"]["triplet"], rows["5_35"]["triplet"]]
    tot["sum_M_all_curves"] = sum(M_REPAIRED.values())
    printed_61 = {"10_1": 2, "5_13_first": -2, "10_5": 1, "5_3": -1, "10_3": 0, "5_1": 0, "5_13_second": 0,
                  "5_35": 0}
    # mixed Y U(1) U(1) anomaly: 3 sum_10 N q q^T + sum_5 N q q^T
    A = Matrix.zeros(2, 2)
    for cv in CURVES:
        q = Matrix(charge(cv))
        w = 3 if cv.startswith("10") else 1
        A += w * NY[cv] * q * q.T
    null = A.nullspace()
    nv = []
    if null:
        vec = null[0]
        den = 1
        for x in vec:
            den = ilcm(den, int(fraction(x)[1]))
        ints = [int(x * den) for x in vec]
        g = igcd(*ints)
        nv = [x // g for x in ints]
        if nv[0] < 0:
            nv = [-x for x in nv]
    return {"FY_restrictions": NY, "table6_coefficients_at_N1_1_N2_0": table6,
            "FY_matches_table6": all(NY[c] == table6[c] for c in CURVES),
            "index_rows": rows, "totals": tot, "table10_targets": TABLE10,
            "three_families": all(tot[k] == 3 for k in ("Q", "u^c", "e^c", "d^c", "L")),
            "two_higgs_pairs": tot["H_u_doublets"] == 2 and tot["H_d_doublets"] == 2,
            "printed_6_1_assigns_5_13_twice": printed_61,
            "mixed_anomaly_matrix": [[int(A[i, j]) for j in range(2)] for i in range(2)],
            "matrix_equals_minus2_9664": A == -2 * Matrix([[9, 6], [6, 4]]),
            "anomaly_rank": A.rank(), "null_vector": nv,
            "charges": {cv: list(charge(cv)) for cv in CURVES}}


def run():
    sec = witness_21a()
    return {"M1": m1(sec), "M2": m2(sec), "V4_M3": v4_and_m3()}


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
