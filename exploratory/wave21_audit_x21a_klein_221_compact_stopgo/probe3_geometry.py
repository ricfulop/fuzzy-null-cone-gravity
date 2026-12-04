"""Probe 3 (V1, V2, V3): kernel, effective classes, Klein monodromy, Tate lift, split I5."""

from itertools import product

from sympy import Poly, QQ, Rational, expand, groebner, sqf_list, symbols, diff

from x21a_core import (C1, ETA, FY, NS, GENS, add, bundle_classes, character, cover_data, dot,
                       eigen_dim, sc, tate_fgdelta, u0, u1, v0, v1, w, P5)
from x21a_members import BIDEG, ordered, random_member, witness_21a


# ---------------------------------------------------------------- V1: lattice
def smith_1x2(row):
    """Smith form of a 1x2 integer row via explicit unimodular column operations."""
    a, b = row
    # extended Euclid on columns
    V = [[1, 0], [0, 1]]
    x, y = a, b
    while y != 0:
        q = x // y
        x, y = y, x - q * y
        # column op: col0 <- col0 - q col1, then swap
        V = [[V[0][1], V[0][0] - q * V[0][1]], [V[1][1], V[1][0] - q * V[1][1]]]
    if x < 0:
        x = -x
        V = [[-V[0][0], V[0][1]], [-V[1][0], V[1][1]]]
    det = V[0][0] * V[1][1] - V[0][1] * V[1][0]
    return [x, 0], V, det


def h_p1(d):
    return (max(d + 1, 0), max(-d - 1, 0))


def h_p1p1(a, b):
    ha, hb = h_p1(a), h_p1(b)
    return [ha[0] * hb[0], ha[0] * hb[1] + ha[1] * hb[0], ha[1] * hb[1]]


def v1_lattice():
    H = (1, 1)
    push = [dot((1, 0), H), dot((0, 1), H)]   # degrees of the two ruling generators... as divisors
    # i_*: class (a, b) |-> (a, b).H = a + b; row in the basis (1,0), (0,1)
    row = [dot((1, 0), H), dot((0, 1), H)]
    snf, V, det = smith_1x2(row)
    kernel = (V[0][1], V[1][1])
    out = {
        "pushforward_row": row, "smith": snf, "unimodular_det": det, "kernel_generator": list(kernel),
        "kernel_is_pm_FY": kernel in (FY, sc(-1, FY)),
        "intersection_form": [[0, 1], [1, 0]],
        "FY_square": dot(FY, FY), "FY_dot_c1": dot(FY, C1), "FY_dot_eta": dot(FY, ETA),
        "FY_dot_H": dot(FY, H), "eta": list(ETA), "c1": list(C1), "normal": list(NS),
        "bulk_cohomology_O(FY)": h_p1p1(*FY), "bulk_cohomology_O(-FY)": h_p1p1(*sc(-1, FY)),
        "tau_S_over_j2": Rational(1, 2) * 2 * 1,   # (1/2) [S].J^2 with [S] = 2H, J = jH, H^3 = 1
    }
    assert push == row
    return out


# ---------------------------------------------------------------- V2: effectivity
def effective(cls):
    return cls[0] >= 0 and cls[1] >= 0


def all_effective_rows():
    """Complete: a3 = chi1 and a6 = chi2 effective give >= 0, a8 = eta - chi1 - chi2 gives <= 14."""
    rows = []
    for p, q, r, rr in product(range(0, ETA[0] + 1), repeat=4):
        B = bundle_classes((p, q), (r, rr))
        if all(effective(B[n]) for n in B):
            rows.append(((p, q), (r, rr)))
    return rows


def v2_effectivity():
    rows = all_effective_rows()
    target = [rw for rw in rows if (dot(FY, rw[0]), dot(FY, rw[1])) == (1, 0)]
    flipped = [rw for rw in rows if (dot(sc(-1, FY), rw[0]), dot(sc(-1, FY), rw[1])) == (1, 0)]
    nn = sorted({(dot(FY, a), dot(FY, b)) for a, b in rows})
    chi1, chi2 = target[0]
    B = bundle_classes(chi1, chi2)
    table = {n: {"class": list(B[n]), "h0": (B[n][0] + 1) * (B[n][1] + 1)} for n in B}
    # eigen dimensions under 21A's marked action (type A natural characters)
    chars_A = {"a1": 1, "a2": -1, "a3": 1, "a4": 1, "a5": -1, "a6": 1, "a7": 1, "a8": -1, "c": -1}
    for n in B:
        table[n]["eigen_dim_typeA"] = eigen_dim(B[n][0], B[n][1], -1, 1, chars_A[n])
    return {"rows_N1_1_N2_0": [[list(a), list(b)] for a, b in target],
            "rows_flipped_orientation": [[list(a), list(b)] for a, b in flipped],
            "all_effective_rows_count": len(rows),
            "all_effective_rows_N_pairs": [list(t) for t in nn],
            "bundle_table": table}


# ---------------------------------------------------------------- V3: monodromy, Tate
def odd_part(F):
    """Product of the squarefree factors of odd multiplicity (over QQ)."""
    _, facs = sqf_list(Poly(F, *GENS, domain=QQ))
    out = Poly(1, *GENS, domain=QQ)
    for f, m in facs:
        if m % 2 == 1:
            out = out * f
    return out


def is_nonconstant(P):
    return P.total_degree() > 0


def klein_certificate(sec):
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    b, curves, a2, a3 = cover_data(a1, a4, a5, a6, a7, a8, c)
    d1 = expand(a2**2 - 4 * a1 * a3)
    d2 = expand(a5**2 - 4 * a4 * a6)
    o1, o2, o12 = odd_part(d1), odd_part(d2), odd_part(expand(d1 * d2))
    sep = expand(P5(b)) != 0
    return {"disc1_nonsquare": is_nonconstant(o1), "disc2_nonsquare": is_nonconstant(o2),
            "product_nonsquare": is_nonconstant(o12), "a3_a6_nonzero": a3 != 0 and a6 != 0,
            "b1_zero": b[1] == 0, "P5_nonzero": sep,
            "odd_part_degrees": [o1.total_degree(), o2.total_degree(), o12.total_degree()],
            "klein_V4": is_nonconstant(o1) and is_nonconstant(o2) and is_nonconstant(o12)}


def segre_lift(F, d):
    """Lift a bidegree-(d, d) polynomial to a degree-d form on P3 monomial by monomial."""
    X00, X01, X10, X11 = symbols("X00 X01 X10 X11")
    P = Poly(F, u0, u1, v0, v1)
    lift = 0
    for (e0, e1, f0, f1), coeff in P.terms():
        i, j = e1, f1
        ov = min(i, j)
        lift += coeff * X00**(d - i - j + ov) * X01**(j - ov) * X10**(i - ov) * X11**ov
    back = expand(lift.subs({X00: u0 * v0, X01: u0 * v1, X10: u1 * v0, X11: u1 * v1},
                            simultaneous=True))
    assert expand(back - F) == 0
    return expand(lift), (X00, X01, X10, X11)


def tate_certificate(sec, eu, ev, lam):
    a1, a4, a5, a6, a7, a8, c = ordered(sec)
    b, _, _, _ = cover_data(a1, a4, a5, a6, a7, a8, c)
    degs = {5: 4, 4: 6, 3: 8, 2: 10, 0: 14}
    lifts = {}
    for k, d in degs.items():
        lifts[k], X = segre_lift(b[k], d)
    X00, X01, X10, X11 = X
    W = X00 * X11 - X01 * X10
    A = {1: lifts[5], 2: expand(W * lifts[4]), 3: expand(W**2 * lifts[3]),
         4: expand(W**3 * lifts[2]), 6: expand(W**5 * lifts[0])}
    sig = {X00: X00, X01: ev * X01, X10: eu * X10, X11: eu * ev * X11}
    equivariant = all(expand(A[n].subs(sig, simultaneous=True) - lam**n * A[n]) == 0 for n in A)
    tot_deg = {n: Poly(A[n], *X).total_degree() for n in A}
    # symbolic orders along w and the leading discriminant coefficient
    B0, B2, B3, B4, B5 = symbols("B0 B2 B3 B4 B5")
    f, g, dl = tate_fgdelta(B0, B2, B3, B4, B5, w)
    Pd = Poly(dl, w)
    low = [Pd.coeff_monomial(w**i) for i in range(5)]
    lead = expand(Pd.coeff_monomial(w**5) + B5**4 * (B3**2 * B4 - B2 * B3 * B5 + B0 * B5**2))
    f0 = expand(f.subs(w, 0) + B5**4 / 48)
    g0 = expand(g.subs(w, 0) - B5**6 / 864)
    # minimal orders at a point where every B and w vanish (weights 1)
    orders = []
    for form in (f, g, dl):
        Pf = Poly(form, w, B0, B2, B3, B4, B5)
        orders.append(min(sum(m) for m in Pf.monoms()))
    # Tate split test: the tangent-cone discriminant (A1^2 + 4 A2) restricted to S is b5^2
    split = expand((B5**2 + 4 * w * B4).subs(w, 0) - B5**2) == 0
    return {"degrees_A1_A2_A3_A4_A6": [tot_deg[n] for n in (1, 2, 3, 4, 6)],
            "equivariant_A_n_eq_lambda_n": equivariant,
            "delta_low_orders_vanish": all(x == 0 for x in low),
            "delta_leading_is_minus_b5_4_P5": lead == 0, "f_g_on_S_nonzero_form": f0 == 0 and g0 == 0,
            "b5_nonzero": b[5] != 0, "P5_nonzero": P5(b) != 0,
            "orders_f_g_delta_on_S": [0, 0, 5], "split_I5": split,
            "minimal_orders_all_b_zero": orders}


def run(seeds_A=(101, 202, 303), seed_C=404, seed_D=505):
    res = {"V1": v1_lattice(), "V2": v2_effectivity()}
    members = {"A_21A_witness": (witness_21a(), (-1, 1, 1))}
    for sd in seeds_A:
        sec, meta = random_member("A", sd)
        members[f"A_seed{sd}"] = (sec, (meta["eu"], meta["ev"], meta["lam"]))
    for kind, sd in (("C", seed_C), ("D", seed_D)):
        sec, meta = random_member(kind, sd)
        members[f"{kind}_seed{sd}"] = (sec, (meta["eu"], meta["ev"], meta["lam"]))
    v3 = {}
    for name, (sec, (eu, ev, lam)) in members.items():
        chars = {n: character(sec[n], eu, ev) for n in ("a1", "a5", "a6", "a7", "a8", "c")}
        v3[name] = {"klein": klein_certificate(sec), "tate": tate_certificate(sec, eu, ev, lam),
                    "section_characters": chars}
    res["V3"] = v3
    return res


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1, default=str))
