"""Splitting and irreducibility of matter loci in the combined two-stack models.

On W2 a coefficient g with base orders (o2, o3) restricts to g'' * w3**o3, where g'' is a
section of the residual class; on W3 it restricts to g'' * w2**o2.  The published single-top
loci (lw_data) are evaluated with these substitutions; any power of the other stack's
coordinate is stripped, since that component is the bifundamental curve W2.W3 itself.

Two results are certified symbolically:
  * at the canonical C04 point the I-top D3 locus is a rank-two ternary quadratic form and the
    A-top T5 locus a nondegenerate binary form, so each splits into two components;
  * every survivor's Higgs locus is irreducible over C as a polynomial in the generic residual
    coefficients, also after setting any coefficient to a constant: it is linear in b1, whose
    class Kbar never has zero volume on a face, and the two b1-coefficients are coprime.
"""
from fractions import Fraction as Fr

import sympy as sp

from charges import base_orders, face, residual_class, volume_row
from lw_data import COEFFS, DOUBLETS, TRIPLETS, split

SYM = dict(zip(COEFFS, sp.symbols(" ".join(c + "r" for c in COEFFS))))
W2, W3 = sp.symbols("w2 w3")


def restricted(model, locus_expr, stack):
    """Locus polynomial on stack 'W2' or 'W3', with the other stack's coordinate stripped."""
    o = base_orders(model)
    other = W3 if stack == "W2" else W2
    idx = 1 if stack == "W2" else 0
    sub = {sp.Symbol(g): SYM[g] * other ** o[g][idx] for g in COEFFS}
    p = sp.expand(sp.sympify(locus_expr).subs(sub, simultaneous=True))
    k = min(m[0] for m in sp.Poly(p, other).monoms())
    return sp.expand(sp.cancel(p / other ** k)), k


def linear_in_b1_irreducible(p, constants=()):
    """Certificate of absolute irreducibility: p = A*b1 + B with gcd(A, B) = 1 over Q (gcd is
    invariant under field extension, so the factorization A*b1 + B is irreducible over C)."""
    p = sp.expand(p.subs({SYM[c]: 1 for c in constants}))
    b1 = SYM["b1"]
    P = sp.Poly(p, b1)
    if P.degree() != 1:
        return False
    A, B = P.coeff_monomial(b1), P.coeff_monomial(1)
    return sp.gcd(A, B).is_number and A != 0


def constants_at_vertices(model, y):
    """Residual coefficients whose class has zero volume at some vertex (forced constant there)."""
    f = face(model, y)
    out = {}
    for x in f["vertices"]:
        zero = []
        for g in COEFFS:
            r = volume_row(residual_class(model, g))
            if sum(a * b for a, b in zip(r[:3], x)) + r[3] == 0:
                zero.append(g)
        out[tuple(str(v) for v in x)] = zero
    return out


SURVIVOR_HIGGS = {("IA", (Fr(0), Fr(-1, 2))): ("D2", "W2"),
                  ("IIIA", (Fr(0), Fr(-1, 2))): ("D3", "W2"),
                  ("IIIB", (Fr(-1, 2), Fr(1, 2))): ("D3", "W2"),
                  ("IIIB", (Fr(0), Fr(-1, 2))): ("D3", "W2")}


def survivor_higgs_report():
    out = []
    for (model, y), (name, stack) in SURVIVOR_HIGGS.items():
        weak, _ = split(model)
        expr = dict((n, loc) for n, _, loc in DOUBLETS[weak])[name]
        p, k = restricted(model, expr, stack)
        verts = constants_at_vertices(model, y)
        sets = [()] + [tuple(v) for v in verts.values()]
        ok = all(linear_in_b1_irreducible(p, c) for c in sets)
        out.append({"model": model, "Y": [str(v) for v in y], "higgs_locus": name,
                    "stripped_power_of_other_stack": k, "residual_polynomial": str(p),
                    "vertex_constants": {",".join(kk): vv for kk, vv in verts.items()},
                    "irreducible_generic_and_at_every_vertex": ok})
    return out


def c04_splitting():
    """D3 (I top, on W2) and T5 (A top, on W3) at the canonical point IA, Y = omega_1."""
    forced = face("IA", (Fr(1), Fr(0)))["forced_zero"]
    d3 = dict((n, loc) for n, _, loc in DOUBLETS["I"])["D3"]
    t5 = dict((n, loc) for n, _, loc in TRIPLETS["A"])["T5"]
    p3, k3 = restricted("IA", d3, "W2")
    p5, k5 = restricted("IA", t5, "W3")
    consts = {SYM[g]: sp.Symbol(g.upper()) for g in forced if g != "Kbar"}
    q3 = sp.expand(p3.subs(consts))
    q5 = sp.expand(p5.subs(consts))
    x, yv, z = SYM["d1"], SYM["b1"], W3
    H = sp.hessian(q3, (x, yv, z)) / 2
    assert sp.expand(q3 - (sp.Matrix([x, yv, z]).T * H * sp.Matrix([x, yv, z]))[0]) == 0
    det3 = sp.factor(H.det())
    rank3 = H.subs({s: v for s, v in zip(sorted(H.free_symbols, key=str), (2, 3, 5, 7))}).rank()
    P5 = sp.Poly(q5, SYM["d1"], SYM["b1"])
    a, b, c = P5.coeff_monomial(SYM["d1"] ** 2), P5.coeff_monomial(SYM["d1"] * SYM["b1"]), P5.coeff_monomial(SYM["b1"] ** 2)
    assert P5.is_homogeneous and P5.total_degree() == 2
    disc5 = sp.factor(b ** 2 - 4 * a * c)
    return {"forced_constant_classes": forced,
            "D3_stripped_w3_power": k3, "D3_ternary_form": str(q3), "D3_determinant": str(det3),
            "D3_rank_at_generic_constants": int(rank3),
            "T5_stripped_w2_power": k5, "T5_binary_form": str(q5), "T5_discriminant": str(disc5),
            "D3_splits": det3 == 0 and rank3 == 2, "T5_splits_into_two_distinct": disc5 != 0}


if __name__ == "__main__":
    import json
    print(json.dumps(c04_splitting(), indent=1))
    print(json.dumps(survivor_higgs_report(), indent=1))
