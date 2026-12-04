"""Exact point-fibre surface and an independent intersection cross-check."""
from fractions import Fraction
from math import prod

from sympy import Matrix, Poly, groebner, symbols

from fan import cox_terms, evaluate_terms
from tuning import POINT, NEEDED


def geometric_certificate(member):
    a,b,c,d = xyz = symbols("a b c d")
    point = dict(zip(xyz, POINT))
    exceptional = {"e1", "f1"}
    remaining_terms = tuple(i for i, term in cox_terms(True) if exceptional.isdisjoint(term))
    assert remaining_terms == NEEDED
    vanishing = {f"d{k}": evaluate_terms(member["coefficients"][str(k)], POINT) for k in remaining_terms}
    vanishing |= {k: evaluate_terms(member[k], POINT) for k in ("W2", "W3")}
    assert not any(vanishing.values())

    w2 = evaluate_terms(member["W2"], xyz)
    w3 = evaluate_terms(member["W3"], xyz)
    d6, d7 = (evaluate_terms(member["coefficients"][str(i)], xyz) for i in remaining_terms)
    gradients = [[f.diff(k).subs(point) for k in (a,b,d)] for f in (w3,w2,d6,d7)]
    transverse_stacks = Matrix(gradients[:2]).rank() == 2
    transverse_d6_d7 = int(Matrix([gradients[i] for i in (0,2,3)]).det())
    assert transverse_stacks and transverse_d6_d7
    return {
        "point": list(POINT), "zero": sorted(exceptional),
        "vanishing_values": vanishing, "transverse_stacks_at_point": transverse_stacks,
        "det_dW3_dd6_dd7_on_c1": transverse_d6_d7,
    }


def local_intersections(chow):
    """Reduce on the quotient fan surface, without ambient top intersections."""
    star = {tuple(k for k in cone if k not in "abcd" and k not in ("e1","f1"))
            for cone in chow.cones if {"e1","f1"} <= set(cone)}
    d = chow.d
    assert star == {("e0","f0"), ("e0","y"), ("f0","f2"), ("f2","y")}
    # u=E0=F2 and w=F0=Y. The two pairs of opposite rays are non-adjacent.
    u,w = symbols("u w")
    substitutions = dict.fromkeys(d.values(), 0)
    substitutions.update({d["e0"]:u, d["e1"]:-u, d["f0"]:w, d["f1"]:-u-w,
                          d["f2"]:u, d["y"]:w})
    for j in range(chow.dim):
        relation = sum(d[k]*chow.rays[k][j] for k in chow.names)
        assert relation.subs(substitutions, simultaneous=True) == 0
    reduction = groebner([u**2,w**2], u,w, domain="QQ")

    def local_degree(poly):
        restricted = poly.subs(substitutions, simultaneous=True).expand()
        remainder = reduction.reduce(restricted)[1]
        return Fraction(Poly(remainder,u,w).coeff_monomial(u*w))

    g, c2 = (local_degree(poly) for poly in (chow.published,chow.c2))
    mark = g+c2/2
    assert (4*mark).denominator == 1
    germ = {"surface": "P1 x P1", "relative_star": sorted(map(list,star)),
            "G": str(g), "c2": str(c2), "x": str(mark),
            "four_x_pairing": int(4*mark), "marked_functional_mod4": int(4*mark) % 4}
    surface = chow.h**3 * prod(d[k] for k in ("e1","f1"))
    assert chow.pair(surface) == {k:germ[k] for k in ("G","c2","x")}
    return germ
