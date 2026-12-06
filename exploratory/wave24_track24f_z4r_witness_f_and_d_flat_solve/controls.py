"""Reachable pass, generic obstruction and a small-residual trap."""
from fractions import Fraction as Q

import sympy as sp

from solver import inclusion
from verdict import variant


def run():
    r = Q(1, 100)
    identity = [[(Q(1), Q(0)), (Q(0), Q(0))], [(Q(0), Q(0)), (Q(1, 2), Q(0))]]
    draws, bounds = [], []
    for a in (Q(1), Q(3, 2), Q(2)):
        # W=P(X-a), with X neutral and Z of charge +1. Fix arg Z=0; D=Z^2-1.
        polynomials = [{(1,0): (Q(1),Q(0)), (0,0):(-a,Q(0))},
                       {(0,2): (Q(1),Q(0)), (0,0):(Q(-1),Q(0))}]
        center = [(a,Q(0)), (Q(1),Q(0))]
        shift, lip, passed = inclusion(polynomials, center, [0,1], identity, r)
        assert passed and shift == 0 and lip == r
        bounds.append({"center": str(a), "radius": str(r), "shift": str(shift), "q": str(lip)})
        # Rank flags in this control exercise the rubric's synthetic mass minors diag(1).
        draws.append({k:"PASS" for k in ("interval","support","D","hypercharge","doublets","triplets")})
    positive = variant({"draws": draws}, required_draws=3)

    x = sp.Symbol("x")
    negative_basis = sp.groebner([x - 2, x - 3], x, domain=sp.QQ).exprs
    assert negative_basis == [1]
    negative = variant({"draws": [], "exact_elimination": "PASS", "genericity": "PASS"})

    # x^2 + epsilon has tiny residual at real x=0 but that center fails inclusion.
    # Use the two incompatible equations (x-a, x-b) scaled to have tiny residual at
    # every bounded x, so the full system has no root even over C.
    epsilon = Q(1, 10**12)
    trapped = [{(1,): (epsilon, Q(0)), (0,): (-2*epsilon, Q(0))},
               {(1,): (epsilon, Q(0)), (0,): (-3*epsilon, Q(0))}]
    assert len(trapped) != 1  # exact verifier requires a square reduced system
    _, _, passes_bad_square_slice = inclusion(trapped[:1], [(Q(5,2), Q(0))], [0],
                                              [[(1/epsilon, Q(0))]], r)
    rejected = not passes_bad_square_slice and abs(epsilon/2) < Q(1,10**8)
    return {"positive":positive,"positive_boxes":bounds,"negative":negative,
            "negative_basis":[str(g) for g in negative_basis],
            "negative_genericity":"a-b != 0 is Zariski open",
            "residual_trap_rejected":rejected,"residual_trap_residual":str(epsilon/2)}
