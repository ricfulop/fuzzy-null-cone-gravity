"""Characteristic-zero smoothness at the marked point and jet generation."""
from itertools import combinations, product
from math import prod

from sympy import groebner, symbols

from flux import base_data, chamber, polynomial_support
from toric import det, dot


def jet_minor(base):
    rays, _, _, _ = base_data(base)
    # Check that monomial sections generate values and three first derivatives
    # at the dense-torus identity (the constant monomial supplies the value).
    candidates = [m for m in product(range(-1, 2), repeat=3)
                  if m != (0, 0, 0) and all(dot(m, v) >= -1 for v in rays.values())]
    return next(rows for rows in combinations(candidates, 3) if abs(det(rows)) == 1)


def point_jacobian():
    rays, cones = chamber()
    support = polynomial_support((3, 10))
    coordinates = dict(zip(rays, symbols(" ".join(rays)), strict=True))
    z = symbols("z")
    w2 = coordinates["e0"] * coordinates["e1"]
    w3 = prod(coordinates[f] for f in ("f0", "f1", "f2"))
    coefficients = {
        1: w2 + 2*w3 + 3*z, 2: 2, 5: 2*w2 + 3*w3 + 5*z,
        6: 5*w2 + 7*w3 + 11*z, 7: 3, 8: 5, 9: 7,
    }
    polynomial = sum(coefficients[i] * prod(coordinates[j]**e for j,e in powers.items())
                     for i,powers in support.items())
    unit_labels = []
    strata = []
    for cone in cones:
        units = [i for i, exponents in support.items() if all(not exponents[j] for j in cone)]
        assert units
        unit_labels.append(units)
        chart = polynomial.subs({coordinates[j]: 1 for j in rays.keys() - set(cone)})
        variables = [coordinates[j] for j in cone] + [z]
        jac = [chart, *(chart.diff(a) for a in variables)]
        for e, f in product(set(cone) & {"e0", "e1"}, set(cone) & {"f0", "f1", "f2"}):
            cut = {coordinates[e], coordinates[f], z}
            assert list(groebner([g.subs(dict.fromkeys(cut, 0)) for g in jac],
                                 *[v for v in variables if v not in cut], domain="QQ")) == [1]
            strata.append({"cone": cone, "cut": sorted(map(str, cut))})
    return {"relative_charts": len(cones), "p_strata_checked_over_Q": sorted(
        strata, key=lambda s:(s["cone"],s["cut"])), "unit_monomials": unit_labels}
