"""An exact support bracket for the scalar absorptive relaxation of midpoint B2."""

from functools import cache
from math import comb

from exact import P, Poly, Q, bernstein, bisect, jacobi

# Q_transfer = M/2. Integrate p(1-p^2)^2 dp in y=p^2.
EPS = Q(1, 100)


def weight_moment(k, eps=EPS):
    primitive = ((1 - P)**2 * P**k / 2).integral()
    return primitive(1) - primitive(eps**2)


@cache
def projected_polynomial(spin, degree):
    """Integrate the degree-limited propagator series against the exact angular kernel."""
    angular = jacobi(spin, 0)(P / 4)
    denominator = Poly([Q(comb(k + 2, 2), 8**k) for k in range(degree + 1)])
    kernel = angular * denominator
    return P * Poly([value * weight_moment(k) for k, value in enumerate(kernel)])


def series_remainder(degree):
    z = Q(1, 8)
    return 1 / (1 - z)**3 - sum((comb(k + 2, 2) * z**k for k in range(degree + 1)), Q(0))


@cache
def cells(coefficients, depth):
    if depth == 0:
        return (coefficients,)
    left, right = bisect(coefficients)
    return cells(tuple(left), depth - 1) + cells(tuple(right), depth - 1)


def spin_support(spin, degree, nodes):
    """Primal step choice and dual pointwise majorant for the exact support."""
    polynomial = projected_polynomial(spin, degree)
    error = series_remainder(degree) * weight_moment(0)
    lower = upper = Q(0)
    active_cells = []
    # Each cell uses a constant admissible rho=0 or 1. The upper bound uses
    # integral of the polynomial on sign-pure cells and its Bernstein hull elsewhere.
    for i, coefficients in enumerate(cells(tuple(bernstein(polynomial)), nodes.bit_length() - 1)):
        integral = sum(coefficients, Q(0)) / len(coefficients) / nodes
        if integral > 0:
            active_cells.append(i)
            lower += max(Q(0), integral - error / nodes)
            if integral <= error / nodes:
                active_cells.pop()
        if min(coefficients) >= 0:
            upper += integral
        elif max(coefficients) > 0:
            upper += max(coefficients) / nodes
    return 64 * (2*spin + 1) * lower, 64 * (2*spin + 1) * (upper + error), active_cells


def sweep(spins, degrees, grids):
    rows = []
    for degree in degrees:
        for nodes in grids:
            lower = upper = Q(0)
            active = {}
            for spin in range(max(spins) + 1):
                if spin % 2 == 0:
                    lo, hi, selected = spin_support(spin, degree, nodes)
                    lower += lo
                    upper += hi
                    active[str(spin)] = selected
                if spin in spins:
                    rows.append({"spin_cap": spin, "degree": degree, "energy_cells": nodes,
                                 "lower": str(lower), "upper": str(upper),
                                 "gap": str(upper - lower), "primal_cells": dict(active)})
    return rows
