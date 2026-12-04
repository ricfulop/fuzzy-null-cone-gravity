"""Projected X18E extension with an explicitly displaced oscillator port leg."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import sqrt

import numpy as np
from sympy import Rational, sqrt as exact_sqrt
from sympy.physics.wigner import wigner_3j, wigner_6j

from racah import signed_sqrt, w3j000_sq, w6j_sq


@cache
def coefficient(rank, probe, scalar, shear):
    angular = wigner_3j(scalar, probe, shear, 0, 0, 0)
    if not angular or min(rank - 1 - scalar, rank - 1 - shear) < 0:
        return 0.0
    small, large = Rational(rank - 3, 2), Rational(rank + 1, 2)
    upper = exact_sqrt(rank - 2) * wigner_6j(scalar, probe, shear, large, small, small)
    lower = exact_sqrt(rank + 2) * wigner_6j(scalar, probe, shear, small, large, large)
    return abs(float(angular * exact_sqrt((2*probe+1)*(2*scalar+1)*(2*shear+1))
                     * (upper + lower) / 2))


def independent_coefficient(rank, probe, scalar, shear):
    s, l = rank - 3, rank + 1
    j, p, k = 2*scalar, 2*probe, 2*shear
    ang = signed_sqrt(*w3j000_sq(scalar, probe, shear))
    a = signed_sqrt(*w6j_sq(j, p, k, l, s, s))
    b = signed_sqrt(*w6j_sq(j, p, k, s, l, l))
    return abs(float(ang) * sqrt((p+1)*(j+1)*(k+1))
               * (sqrt(rank-2)*float(a) + sqrt(rank+2)*float(b)) / 2)


def cost(j, k, scalar):
    angular = j * (j+1) if scalar else (j-1) * (j+2)
    return k + Fraction(angular, 2*k)


def modes(rank, budget, scalar):
    return [(j, k, cost(j, k, scalar)) for j in range(2, rank)
            for k in range(1, budget + 1) if cost(j, k, scalar) <= budget]


def make_bath(rank, budget, ell):
    """D, V and F/g in the retained, complete stated occupation layers."""
    f = modes(rank, budget, True)
    shear = modes(rank, budget, False)
    probe_energy = cost(ell, 1, False)
    probe = shear.index((ell, 1, probe_energy))
    energies = {}
    for n_f in range(4):
        for fs in combinations_with_replacement(range(len(f)), n_f):
            ef = sum((f[i][2] for i in fs), start=Fraction())
            if ef > budget:
                continue
            energies[fs, -1] = ef
            if n_f <= 2:
                for i, (_, _, ez) in enumerate(shear):
                    if ef + ez <= budget:
                        energies[fs, i] = ef + ez
    basis = list(energies)
    index = {state: i for i, state in enumerate(basis)}
    h = np.zeros((len(basis), len(basis)))
    force = np.zeros_like(h)
    scale = sqrt(float(probe_energy) / 2)
    vertices = []
    for a, (j_f, k_f, e_f) in enumerate(f):
        for b, (j_z, k_z, e_z) in enumerate(shear):
            angular = coefficient(rank, ell, j_f, j_z)
            if angular > 1e-12:
                radial = sqrt(float(k_f*k_z / (e_f*e_z)))
                vertices.append((a, b, angular*radial))

    def add(matrix, initial, final, amplitude):
        col = index.get(final)
        if col is not None:
            matrix[initial, col] += amplitude
            matrix[col, initial] += amplitude

    for i, (fs, z) in enumerate(basis):
        population = Counter(fs)
        if z == probe:
            for a, b, v in vertices:
                new = tuple(sorted((*fs, a)))
                strength = v * sqrt(1 + population[a])
                add(h, i, (new, b), strength)
                if b == probe:
                    add(force, i, (new, -1), scale*strength)
        elif z == -1 and len(fs) <= 1:
            for a, b, v in vertices:
                new = tuple(sorted((*fs, a)))
                add(force, i, (new, b), scale*v*sqrt(1 + population[a]))

    return np.array(list(energies.values()), dtype=float), h, force


def eigensystem(d, v, force, g):
    if g == 0:
        order = np.argsort(d, kind="stable")
        return d[order], force[np.ix_(order, order)]
    # Scalar-only states have no cubic dynamics. The one-shear block is small.
    spectrum, vectors = np.linalg.eigh(np.diag(d) + g*v)
    return spectrum, vectors.T @ force @ vectors


def transitions(spectrum, operator):
    low, high = np.triu_indices(len(spectrum), k=1)
    strength = operator[low, high]**2
    gap = spectrum[high] - spectrum[low]
    # Ignore roundoff matrix-element ghosts for the distinct-atom catalogue only.
    keep = strength > 1e-26
    return low[keep], gap[keep], strength[keep]


def thermal_measure(spectrum, directions, beta):
    """Return positive atoms and the total omitted coalescing impedance weight."""
    low, gap, strength = directions
    p = np.exp(-beta*(spectrum-spectrum[0]))
    partition = p.sum()
    p /= partition
    occupied = gap > 1e-12
    delta = gap[occupied]
    w = p[low[occupied]] * (-np.expm1(-beta*delta)) * strength[occupied]
    keep = w > 0.0
    return (delta[keep], w[keep],
            float(np.sum(beta*p[low[~occupied]]*strength[~occupied])),
            float(1 / partition))
