"""Numerical diagnostics for the exact crossing-symmetric scalar control."""

from fractions import Fraction

import numpy as np
from numpy.polynomial.legendre import leggauss, legval

ALPHA = 3 / 4
COUPLING = Fraction(1, 32)
SPINS = (0, 2, 4, 6)


def partial_waves(energies, order):
    """Eigenamplitudes F_J at energies in s/M_P^2; Legendre normalization."""
    points, weights = leggauss(order)
    y, wy = (points + 1) / 2, weights / 2
    z = 1 - y**4
    s = np.asarray(energies).reshape(-1, 1)
    t, u = -s * y**4 / 2, -s * (1 + z) / 2
    angular = (s*s + t*t + u*u) / ((1 + (-t)**ALPHA) * (1 + (-u)**ALPHA))
    projections = np.column_stack([
        angular @ (4 * y**3 * wy * legval(z, [0]*j + [1])) for j in SPINS
    ])
    upper_cut = 1 / (1 + s**ALPHA * np.exp(-1j * np.pi * ALPHA))
    return float(COUPLING) * upper_cut * projections


def below_planck_weight(order):
    points, weights = leggauss(order)
    x, wx = (points + 1) / 2, weights / 2
    spin4 = partial_waves(x**4, order)[:, SPINS.index(4)]
    return float(np.dot(4 * x**3 * wx, spin4.imag))


def continuum_results():
    energies = np.geomspace(0.01, 10, 61)
    waves = partial_waves(energies, 64)
    refined = partial_waves(energies, 128)
    margin = refined.imag - abs(refined)**2
    if not np.all(margin > 0):
        raise ArithmeticError("Positive unitarity margin failed in diagnostic.")
    approximate = below_planck_weight(128)
    difference = abs(approximate - below_planck_weight(64))
    if difference >= 1e-12 or np.max(abs(waves - refined)) >= 1e-12:
        raise ArithmeticError("Quadrature convergence check failed.")
    return {
        "spin4_weight_below_planck": format(approximate, ".12g"),
        "quadrature_order_difference": format(difference, ".4g"),
        "min_sampled_unitarity_margin": format(np.min(margin), ".10g"),
        "coupling": str(COUPLING),
        "small_s_F0_over_s_squared": str(COUPLING * Fraction(5, 3)),
        "small_s_F2_over_s_squared": str(COUPLING / 15),
        "einstein_residue_target": "1",
        "einstein_residue_control": "0",
        "restricted_farkas": {"y": "-1", "yT_A": "0", "yT_b": "-1"},
        "physical_helicity_match_residual": None,
        "spectra": {
            "s": [format(s, ".12g") for s in energies],
            **{str(j): [format(v, ".12g") for v in refined[:, i].imag]
               for i, j in enumerate(SPINS)},
        },
    }
