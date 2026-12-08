"""Centered foil geometry from Lee's thesis, with the azimuthal tower response."""

from math import ceil, exp, sqrt

import numpy as np
from scipy.special import jv, roots_legendre

# Lee thesis Tables 4.1 and 4.3, foils 1 and 2. All lengths are in mm.
# 54ω uses the third harmonic of the 18-fold pattern.
ANNULI = {
    18: ((23.5057, 25.9996, 0.05293), (23.5052, 25.9983, 0.05413)),
    54: ((23.5057, 25.9996, 0.05293), (23.5052, 25.9983, 0.05413)),
    120: ((13.0049, 22.9983, 0.05288), (13.0032, 22.9971, 0.05434)),
}
# Table 11.4, +/- fixed-range profile and central absolute-strength bound.
PUBLISHED_PROFILES = {
    5: (1.18e7, -1.63e6, 8.45e6),
    10: (3.99e3, -520, 3.09e3),
    28: (4.51, -0.886, 3.73),
    32: (2.56, -0.507, 2.08),
}


def radial_hankel(wavenumbers, harmonic, lower, upper):
    values = []
    for start in range(0, len(wavenumbers), 128):
        k = wavenumbers[start:start+128]
        n_radial = ceil((k[-1] * (upper - lower) + 45) / 2)
        x, weights = roots_legendre(n_radial)
        span = (upper - lower) / 2
        r = (upper + lower) / 2 + span * x
        values.append(np.sum(jv(harmonic, k[:, None] * r) * (span * weights * r), axis=1))
    return np.concatenate(values)


def centered_response(harmonic, separation_um, masses_inv_mm, *,
                      k_max=440, k_step=0.25, order=5):
    """Return unit-strength Yukawa torque / Newtonian torque for each pole."""
    separation = separation_um / 1000
    foils = ANNULI[harmonic]
    x, w = roots_legendre(order)
    bins = np.arange(k_step/2, k_max, k_step)
    k = (bins[:, None] + x * k_step/2).ravel()
    weights = np.tile(w * k_step / 2, len(bins))
    hankel = [radial_hankel(k, harmonic, lower, upper) for lower, upper, _ in foils]
    radial_weight = hankel[0] * hankel[1] * k * weights

    def transform(mass):
        alpha = np.hypot(k, mass)
        thickness = np.prod([-np.expm1(-alpha * foil[2]) for foil in foils], axis=0)
        return float(np.sum(radial_weight * np.exp(-separation * alpha) * thickness / alpha**3))

    newton = transform(0)
    responses = [transform(mass) / newton for mass in masses_inv_mm]
    area_product = np.prod([(upper**2 - lower**2) / 2 for lower, upper, _ in foils])
    # Finite k truncation. Use the slope lower bound for hypot(k, mass)
    # on k >= k_max and the uniform |J_m| <= 1 bound.
    def k_tail(mass):
        alpha = sqrt(k_max**2 + mass**2)
        return float(area_product * exp(-separation * alpha) * alpha / (separation * k_max**3))

    newton_tail = k_tail(0)
    errors = [(k_tail(mass) + abs(response) * newton_tail) / (newton - newton_tail)
              for mass, response in zip(masses_inv_mm, responses)]
    return responses, errors, float(area_product / (newton - newton_tail))


def nominal_tower():
    radius_mm = 0.005
    separation = 0.052
    last = 8
    masses = [n / radius_mm for n in range(1, last + 1)]
    q = exp(-separation / (sqrt(2) * radius_mm))
    rows = {}
    for harmonic in ANNULI:
        ratios, k_errors, normalized_area = centered_response(harmonic, 52, masses)
        checked, _, _ = centered_response(harmonic, 52, masses, k_step=0.5, order=7)
        tower_tail = normalized_area * 2 / separation**2 * (radius_mm / (last+1))**3
        tower_tail *= q**(last+1) / (1-q)
        rows[str(harmonic)] = {
            "spin2_first_over_newton": (8/3) * ratios[0],
            "spin2_tower_over_newton": (8/3) * sum(ratios),
            "projected_k_tail_bound": (8/3) * sum(k_errors),
            "tower_tail_bound": (8/3) * tower_tail,
            "quadrature_refinement_difference": (8/3) * abs(sum(ratios) - sum(checked)),
        }
    return rows
