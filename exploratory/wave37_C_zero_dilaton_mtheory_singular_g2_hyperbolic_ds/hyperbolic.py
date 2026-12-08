"""Universal volume potential and fixed-flux radial constraint of 2104.13380v3."""
from fractions import Fraction as F

import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import brentq
from scipy.constants import hbar, c, parsec, electron_volt

ELL = 221.0
FLUX_OVER_V7 = 2e15
FIG4_GROUND = -9.54243e-6
FIG4_EXCITED = [0.00486641, 0.00920414, 0.0133854]
A, B, D = F(1), F(17, 6), F(2)


def potential(x, b=float(B), d=float(D)):
    return x**-9 - b * x**-18 + d * x**-21


def stationary_polynomial(x, b=float(B), d=float(D)):
    return -9 * x**12 + 18 * b * x**3 - 21 * d


def radial_operator(n, rc0):
    # Equation (5.37) gives R_c ∝ cosh(3t)^(1/3), R R_c^5 ∝ sinh(6t),
    # with t = (y_DF - y)/ell. Work from the filled end t=0 outward.
    length = ELL / 2
    width = length / n
    cell_t = (np.arange(n) + 0.5) * width / ELL
    face_t = np.arange(1, n) * width / ELL
    rc = rc0 * (np.cosh(3 * cell_t) / np.cosh(1.5)) ** (1 / 3)
    # Exact cell-averaged density and face density for the finite-volume operator.
    weight = np.sinh(6 * cell_t) * np.sinh(3 * width / ELL) / (3 * width / ELL)
    conductance = np.sinh(6 * face_t) / width**2
    diagonal = (np.r_[0, conductance] + np.r_[conductance, 0]) / weight
    off = -conductance / np.sqrt(weight[1:] * weight[:-1])
    casimir = rc**-11 / 3
    flux2 = FLUX_OVER_V7**2 / ELL**14
    diagonal += -14 / ELL**2 - flux2 / 6 + casimir
    return weight, diagonal, off, casimir, rc, width


def eigenvalues(n, rc0, strength=1):
    _, diag, off, casimir, _, _ = radial_operator(n, rc0)
    return eigh_tridiagonal(diag + (strength - 1) * casimir, off,
                            eigvals_only=True, select="i", select_range=(0, 3),
                            tol=1e-13)


def patch(n, rc0):
    weight, diag, off, casimir, rc, width = radial_operator(n, rc0)
    eig, basis = eigh_tridiagonal(diag, off)
    u0 = basis[:, 0]
    mix = basis[:, 1:].T @ (casimir * u0)
    predicted = 2 * np.sum(mix**2 / (eig[1:] - eig[0]))
    h = 0.001
    measured = -(eigenvalues(n, rc0, 1+h)[0] + eigenvalues(n, rc0, 1-h)[0]
                 - 2 * eig[0]) / h**2
    # Solve (3.7) exactly on this mesh at fixed (unwarped fiducial) F7,
    # normalizing the mean of u over the patch to one. Then evaluate (3.4).
    bands = np.array([np.r_[0, off], diag, np.r_[off, 0]])
    source = np.sqrt(weight)
    v = solve_banded((1, 1), bands, source)
    curvature = -6 * np.sum(weight) / (source @ v)
    u = -curvature * v / (6 * source)
    residual = diag * (source * u) + np.r_[0, off * source[:-1] * u[:-1]]
    residual += np.r_[off * source[1:] * u[1:], 0]
    energy_per_inverse_G = -3 * ((source * u) @ residual) / (2 * np.sum(weight))
    log_u_gradient = np.gradient(np.log(u), width)
    locality = np.max(np.abs(log_u_gradient) * rc**2 / ELL)
    record = {
        "cells": n,
        "first_four_radial_constraint_eigenvalues": eig[:4].tolist(),
        "warp_response_spectral": float(predicted),
        "warp_response_finite_difference": float(measured),
        "warp_min_mean_max": [float(np.min(u)), float(weight @ u / np.sum(weight)), float(np.max(u))],
        "C_l11_squared": float(curvature),
        "C_ell_squared": float(curvature * ELL**2),
        "V_over_inverse_G_in_l11_units": float(energy_per_inverse_G),
        "constraint_max_absolute_residual": float(np.max(np.abs(residual + source * curvature / 6))),
        "max_radial_locality_ratio_eq_5_46": float(locality),
        "lambda0_ell_squared": float(eig[0] * ELL**2),
    }
    if n == 1024:
        record["profile_y_over_ell_from_filled_end"] = ((np.arange(n)[::8]+0.5)*width/ELL).tolist()
        record["profile_warp_mean_one"] = u[::8].tolist()
    return record


def replay():
    rc0 = brentq(lambda r: eigenvalues(1024, r)[0] - FIG4_GROUND, 1.5, 2.3,
                 xtol=2e-12)
    rc_min = rc0 / np.cosh(1.5)**(1 / 3)
    with_patch = [patch(n, rc0) for n in [256, 512, 1024]]
    # Planck base LCDM central values. Compare a single alpha=1 Yukawa mode.
    h0_eV = 67.4e3 / (1e6 * parsec) * hbar / electron_volt
    hubble_lambda = h0_eV * np.sqrt(0.685)
    rho = 3 * (2.435e27 * hubble_lambda)**2
    yukawa_mass = hbar * c / (38.6e-6 * electron_volt)
    ratios = []
    for radius in (rc_min, 2, 3, 5, 10):
        ratios.append({"Rc_over_l11": float(radius), "short_scale_loop_power": float(radius**-9),
                       "R4_if_short_scale_has_curvature": float(radius**-6)})
    x_max = brentq(stationary_polynomial, 1.0001, 1.3)
    return {
        "volume": {
            "coefficients_exact": [str(A), str(B), str(D)],
            "minimum_x_exact": "1",
            "minimum_v_exact": str(A-B+D),
            "minimum_log_radius_Hessian_exact": "45",
            "minimum_canonical_m2_normalized_exact": "10/7",
            "barrier_x": x_max,
            "barrier_v": potential(x_max),
            "positive_minimum_flux_ratio": ["9/7", "3"],
        },
        "radial_patch": {
            "ell_over_l11": ELL, "N7_over_v7_fiducial": FLUX_OVER_V7,
            "Rc0_calibrated_to_one_eigenvalue": rc0,
            "Rc_at_filled_end_over_l11": rc_min,
            "published_ground_target": FIG4_GROUND,
            "held_out_published_excited_radial_modes": FIG4_EXCITED,
            "held_out_excited_relative_errors": [
                abs(actual / published - 1) for actual, published in zip(
                    with_patch[-1]["first_four_radial_constraint_eigenvalues"][1:], FIG4_EXCITED)],
            "rescaling_factor_to_Rc_at_filled_end_equal_five": (5 / rc_min)**(11/2),
            "mesh_sequence": with_patch,
        },
        "control_and_scales": {
            "Rc_conditional_power_counts": ratios,
            "smooth_R4_power_ell_11_over_ell_to_six_at_patch": ELL**-6,
            "H_Lambda_eV": float(hubble_lambda),
            "rho_Lambda_to_one_fourth_eV": float(rho**0.25),
            "alpha_one_Yukawa_mass_lower_eV": float(yukawa_mass),
            "H_Lambda_squared_over_alpha_one_mass_lower_squared": float((hubble_lambda / yukawa_mass)**2),
        },
    }
