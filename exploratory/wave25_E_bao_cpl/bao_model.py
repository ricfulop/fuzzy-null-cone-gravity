"""Flat CPL background and DESI DR2 BAO predictions for the E-BAO gate.

Every convention here is frozen in design_gate.json (model, observables and
neutrino_radiation). This module evaluates them and chooses no value.
"""

import functools
import sys

sys.dont_write_bytecode = True

import numpy as np

C_OVER_100_MPC = 2997.92458  # design_gate.json observables.c_over_100_mpc
GL_ORDER = 48  # Gauss-Legendre nodes per redshift for I_c(z); test_gate.py checks convergence


@functools.lru_cache(maxsize=None)
def _gauss_legendre(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes.setflags(write=False)
    weights.setflags(write=False)
    return nodes, weights


def omega_r(h, omega_gamma_h2, n_eff, neutrino_energy_factor):
    """Radiation density parameter omega_gamma_h2 (1 + 0.2271 N_eff) / h^2 (design_gate.json model.Omega_r)."""
    return omega_gamma_h2 * (1.0 + neutrino_energy_factor * n_eff) / (h * h)


def e_of_z(z, omega_m, orr, w0, wa):
    """E(z) of flat CPL, normalised to E(0) = 1 (amendment A02).

    E^2 = Om (1+z)^3 + Or (1+z)^4 + Ode (1+z)^(3 (1+w0+wa)) exp(-3 wa z/(1+z)), Ode = 1 - Om - Or.
    This is the a-form of design_gate.json model.E_of_a_squared with 1 - a = z/(1+z).
    """
    z = np.asarray(z, dtype=float)
    opz = 1.0 + z
    ode = 1.0 - omega_m - orr
    e2 = (
        omega_m * opz**3
        + orr * opz**4
        + ode * opz ** (3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * z / opz)
    )
    return np.sqrt(e2)


def comoving_integral(z, omega_m, orr, w0, wa, order=GL_ORDER):
    """I_c(z) = integral from 0 to z of dz'/E(z'), one Gauss-Legendre rule on [0, z] per redshift."""
    nodes, weights = _gauss_legendre(order)
    zs = np.atleast_1d(np.asarray(z, dtype=float))
    values = [
        0.5 * zi * np.sum(weights / e_of_z(0.5 * zi * (nodes + 1.0), omega_m, orr, w0, wa))
        for zi in zs
    ]
    return np.array(values, dtype=float)


def bao_vector(rows, omega_m, p_mpc, orr, w0=-1.0, wa=0.0):
    """Predictions for rows of (z, value, label), in the row order of the DR2 mean file.

    p_mpc is P = h r_d in Mpc, sampled directly in the BAO-only variant. The observables
    follow design_gate.json observables with h r_d replaced by P.
    """
    zs = np.array([row[0] for row in rows], dtype=float)
    ic = comoving_integral(zs, omega_m, orr, w0, wa)
    ez = e_of_z(zs, omega_m, orr, w0, wa)
    out = np.empty(len(rows), dtype=float)
    for k, row in enumerate(rows):
        label = row[2]
        if label == "DM_over_rs":
            out[k] = C_OVER_100_MPC * ic[k] / p_mpc
        elif label == "DH_over_rs":
            out[k] = C_OVER_100_MPC / (ez[k] * p_mpc)
        elif label == "DV_over_rs":
            out[k] = (C_OVER_100_MPC / p_mpc) * (zs[k] * ic[k] ** 2 / ez[k]) ** (1.0 / 3.0)
        else:
            raise ValueError("unknown BAO observable: " + label)
    return out


def inverse_covariance(cov):
    """Inverse of the DR2 covariance. G0 has already checked that it is symmetric and positive definite."""
    inverse = np.linalg.inv(np.asarray(cov, dtype=float))
    return 0.5 * (inverse + inverse.T)


def chi2(model, data, cov_inv):
    residual = np.asarray(model, dtype=float) - np.asarray(data, dtype=float)
    return float(residual @ cov_inv @ residual)
