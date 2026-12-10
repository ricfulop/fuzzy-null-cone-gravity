"""W50 extended SM48 criterion from W49 E1, extracted for serial replay."""

from functools import cache
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import eval_jacobi, gammaln

from phase_source import cinf_kernel as ck

MP_GEV = 2.43536e18
CHANNELS = ("hh_pp", "gg_pm", "psipsi_pm", "scalar")
V = np.array([0.0, math.sqrt(144 / 120), -math.sqrt(144 / 120), math.sqrt(4 / 120)])
OUTER = np.outer(V, V)
OPTICAL_WEIGHT = float(V @ V) + 53 / 30
MASS_SCAN = np.geomspace(1e-4, 1.0, 64)


@cache
def c2_numeric_all(n_max):
    """W49 strip quadrature of the spin-2 coefficients."""
    gx, gw = np.polynomial.legendre.leggauss(16)
    out = np.zeros(n_max + 1)
    for n in range(1, n_max + 1):
        ks = list(range(n)) if n <= 80 else list(range(60)) + list(range(n - 12, n))
        a = np.array(ks, dtype=float)[:, None] / n
        theta = (a + (gx[None, :] + 1.0) / (2.0 * n)).ravel()
        weights = np.tile(gw / (2.0 * n), len(ks))
        x = n * theta
        log_beta = gammaln(n - x) + gammaln(x) - gammaln(n + 1.0) - math.log(math.pi)
        s = np.exp(log_beta) * np.sin(math.pi * x)
        d = (1.0 - theta) * eval_jacobi(1, 0, 2, 1.0 - 2.0 * theta)
        out[n] = 2.0 * float(np.sum(weights * d * (1.0 - theta)**4 * s * s))
    return out


def tau_values(alpha, levels, coefficients):
    """Batch the W50 spectral sums using the shared Stieltjes transform."""
    n = np.arange(1, levels[-1] + 1)
    y = alpha / n
    weights = n * coefficients[n]
    real = np.cumsum(weights * ck.S_uv_inf(y).real)
    imag = np.cumsum(weights * ck.rho_inf(y))
    return [
        complex(-alpha / (8 * math.pi) + 1.25 / math.pi * alpha**2 * real[k-1],
                1.25 * alpha**2 * imag[k-1])
        for k in levels
    ]


def solve_root(tau, wave_coefficients):
    """First sampled loss of positivity of the unchanged scaled optical matrix."""
    def criterion(mass):
        x = mass**2
        opt = OPTICAL_WEIGHT * (x * tau.real)**2
        matrix = (x * tau + 1j * opt) * OUTER
        matrix[np.diag_indices_from(matrix)] += x * wave_coefficients[:, 0] + x**2 * wave_coefficients[:, 1]
        return float(np.linalg.eigvalsh(ck.W.unitarity(matrix) / x**2)[0])

    low = MASS_SCAN[0]
    if criterion(low) <= 0:
        return {"mass_gev": None, "status": "nonpositive_at_scan_floor"}
    for high in MASS_SCAN[1:]:
        if criterion(high) < 0:
            mass = brentq(criterion, low, high, xtol=2e-15)
            return {
                "mass_gev": mass * MP_GEV,
                "bracket_mass_over_mp": [float(low), float(high)],
                "criterion_at_root": criterion(mass),
                "lower_sign": criterion(mass * (1 - 1e-6)) > 0,
                "upper_sign": criterion(mass * (1 + 1e-6)) < 0,
                "status": "bracketed",
            }
        low = high
    return {"mass_gev": None, "status": "no_sign_change"}


def root_row(alpha, levels, coefficients):
    tau = tau_values(alpha, levels, coefficients)
    cols = ck.waves_cinf(alpha, level=1, limit=12, include_scalar=True)
    waves = np.asarray([cols[ch][4] for ch in CHANNELS])
    roots = [solve_root(value, waves) for value in tau]
    return {"alpha": alpha, "levels": list(levels),
            "tau": [[t.real, t.imag] for t in tau], "roots": roots}
