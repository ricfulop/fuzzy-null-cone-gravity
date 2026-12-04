"""Evaluate illustrative principles on three spin-minus-two channels."""

import math

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar

from exterior import horizons, scattering

CHANNELS = [(2, 2), (2, 1), (3, 3)]
BOX_WIDTH = 4.


def reflectivity(z):
    return (1 - z) / (1 + z)


def box_impedance(x, gamma=1., width=BOX_WIDTH):
    # All probes are strictly inside the support.
    return gamma * (1 + 1j / math.pi * np.log((width + x) / (width - x)))


def area_reflection(z, spacing):
    nu = np.arange(-4, 5) * spacing
    width = spacing / 60
    shift = -1j * (np.asarray(z)[..., None] - nu)
    return np.prod(shift / (width + shift), axis=-1)


def evaluate(bank, grid_read):
    cases = {}
    for name, remnant in bank["remnants"].items():
        spin, kappa = remnant["a"], remnant["kappa"]
        outer = horizons(spin)[0]
        channels = cases[name] = {}
        for ell, m in CHANNELS:
            stop = spin * m / (2 * outer)
            if (ell, m) == (2, 2):
                rows = grid_read(remnant["exterior_grid"])["rows"]
                nodes = np.array([row["omega"] for row in rows if row["k"] < 0])
                gb = np.array([row["greybody"] for row in rows if row["k"] < 0])
                residual = max(abs(row["cons_bh"]) for row in rows)
                validation_points = []
            else:
                # Enforce the exact endpoint limits separately.
                nodes = np.linspace(0., stop, 82)[1:-1]
                scattering_rows = [scattering(spin, f, ell=ell, m=m) for f in nodes]
                gb = np.array([row["greybody"] for row in scattering_rows])
                residual = max(abs(row["flux_residual_horizon"]) for row in scattering_rows)
                validation_points = []
                for freq in [stop * frac for frac in (.43, .71, .89, .97)]:
                    coarse = scattering(spin, freq, ell=ell, m=m)
                    fine = scattering(spin, freq, ell=ell, m=m, extent=63, tolerance=2e-12)
                    validation_points.append({
                        "omega_M": freq,
                        "abs_greybody_refinement_change": abs(coarse["greybody"]-fine["greybody"]),
                    })
            flux = PchipInterpolator(np.r_[0., nodes, stop], np.r_[0., gb, 0.])

            def gain(omega, wall):
                return np.sqrt(1 - flux(omega)) * abs(wall(omega - stop))

            grid = np.linspace(0, stop, 16001)

            def maximum(wall):
                all_gains = gain(grid, wall)
                i = int(np.argmax(all_gains))
                if 0 < i < len(grid)-1:
                    answer = minimize_scalar(lambda w: -gain(w, wall), method="bounded",
                                             bounds=(grid[i-1], grid[i+1]), options={"xatol": 1e-14})
                    return max(float(all_gains[i]), -float(answer.fun))
                return float(all_gains[i])

            exterior_max = maximum(lambda x: 1)
            gamma_floor = (exterior_max - 1) / (exterior_max + 1)
            channels[f"{ell},{m}"] = {
                "corotation_Momega": stop,
                "numerical_barrier_gain": exterior_max,
                "ohmic_open_interval_numerical": [gamma_floor, 1/gamma_floor],
                "max_loop_classical_match": 0.,
                "max_loop_entropy_example": maximum(lambda k: reflectivity(box_impedance(k))),
                "max_loop_area_example": maximum(lambda k: area_reflection(k, kappa)),
                "max_sampled_flux_residual": residual,
                "refinement_points": validation_points,
            }
    return cases
