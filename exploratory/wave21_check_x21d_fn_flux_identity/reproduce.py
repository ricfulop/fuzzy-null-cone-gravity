"""Independent leading-horizon flux check. Run in the frozen thread environment."""

from functools import lru_cache
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import eval_jacobi, roots_legendre


HERE = Path(__file__).resolve().parent
BETA = 0.5
GAIN_GUARD = 5e-10
SOLAR_MASS_SECONDS = 4.925490947e-6


def read_input(name):
    return json.loads((HERE / "inputs" / name).read_text())


def write_json(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


@lru_cache(maxsize=None)
def angular_basis(spin, m, size, nodes):
    x, weights = roots_legendre(nodes)
    north, south = abs(m + spin), abs(m - spin)
    prefactor = (1 - x)**(north / 2) * (1 + x)**(south / 2)
    basis = np.column_stack([
        prefactor * eval_jacobi(i, north, south, x) for i in range(size)
    ])
    weighted = np.sqrt(weights[:, None]) * basis
    weighted /= np.linalg.norm(weighted, axis=0)
    ell = np.arange(max(abs(m), abs(spin)), max(abs(m), abs(spin)) + size)
    unperturbed = np.diag(ell * (ell + 1) - spin * (spin + 1))
    return x, weighted, unperturbed


def spheroid(spin, m, c, size=14, nodes=80):
    x, basis, rotation_free = angular_basis(spin, m, size, nodes)
    potential = 2 * c * spin * x - (c * x)**2
    eigenvalues, columns = np.linalg.eigh(rotation_free + basis.T @ (potential[:, None] * basis))
    return x, eigenvalues, basis @ columns


def ts_coefficients(lam, a, m, omega):
    """Chen–Wang–Chen Eqs. 104–109 in units M = 1."""
    r_plus = 1 + math.sqrt(1 - a*a)
    k = omega - m*a/(2*r_plus)
    epsilon = (r_plus - 1)/(4*r_plus)
    c = a*omega
    cross = c*m - c*c
    c_squared = ((lam + 2)**2 + 4*cross)*(lam**2 + 36*cross)
    c_squared += (2*lam + 3)*(96*c*c - 48*c*m) + 144*omega**2*(1 - a*a)
    starobinsky = complex(math.sqrt(c_squared - (12*omega)**2), 12*omega)
    derivative = 64*(2*r_plus)**4 * (1j*k) * (k*k + 4*epsilon**2) * (4*epsilon - 1j*k)
    flux_weight = omega / (64*math.pi*k*(k*k + 4*epsilon**2)*(2*r_plus)**3)
    return starobinsky, derivative, flux_weight


def flux_at_sample(a, ell, m, omega, beta=BETA, size=14, nodes=80):
    """Feed a unit s=-2 radial incident coefficient into the partner channel."""
    index = ell - max(2, abs(m))
    x, eigenvalues, outgoing = spheroid(-2, m, a*omega, size, nodes)
    partner = spheroid(+2, -m, -a*omega, size, nodes)[2][:, index]
    lam = eigenvalues[index] + (a*omega)**2 - 2*m*a*omega
    const, derivative, weight = ts_coefficients(lam, a, m, omega)
    opp_const, opp_derivative, opp_weight = ts_coefficients(lam, a, -m, -omega)
    y_incident = opp_derivative / opp_const
    phase = np.exp(-4j*np.arctan(a*x/(1 + math.sqrt(1 - a*a))))
    z_reflected = outgoing.T @ (phase * np.conj(partner*y_incident)) * beta/4
    # Use magnitudes of the signed Killing-energy flux on the superradiant band.
    incoming = abs(opp_weight) * abs(y_incident)**2
    parts = 16 * abs(weight) * abs(z_reflected)**2
    return {
        "flux_ratio": float(sum(parts) / incoming),
        "diagonal_flux_ratio": float(parts[index] / incoming),
        "lambda": float(lam),
        "abs_D_over_4C": abs(derivative / const) / 4,
        "partner_ts_relative_gap": abs(y_incident - (derivative / const).conjugate()) / abs(y_incident),
        "partner_weight_relative_gap": abs(opp_weight/weight - 1),
    }


def geometry_checks(geometry):
    rows = []
    with mp.workdps(110):
        for draw in geometry:
            a = mp.mpf(str(draw["spin"]))
            gap = 2 * mp.sqrt(1 - a*a)
            r_plus = 1 + gap/2
            offset = mp.mpf(str(draw["r_wall_offset_M"]))
            r = r_plus + offset
            delta = offset * (offset + gap)
            for latitude in ("0", "0.5", "0.9", "1"):
                x = mp.mpf(latitude)
                v = a * mp.sqrt((1 - x*x)*delta)/(r*r + a*a)
                gamma = 1/mp.sqrt(1-v*v)
                # Projection of l_K onto (e0_ZAMO+e3)/sqrt(2), relative to its
                # exact coefficient in the Carter principal orthonormal frame.
                boost_projection_relative_square = ((1 + gamma)/2)**2 - 1
                rows.append({
                    "draw": draw["key"],
                    "cos_theta": float(x),
                    "tangential_speed": float(v),
                    "zamo_boost_projection_relative_square_error": float(boost_projection_relative_square),
                })
    return rows


def gain_samples(geometry):
    spins = read_input("kerr_gains.json")["spins"]
    by_spin = {data["a"]: data["modes"] for data in spins.values()}
    for draw in geometry:
        a = draw["spin"]
        for mode, data in by_spin[a].items():
            ell, m = map(int, mode.split(","))
            named = [(f"grid_{row['fraction']}", row) for row in data["samples"]]
            named.extend((name, data[name]) for name in ("near_bottom", "near_corotation", "band_max"))
            for sample, row in named:
                yield draw["key"], (ell, m), a, sample, row


def projection_estimate():
    spin, mass = 0.6725, 67.93
    r_plus = 1 + math.sqrt(1 - spin*spin)
    rows = []
    for hz in range(50, 2001, 10):
        c = spin * 2*math.pi*hz * mass * SOLAR_MASS_SECONDS
        x, _, modes = spheroid(-2, 2, c, size=22, nodes=120)
        phase = np.exp(-4j*np.arctan(spin*x/r_plus))
        dominant = modes[:, 0]
        outgoing = modes.T @ (phase * dominant)
        coeff = outgoing[0]
        rows.append({
            "frequency_hz": hz,
            "diagonal_real": float(coeff.real),
            "diagonal_imag": float(coeff.imag),
            "diagonal_abs": float(abs(coeff)),
            "diagonal_phase_rad": float(np.angle(coeff)),
            "off_diagonal_energy_fraction_of_return": float(sum(abs(outgoing[1:])**2)),
        })
    return rows


def summarize_projection(rows, low, high):
    selected = [r for r in rows if low <= r["frequency_hz"] <= high]
    return {
        "grid_hz": [low, high, 10],
        "M22_abs_range": [min(r["diagonal_abs"] for r in selected),
                          max(r["diagonal_abs"] for r in selected)],
        "M22_phase_rad_range": [min(r["diagonal_phase_rad"] for r in selected),
                                max(r["diagonal_phase_rad"] for r in selected)],
        # For one mode with positive diagonal spectral weights, a quadrature
        # fit is a weighted average in the complex plane. Its modulus is at
        # least the minimum projection onto the middle phase direction.
        "scalar_fit_amplitude_estimate_range": projected_fit_interval(selected),
        "leakage_fraction_range": [
            min(r["off_diagonal_energy_fraction_of_return"] for r in selected),
            max(r["off_diagonal_energy_fraction_of_return"] for r in selected),
        ],
    }


def projected_fit_interval(rows):
    phases = [row["diagonal_phase_rad"] for row in rows]
    middle = (min(phases) + max(phases)) / 2
    lower = min(row["diagonal_abs"] * math.cos(row["diagonal_phase_rad"] - middle) for row in rows)
    return [BETA * lower, BETA * max(row["diagonal_abs"] for row in rows)]


def results():
    geometry = read_input("geometry.json")
    rows = []
    for draw, (ell, m), a, sample, data in gain_samples(geometry):
        calc = flux_at_sample(a, ell, m, data["omega"])
        refined = flux_at_sample(a, ell, m, data["omega"], size=22, nodes=120)
        rows.append({
            "draw": draw, "ell": ell, "m": m, "sample": sample,
            "omega_M": data["omega"], "gain": data["gain"],
            "archived_lambda": data["lambda"],
            **calc,
            "refined_flux_ratio": refined["flux_ratio"],
            "refined_diagonal_flux_ratio": refined["diagonal_flux_ratio"],
        })
    a_grid = projection_estimate()
    geometry_rows = geometry_checks(geometry)
    peak = max(rows, key=lambda row: row["gain"])
    gain = peak["gain"]
    plus = gain + GAIN_GUARD
    rounded_any_spin_gain = math.sqrt(2.38)
    delays = []
    for draw in geometry:
        if draw["key"].startswith("GW250114"):
            gap = 2 * math.sqrt(1 - draw["spin"]**2)
            rp = 1 + gap/2
            delay_in_mass_units = -4*rp/gap * math.log(draw["r_wall_offset_M"]/2)
            delays.append(delay_in_mass_units * 67.9 * SOLAR_MASS_SECONDS * 1000)
    return {
        "sample_count": len(rows),
        "max_flux_ratio_error": max(abs(r["flux_ratio"] - BETA**2) for r in rows),
        "max_partner_TS_relative_gap": max(r["partner_ts_relative_gap"] for r in rows),
        "max_partner_flux_weight_relative_gap": max(r["partner_weight_relative_gap"] for r in rows),
        "max_lambda_abs_error": max(abs(r["lambda"] - r["archived_lambda"]) for r in rows),
        "max_refinement_diagonal_change": max(abs(r["diagonal_flux_ratio"] - r["refined_diagonal_flux_ratio"]) for r in rows),
        "max_tangential_speed": max(r["tangential_speed"] for r in geometry_rows),
        "max_ZAMO_boost_projection_relative_square_error": max(
            r["zamo_boost_projection_relative_square_error"] for r in geometry_rows),
        "diagonal_flux_ratio_range": [min(r["diagonal_flux_ratio"] for r in rows),
                                      max(r["diagonal_flux_ratio"] for r in rows)],
        "abs_D_over_4C_range": [min(r["abs_D_over_4C"] for r in rows),
                                max(r["abs_D_over_4C"] for r in rows)],
        "sample_peak": {"draw": peak["draw"], "mode": [peak["ell"], peak["m"]],
                        "sample": peak["sample"], "gain": gain},
        "diagnostic_half_amplitude_margin": gain*BETA - 1,
        "diagnostic_half_amplitude_guarded_margin": plus*BETA - 1,
        "same_multipole_only_worst_sample_margin": max(
            row["gain"] * math.sqrt(row["diagonal_flux_ratio"]) - 1 for row in rows),
        "tracked_mode_sampled_threshold": 1/gain,
        "tracked_mode_guarded_threshold": 1/plus,
        "margin_at_quoted_0_99471": gain*0.99471 - 1,
        "guarded_margin_at_quoted_0_99471": plus*0.99471 - 1,
        "conditional_any_spin_threshold_from_138_percent": 1/rounded_any_spin_gain,
        "conditional_margin_at_0_6482": rounded_any_spin_gain*0.6482 - 1,
        "GW250114_delays_ms": delays,
        "GW250114_limit_model_specific_amplitude": 0.059,
        "GW250114_limit_model_specific_energy_fraction": 0.059**2,
        "GW250114_projection_50_to_2000_Hz": summarize_projection(a_grid, 50, 2000),
        "GW250114_projection_250_to_700_Hz": summarize_projection(a_grid, 250, 700),
    }, rows, geometry_rows, a_grid


def main():
    headline, samples, geometry, projection = results()
    write_json("numerical_summary.json", headline)
    write_json("flux_rows.json", samples)
    write_json("frame_rows.json", geometry)
    write_json("gw250114_projection.json", projection)


if __name__ == "__main__":
    main()
