"""Numerical evidence under the scopes stated in the methods."""
from fractions import Fraction
from math import log, pi, sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import quad, simpson, solve_ivp
from scipy.optimize import brentq

from sm_flow import GUT, MP, MZ, beta, hypercharge_only, integrate_sm
from spectral import bonanno_continuum, fehre_fit, knorr_continuum, knorr_eta_pi_over_g


def spectral_audit():
    cutoffs = [0.1, 1, 10, 100]
    full_flow_eta = 0.96
    fehre_moments = [1 + quad(lambda w: w*fehre_fit(w)/pi, 0, cut)[0] for cut in cutoffs]
    bonanno_moments = {}
    for background in (False, True):
        def integrand(w):
            return w*bonanno_continuum(w, background)/pi

        moments = [
            1 + quad(integrand, 0, limit, points=[t for t in (sqrt(2.28e-5), 1, 2, 10) if t < limit],
                     epsabs=1e-10, epsrel=1e-11)[0]
            for limit in cutoffs + [1000]
        ]
        bonanno_moments["background" if background else "fluctuation"] = moments

    grid = np.geomspace(0.001, 100, 121)
    with mp.workdps(65):
        samples = [float(knorr_continuum(mp.mpf(float(w)), mp.mpf(-1), mp.mpf("0.5"))) for w in grid]
        stress = {
            str(w): float(knorr_continuum(mp.mpf(w), mp.mpf(2), mp.mpf("0.5")))
            for w in ("0.001", "0.1", "0.5", "1", "2", "10")
        }
    knorr_integrand = np.array(samples)*grid**2/pi
    knorr_ir_limit = 29/120
    moments = []
    for limit in cutoffs:
        count = np.searchsorted(grid, limit*(1 + 1e-12), side="right")
        ir_weight = knorr_ir_limit*grid[0]**2/(2*pi)
        fine = 1 + ir_weight + simpson(knorr_integrand[:count], x=np.log(grid[:count]))
        coarse = 1 + ir_weight + simpson(knorr_integrand[:count:2], x=np.log(grid[:count:2]))
        moments.append({"cutoff": limit, "moment_with_pole": fine, "fine_minus_coarse": fine-coarse})

    eta_coeffs = knorr_eta_pi_over_g()
    eta = float(sum(a*Fraction(1, 2)**i for i, a in enumerate(eta_coeffs)))/(2*pi)
    slope = log(samples[-1]/samples[-25])/log(grid[-1]/grid[-25])
    return {
        "Fehre_2111_13232": {
            "cutoffs": cutoffs, "published_eq45_moment_with_pole": fehre_moments,
            "published_full_flow_eta": full_flow_eta,
            "published_fit_eta": 1.04,
            "published_full_flow_moment_exponent": full_flow_eta,
            "published_fit_moment_exponent": 1.04,
        },
        "Knorr_2606_18343": {
            "beta": -1, "g_star": 0.5, "eta_pi_over_g_polynomial": list(map(str, eta_coeffs)),
            "eta": eta, "expected_spectral_log_slope": eta-2, "sampled_10_to_100_log_slope": slope,
            "finite_cutoff_moments": moments, "D2b_IR_continuum": knorr_ir_limit,
            "omega": grid.tolist(), "continuum": samples, "beta_2_continuum": stress,
        },
        "Bonanno_2102_02217": {
            "cutoffs": cutoffs + [1000], "F1_F2_rounded_table_moments_with_pole": bonanno_moments,
            "fluctuation_eta": 1.03, "background_eta": -2,
            "background_IR_continuum": -111/190,
            "background_continuum_at_2": bonanno_continuum(2, background=True),
        },
        "Assant_2606_19321": {
            "scope": "published coupled pure-gravity truncations",
            "tt_positive_and_normalisable_reported": True,
            "tt_propagator_uv_power": -2,
        },
    }


def gauge_factor(b):
    return (b*b - 10*b + 15)/(b-3)**2


def regulator_factor(amplitude, shape):
    """Analytic lambda=0 limits of Eqs. (A3)–(A4), without N(beta)/pi."""
    if amplitude <= 0:
        raise ValueError("regulator amplitude must be positive")
    if shape == "Litim":
        if amplitude == 1:
            return 1/6
        return amplitude*(2 - 2*amplitude + (1+amplitude)*log(amplitude))/(amplitude-1)**3
    if shape == "exponential":
        if amplitude == 1:
            return 1/2
        return amplitude*(amplitude-1-log(amplitude))/(amplitude-1)**2
    raise ValueError("unknown regulator shape")


def gauge_audit():
    return {
        "lambda_zero_exact_root": 5-sqrt(10),
        "lambda_zero_fg_over_G_a1": {
            shape: {str(b): regulator_factor(1, shape)*gauge_factor(b)/pi for b in (0, 1, 2)}
            for shape in ("Litim", "exponential")
        },
        "lambda_zero_regulator_factors": {
            shape: {str(a): regulator_factor(a, shape) for a in (0.01, 0.1, 1, 10, 100)}
            for shape in ("Litim", "exponential")
        },
        "same_theory_physical_fixed_point_sign": "UNRESOLVED",
    }


def matter_audit():
    alpha_s = 0.1180
    inputs = {
        "requested": {"mt": 172.57, "mh": 125.20, "alpha_s_MZ": alpha_s},
        "PDG_2026_direct_top_as_pole_sensitivity": {"mt": 172.60, "mh": 125.13, "alpha_s_MZ": alpha_s},
        "PDG_2026_cross_section_pole": {"mt": 172.1, "mh": 125.13, "alpha_s_MZ": alpha_s},
        "Buttazzo_reference": {"mt": 173.34, "mh": 125.15, "alpha_s_MZ": 0.1184},
    }
    results = {}
    for label, row in inputs.items():
        args = (row["mt"], row["mh"], row["alpha_s_MZ"])
        results[label] = {str(order): integrate_sm(*args, order, 2e-11) for order in (2, 3)}
    requested = inputs["requested"]
    mt, mh, alpha = requested["mt"], requested["mh"], requested["alpha_s_MZ"]
    solution = results["requested"]["3"]
    tighter = integrate_sm(mt, mh, alpha, 3, 2e-13)
    tolerance_delta = max(abs(a-b) for a,b in zip(solution["at_planck"], tighter["at_planck"]))
    mz_diagnostic = solve_ivp(beta, (log(mt), log(MZ)), solution["at_top"],
                             args=(3,), method="DOP853", rtol=2e-12, atol=1e-13).y[:, -1]
    higgs_critical = brentq(
        lambda mass: integrate_sm(mt, mass, alpha, 3, 2e-11)["at_planck"][4], 124, 132
    )
    g_y = solution["at_planck"][0]/GUT
    reduced = {str(fg): hypercharge_only(g_y, fg) for fg in (0, 0.00847, 0.0097, 0.013, 0.025, 0.034)}
    return {
        "joint_UV_IR_test": "NOT_RUN_MISSING_SAME_MODEL_FLOW_AND_MATCHING",
        "coupling_order": ["g1_GUT", "g2", "g3", "yt", "lambda_H", "yb", "ytau"],
        "MP_GeV_unreduced": MP, "MZ_GeV": MZ, "inputs": inputs, "SM_controls": results,
        "SM_three_loop_max_planck_tolerance_delta": tolerance_delta,
        "alpha_Y_MZ_six_flavor_mass_independent_diagnostic": (mz_diagnostic[0]/GUT)**2/(4*pi),
        "alpha_2_MZ_six_flavor_mass_independent_diagnostic": mz_diagnostic[1]**2/(4*pi),
        "lambda_MP_zero_Higgs_mass_GeV": higgs_critical,
        "constant_fg_only_reduced_hypercharge": reduced,
        "missing_joint_input": {
            "2507.17862": ["full SM matter content", "quartic flow", "derived common gravity trajectory"],
            "1803.04027": ["matched quartic trajectory", "independent hypercharge and bottom predictions"],
            "1707.01107_and_2107.07949": ["single full-SM common gravity and threshold packet"],
            "2207.09817": ["map from FRG vertex definitions to the five matched MS-bar quantities",
                             "a converged physical Higgs potential", "same-model on-shell gravity amplitudes"],
        },
    }
