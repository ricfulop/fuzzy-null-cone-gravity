"""Reproduce the finite-cutoff pole map and explicitly scoped source diagnostics."""

import hashlib
import json
import math
import subprocess
from fractions import Fraction as F
from pathlib import Path

from verdict import Evidence, classify


HERE = Path(__file__).resolve().parent
BASE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
A1C = "exploratory/wave25_A1c_wgc_matrix_cert/results/e2_wgc_matrix_allspin.json"
DESIGN = json.loads((HERE / "design_gate.json").read_text())
ALPHA_MIN, ALPHA_MAX = DESIGN["domain"]["alpha_h"]
BETA_MIN, BETA_MAX = DESIGN["domain"]["beta_h"]
WIDTH = ALPHA_MAX - ALPHA_MIN
TOTAL_AREA = WIDTH * (BETA_MAX - BETA_MIN)
CC_LOG_SCALE = F("60.228948753348654")
WEYL_C = 4 * F(1, 120) + 48 * F(1, 40) + 12 * F(1, 10)
ETA_MATTER_PI = -4 * F(1, 60) + 24 * F(3, 40) + 12 * F(3, 10)


def pole_discriminant(alpha, beta):
    return 4 * alpha**2 - 8 * alpha * (beta**2 - 3 * beta + 3) + (beta**2 - 3)**2


def photon_margin(c1, c2):
    return min(2 * c2, 8 * c1 + 4 * c2)


def quadratic_roots(a, b, c):
    discriminant = b * b - 4 * a * c
    if discriminant <= 0:
        return []
    return [(-b + sign * math.sqrt(discriminant)) / (2 * a) for sign in (-1, 1)]


def pole_areas():
    """Integrate the clipped quadratic discriminant boundaries piece by piece."""
    r = math.sqrt(3)
    intervals = [BETA_MIN, -r, 1, r, 3, BETA_MAX]
    areas = {"complex": 0.0, "both_negative": 0.0, "both_positive": 0.0}

    def polynomial(coefficients, x):
        a, b, c = coefficients
        return (a * x + b) * x + c

    def integral(coefficients, lo, hi):
        a, b, c = coefficients
        return (hi - lo) * (a * (hi*hi + lo*hi + lo*lo) / 3 + b * (lo + hi) / 2 + c)

    for lo, hi in zip(intervals, intervals[1:]):
        middle = (lo + hi) / 2
        direction = math.copysign(r / 2, (middle - 1) * (middle - 3))
        lower = (1 - direction, -3 + 4 * direction, 3 - 3 * direction)
        upper = (1 + direction, -3 - 4 * direction, 3 + 3 * direction)
        cuts = {lo, hi}
        for a, b, c in (lower, upper):
            for edge in (ALPHA_MIN, ALPHA_MAX):
                cuts.update(t for t in quadratic_roots(a, b, c - edge) if lo < t < hi)
        cuts = sorted(cuts)

        def clipped_integral(coefficients, left, right):
            value = polynomial(coefficients, (left + right) / 2)
            if value <= ALPHA_MIN:
                return ALPHA_MIN * (right - left)
            if value >= ALPHA_MAX:
                return ALPHA_MAX * (right - left)
            return integral(coefficients, left, right)

        for left, right in zip(cuts, cuts[1:]):
            below = clipped_integral(lower, left, right)
            above = ALPHA_MAX * (right - left) - clipped_integral(upper, left, right)
            areas["complex"] += WIDTH * (right - left) - below - above
            if abs(middle) > r:
                areas["both_negative"] += below
            else:
                areas["both_positive"] += below
            areas["both_positive"] += above
    return {name: {"area": area, "fraction": area / TOTAL_AREA} for name, area in areas.items()}


def eta_numerator(x):
    return -12 * x**2 + 192 * x + 215


def knorr():
    eta_roots_x = [8 + sign * math.sqrt(F(983, 12)) for sign in (-1, 1)]
    example_g = 0.5
    wrap_roots_x = [8 + sign * math.sqrt((983 - 96*math.pi/example_g) / 12) for sign in (-1, 1)]
    return {
        "assumption": "Landau alpha_h=0; additive matter insertion in UV anomalous dimension and separately in IR cut",
        "eta_pi_over_g_at_beta_1": str(eta_numerator(F(1)) / 48),
        "eta_pi_over_g_at_beta_minus_1": str(eta_numerator(F(1, 2)) / 48),
        "g_wrap_at_beta_1": 96 * math.pi / 395,
        "g_wrap_at_beta_minus_1": 24 * math.pi / 77,
        "minimum_positive_g_wrap": 96 * math.pi / 983,
        "minimum_at_beta": 2.75,
        "g_example": example_g,
        "uv_phase_gt_pi_open_beta_at_example_g": [3 - 2 / x for x in wrap_roots_x],
        "uv_eta_negative_beta_interval": sorted(3 - 2 / x for x in eta_roots_x),
        "uv_eta_negative_exclusion": "Open interval between roots with beta_h=3 removed",
        "tt_ir_cut_lower_bound_pi_A_additive": str((159 - F(260**2 * 8, 4 * 1275)) / 120),
        "pure_scalar_polynomial_lower_bound": str((5375 - F(9650**2, 4 * 8279)) / 100),
        "pure_scalar_IR_rho_over_GN_squared_at_beta_1_signed_eq2": str(F(42, 12)),
        "pure_scalar_IR_rho_over_GN_squared_at_beta_minus_1_signed_eq2": str(F(427, 192)),
        "scalar_sign_scope": "Literal Eq. (2) plus (D3b), rho=2 Im G(-s-i0); opposite with the positive-pole convention.",
        "full_sm48_scalar_sign": None,
        "physical_coefficient_for_alpha_positive": None,
        "all_frequencies_verified": False,
    }


def lo_yukawa(eta):
    """Positive pi times -f_y/G in the W37-B power-law case, eta < 6."""
    return (1008 - 468 * eta) / (160 * (6 - eta))


def yukawa():
    published_terms = "-13 0.81 32 -17 40 1.8 -1.6 1.0 -0.40 0.53 0.13".split()
    sum45 = sum(F(term) for term in published_terms)
    sum48 = sum45 + 40 * (F(48, 45) - 1)
    # Freeze all other entries, lambda and the inferred one-loop slope.
    slope = F("0.22") / F("0.17")
    point_values = {}
    for g in map(F, ("0.17", "0.1594", "0.1142")):
        point_values[str(g)] = float(-slope * g + sum48 * g**2)

    return {
        "minimal_kl_margin_eta": str(F(28, 13) - 2),
        "minimal_pi_times_minus_fy_over_G_at_eta_2": str(lo_yukawa(F(2))),
        "minimal_fy_over_G_at_eta_2": -float(lo_yukawa(F(2))) / math.pi,
        "published_sm45_resummed": {"central": 2.2, "plus": 1.3, "minus": 1.0},
        "frozen_table3_sm45_Og2_coefficient": str(sum45),
        "frozen_table3_reweighted_Og2_coefficient": str(sum48),
        "frozen_table3_reweighted_g_crossing": float(slope / sum48),
        "frozen_table3_reweighted_theta_at_g": point_values,
        "full_lorentzian_sm48_theta_y": None,
    }


def cdf_eikonal(x):
    """Closed CDF via a convergent Taylor series for Si on the plotted range."""
    z = 2 * x
    term = z
    sine_integral = term
    for k in range(1, 140):
        term *= -z*z / ((2*k) * (2*k + 1))
        sine_integral += term / (2*k + 1)
    return 2 / math.pi * (sine_integral - math.sin(x)**2 / x)


def eikonal():
    lo, hi = 0.125, 1.5
    for _ in range(50):
        mid = (lo + hi) / 2
        if cdf_eikonal(mid) < 0.5:
            lo = mid
        else:
            hi = mid
    median = (lo + hi) / 2
    return {
        "phase_median_delta_einstein": median,
        "normalization_int_sinc_squared": math.pi / 2,
        "d4_regulated_example_b_over_LIR": 0.5,
        "d4_regulated_example_GN_s50": median / (2 * math.log(2)),
        "cdf_samples": [[x / 100, cdf_eikonal(x / 100)] for x in range(1, 601)],
        "hz_smearing_positive_a_interval_nonempty_in_d4": False,
        "ads4_scalar_stress_residue_factor": "9/16",
        "scalar_exchange_At_over_s_squared_fixed_t": "6 V_L(t)/t",
        "isolated_scalar_At_s_channel_discontinuity_over_nonzero_boundary": 0,
        "crossed_full_amplitude_subtractions_decided": False,
        "sm48_spinful_amplitude_margins": {"graviton": None, "photon": None, "fermion": None},
    }


def live_a1c():
    raw = subprocess.check_output(["git", "show", f"{BASE}:{A1C}"], cwd=HERE)
    benchmark = json.loads(raw)["benchmarks"]["pure_g2_sharp"]
    coefficient = F(benchmark["c1_eff_exact_rational"])
    assert benchmark["all_spin_certified"] and coefficient == F(3243, 125)
    return {
        "path_at_baseline": A1C,
        "baseline": BASE,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "negative_log_slope": str(-coefficient),
        "constant_floor_lower_bound": benchmark["c0_raw_exact_rational"],
        "historical_slope_only_mass_ratio": math.sqrt(coefficient / 2),
        "asqg_match": None,
    }


def cc():
    rho_ref = 2.546e-47
    shifts = {"ew": 1.1888e8, "qcd": 1.6e-3}
    return {
        "log10_reduced_planck_over_hubble": float(CC_LOG_SCALE),
        "amplification_dex": {
            str(t): float(F(t) * CC_LOG_SCALE) for t in ("1.62", "1.70", "2.00", "2.05", "3.60")
        },
        "threshold_shifts_dex": {name: math.log10(value / rho_ref) for name, value in shifts.items()},
        "documented_dynamical_screening_dex": 0.0,
        "screening_response_computed": False,
        "theta_lambda_as_function_of_gauge": None,
        "vertex_spread": "approximately 10-fold average in one scalar-vertex truncation",
    }


def results():
    # The strict bound is the W37-B minimal-vertex obstruction, rederived here.
    strict = lo_yukawa(F(2)) > 0 and F(28, 13) > 2
    evidence = Evidence(strict_truncation_obstruction=strict,
                        excluded_families=frozenset({"minimal_vertex_yukawa"}))
    return {
        "verdict": str(classify(evidence)),
        "link1": DESIGN["link1"],
        "gate5_credit": DESIGN["gate5_credit"],
        "fabricated_proxy_spectrum_used": DESIGN["fabricated_proxy_spectrum_used"],
        "plane": {
            "domain": DESIGN["domain"],
            "joint_overlap": None,
            "finite_cutoff_scalar_plane": pole_areas(),
            "degenerate_both_with_TT_for_alpha_positive": [1, 1],
            "landau_physical_scalar_matches_TT": [0, 1],
            "gauge_incomplete_at_beta": 3,
            "matter_c_weyl": str(WEYL_C),
            "matter_supertrace_k1": "2/3 - 4 xi",
            "matter_eta_shift_times_pi": str(ETA_MATTER_PI),
            "alr_harmonic_pi_A_TT_additive": str(F(61, 60) + WEYL_C),
            "background_ir_continuum_pure_gravity": "-111/190",
            "photon_landau_beta1_pass": False,
            "full_sm48_photon_sign": None,
            "full_sm48_background_sign": None,
            "full_sm48_uhp_herglotz": None,
            "photon_source_alpha": 0,
            "spectral_sources_harmonic_gauge": [1, 1],
            "crossed_gauge_source_coverage_is_disjoint": True,
            "photon_landau_main_pms_margin_rounded_uv": str(photon_margin(F("-0.69"), F("2.62"))),
        },
        "knorr": knorr(),
        "eikonal": eikonal(),
        "a1c": live_a1c(),
        "yukawa": yukawa(),
        "cc": cc(),
    }
