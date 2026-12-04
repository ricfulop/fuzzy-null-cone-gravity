"""Stationary points of the symmetric leading LVS potential."""
from math import exp, log, log10, pi, sqrt

ZETA3 = 1.202056903159594
A_E3 = 2 * pi
D = 1 / (3 * sqrt(2))
F_UP = (1 / D) ** (1 / 3) / (2 * sqrt(2) * pi)


def bisect_zero(function, lower, upper):
    if not function(lower) < 0 < function(upper):
        raise ValueError("root is not bracketed")
    for _ in range(65):
        middle = (lower + upper) / 2
        if function(middle) > 0:
            upper = middle
        else:
            lower = middle
    return (lower + upper) / 2


def junghans_bound(euler_abs, small_count=2, stack_size=8):
    kappa_big = 4
    kappa_effective = 4 / small_count**2
    r_big = 2
    p_big = r_big
    f_big_min = 0.5
    uplift_flux_factor = stack_size * p_big * f_big_min / 2
    coefficient = 729 * (9 / 8)**3 * ZETA3 / 32
    bound = coefficient * euler_abs / (
        A_E3**3 * kappa_big**2 * uplift_flux_factor**3 * kappa_effective
    )
    return bound, bound * stack_size**3


def bound_gate(volume, bound):
    if volume is None or bound is None:
        return "OPEN"
    return "PASS" if 0 < volume < bound else "FAIL"


def pilot_gate(a, b, next_step, control):
    if a == b == "FAIL":
        return "STOP"
    if control and (b == "PASS" or (b == "OPEN" and next_step)):
        return "GO"
    return "OPEN"


def alpha_coeff(euler_abs, gs):
    return euler_abs * ZETA3 / (2 * (2 * pi)**3 * gs**1.5)


def terms(tau):
    """Return y = V |A_eff/W0| exp(-a*tau) and positive coefficients P,Q."""
    x = A_E3 * tau
    r = (x - 1) / (4 * x - 1)
    y = 3 * D * sqrt(tau) * r / A_E3
    p = 8 * A_E3**2 * sqrt(tau) * y**2 / (3 * D)
    q = 4 * A_E3 * tau * y
    return y, p, q


def minkowski(gs, euler_abs):
    c = 3 * alpha_coeff(euler_abs, gs) / 4

    def residual(tau):
        _, p, q = terms(tau)
        return 2 * (5 * p - 2 * q) - c

    tau = bisect_zero(residual, 4 / A_E3, 1000)
    y, p, q = terms(tau)
    volume = (6 * (q - 2 * p) / F_UP)**3
    return {
        "gs": gs,
        "tau_E": tau,
        "V_E": volume,
        "V_string": gs**1.5 * volume,
        "W0_over_A_reference": volume * exp(-A_E3 * tau) / y,
        "scaled_minkowski_residual": 2 * (p - q) + c + F_UP * volume**(1 / 3),
    }


def ads(gs, euler_abs, reference):
    xi = alpha_coeff(euler_abs, gs)
    c = 3 * xi / 4

    def residual(tau):
        _, p, q = terms(tau)
        return 2 * (-p + 2 * q) - 3 * c

    tau = bisect_zero(residual, 1 / A_E3, 1000)
    y, p, q = terms(tau)
    log_ratio = log10(reference["W0_over_A_reference"]) - A_E3 / (gs * log(10))
    curvature_log_shift = A_E3 * (8 / 24) / (gs * log(10))
    volume_per_ratio = y * exp(A_E3 * tau)
    volume = volume_per_ratio * reference["W0_over_A_reference"]
    p_second = p * ((0.5 / tau - 2 * A_E3)**2 - 0.5 / tau**2)
    q_second = q * (A_E3**2 - 2 * A_E3 / tau)
    diagonal = p_second - q_second
    mixed = q * (1 / tau - A_E3)
    schur = 2 * (p - 4 * q) + 9 * c - 2 * mixed**2 / diagonal
    string_tau = gs * tau
    return {
        "gs": gs,
        "tau3_E": tau,
        "tau4_E": tau,
        "tau3_and_4_string": string_tau,
        "minus_one_curve_area_string": sqrt(string_tau / 2),
        "V_E_per_W0_over_Aeff": volume_per_ratio,
        "matched_reference_log10_W0_over_curvature_dressed_A": log_ratio,
        "matched_reference_log10_W0_over_bare_A": log_ratio + curvature_log_shift,
        "matched_reference_V_E": volume,
        "matched_reference_V_string": gs**1.5 * volume,
        "matched_reference_xi_over_V_E": xi / volume,
        "log10_W0_over_dressed_A_at_V_string_100": (
            log10(100 / (gs**1.5 * volume_per_ratio))
            - A_E3 / (gs * log(10))
        ),
        "log10_W0_over_bare_A_at_V_string_100": (
            log10(100 / (gs**1.5 * volume_per_ratio))
            - A_E3 / (gs * log(10)) + curvature_log_shift
        ),
        "fluxed_DBI_over_2pi": tau + (1 - 8 / 24) / gs,
        "scaled_AdS_potential": 2 * (p - q) + c,
        "scaled_tau_hessian_diagonal": diagonal,
        "scaled_log_V_hessian_schur": schur,
        "unit_stretch_diagnostic": "PASS" if string_tau >= 2 else "FAIL",
    }
