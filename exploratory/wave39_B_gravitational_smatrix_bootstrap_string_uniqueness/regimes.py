"""Deterministic scale benchmarks and the low-energy chiral/IR checks."""

from fractions import Fraction as Q
from math import cosh, gamma, log, pi, sin, sqrt, tanh


def capture_scales(dim, energy, g_newton, ell_string):
    sphere = 2 * pi**((dim - 1) / 2) / gamma((dim - 1) / 2)
    rs = (16 * pi * g_newton * energy / ((dim - 2) * sphere))**(1 / (dim - 3))
    bc = rs * ((dim - 1)/2)**(1/(dim - 3)) * sqrt((dim - 1)/(dim - 3))
    beik = (g_newton * energy**2 * gamma((dim-4)/2) / pi**((dim-4)/2))**(1/(dim-4))
    return dict(schwarzschild=rs, capture=bc, eikonal=beik,
                string_spreading=ell_string * sqrt(log((ell_string * energy)**2)))


def sine_integral_small(x):
    term = x
    total = term
    for k in range(1, 26):
        term *= -x*x*(2*k-1)/((2*k+1)**2 * 2*k)
        total += term
    return total


def eikonal_median():
    lo, hi = 1.0, 3.0
    for _ in range(52):
        x = (lo + hi) / 2
        fraction = 2 / pi * (sine_integral_small(x) - 2*sin(x/2)**2/x)
        if fraction > 0.5:
            hi = x
        else:
            lo = x
    return (lo+hi)/2


def chiral_ir(floor):
    # Left-handed Weyl conventions. Singlet neutrinos give sixteen per generation.
    roster = {"Q": [6, Q(1, 6)], "u^c": [3, Q(-2, 3)], "d^c": [3, Q(1, 3)],
              "L": [2, Q(-1, 2)], "e^c": [1, Q(1)], "nu^c": [1, Q(0)]}
    count = 3 * sum(multiplicity for multiplicity, _ in roster.values())
    moments = {str(k): str(3 * sum(m * y**k for m, y in roster.values())) for k in (1, 2, 3)}
    rows = {}
    for scheme, row in floor["rows"].items():
        logarithm = -log(Q(row["epsilon"]))
        bounds = {key: float(Q(binding["slope"])) * logarithm + float(Q(binding["intercept"]))
                  for key, binding in row["a2d"].items()}
        rows[scheme] = dict(log=logarithm, g3_zero_bounds=bounds)
    return dict(weyl_fields=count, hypercharge_moments=moments, ir_rows=rows,
                ads4_hubble_log=log(0.124 * float(Q(floor["mass_GeV"])/Q(floor["hubble_GeV"]))),
                l1_open_03="OPEN_R4_G0_SEPARATE")


def results(floor):
    ell_string = 0.549**(-0.25)
    dim = 10
    g_newton = (2*pi)**(dim-3)/(16*pi)
    data = [dict(energy=energy, **capture_scales(dim, energy, g_newton, ell_string))
            for energy in range(4, 71)]
    absorption = {str(dim): capture_scales(dim, sqrt(996.58),
                                          (2*pi)**(dim-3)/(16*pi), ell_string)
                  for dim in (9, 10, 11)}
    hierarchy = [{str(r): {"R_s_at_M_HS_over_string_length":
                           (2*r**(dim-2)/((dim-2)*sphere))**(1/(dim-3)),
                           "E_when_R_s_equals_string_length_over_M_HS":
                           (dim-2)*sphere/(2*r**(dim-2))}
                  for r in (0.01, 0.1, 1.0)}
                 for dim in (4, 10)
                 for sphere in (2 * pi**((dim-1)/2) / gamma((dim-1)/2),)]
    x50 = eikonal_median()
    medians = {str(beta): x50 / (2*(cosh(beta)*(-log(tanh(beta/2)))-1))
               for beta in (0.2, 0.5, 1, 2, 5)}
    return dict(d10_curves=data, at_reference_s_996_58=absorption,
                scale_hierarchy_D4=hierarchy[0], scale_hierarchy_D10=hierarchy[1],
                ads4_eikonal_medians_GN_s=medians, ads4_eikonal_x50=x50,
                ads4_analytic_saturation_fraction=1, matter_and_ir=chiral_ir(floor))
