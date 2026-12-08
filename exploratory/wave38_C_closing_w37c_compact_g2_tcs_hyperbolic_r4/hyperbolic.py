"""Local hyperbolic curvature and conditional compact scaling relations."""
from fractions import Fraction as F
from itertools import combinations
from math import pi, sqrt

import numpy as np

M4 = 2.435e18
M_YUKAWA_EV = 0.1973269804 / 38.6
# 2*kappa_11^2 = ell_D^9 in De Luca–Silverstein–Torroba Eq. (2.2).
# Grimm–Pugh–Weissenbacher Eqs. (2.2)–(2.4) then fix this factor.
ALPHA_SQ_OVER_ELL_D6 = (2 * pi)**(-10 / 3) / (3**2 * 2**13)


def sectional_curvatures(tanh_squared):
    """Dimensionless sections of the fiducial cap, parametrized by tanh²."""
    sections = {edge: -tanh_squared for edge in combinations(range(1, 6), 2)}
    sections.update({(0, i): -3 + 2*tanh_squared for i in range(1, 6)})
    sections.update({(i, 6): -3 + 2*tanh_squared for i in range(1, 6)})
    sections[0, 6] = 9 - 10*tanh_squared
    return sections


def t8_squared(sections):
    """Contract t8 t8 for R diagonal on orthonormal two-forms."""
    same = sum(k**4 for k in sections.values())
    two_pairs = sum(a*a*b*b for a, b in combinations(sections.values(), 2))
    cycles = 0
    for a, b, c, d in combinations(range(1 + max(max(edge) for edge in sections)), 4):
        ab, ac, ad = (sections[a, other] for other in (b, c, d))
        bc, bd, cd = sections[b, c], sections[b, d], sections[c, d]
        cycles += ab*bc*cd*ad + ab*bd*cd*ac + ac*bc*bd*ad
    return 576*same + 384*two_pairs + 1536*cycles


def distinct_matchings(vertices, sections):
    """Sum products over perfect matchings of an ordered even vertex set."""
    if not vertices:
        return 1
    first, *rest = vertices
    return sum(sections[first, last] * distinct_matchings(rest[:i] + rest[i+1:], sections)
               for i, last in enumerate(rest))


def warped_cap_at_reference(patch):
    """Pure R4 from the W37 constrained patch, evaluated at its smooth tip."""
    mesh = patch["mesh_sequence"][-1]
    x = mesh["profile_y_over_ell_from_filled_end"]
    u = mesh["profile_warp_mean_one"]
    # Regular profile is even at the cap. Rescale x before extrapolating.
    fit_slices = [(4, 2), (6, 3)]
    extrapolations = [
        float(np.polynomial.polynomial.polyfit((np.array(x[:n]) / x[n-1])**2, u[:n], degree)[0])
        for n, degree in fit_slices
    ]
    u0 = extrapolations[-1]
    ell = patch["ell_over_l11"]
    radius = patch["Rc_at_filled_end_over_l11"]
    flux_squared = patch["N7_over_v7_fiducial"]**2 / ell**14
    curvature = mesh["C_ell_squared"]
    potential = -14 - flux_squared * ell**2 / 6 + ell**2 / (3 * radius**11)
    # Eq. (3.7) at the shrinking circle gives Laplacian(u)=2*u''.
    # The curvature input C is the scalar curvature of the unwarped 4D factor.
    mixed = -(potential * u0 + curvature / 6) / (4 * u0)
    ext_section = curvature / (12 * u0)
    sections = sectional_curvatures(0)
    sections.update({edge: ext_section for edge in combinations(range(7, 11), 2)})
    sections.update({(i, j): mixed if i in (0, 6) else 0.0
                     for i in range(7) for j in range(7, 11)})
    t8 = t8_squared(sections)
    # In Lorentzian signature, -epsilon_11*epsilon_11/24 adds this term.
    epsilon_term = 1536 * sum(distinct_matchings(vertices, sections)
                              for vertices in combinations(range(11), 8))
    ricci = 2 * sum(sections.values())
    return {
        "tip_u": u0,
        "tip_u_extrapolation_spread": abs(extrapolations[0] - extrapolations[1]),
        "mixed_section_times_ell2": mixed,
        "external_section_times_ell2": ext_section,
        "t8_t8_r4_times_ell8": t8,
        "minus_eps_eps_r4_over_24_times_ell8": epsilon_term,
        "ricci11_times_ell2": ricci,
        "warped_pure_r4_over_abs_R11": ALPHA_SQ_OVER_ELL_D6 * (t8 + epsilon_term)
        / (abs(ricci) * ell**6),
    }


def trajectory(radius, reference_radius, base_ell, n7_per_v7, warped_reference):
    scale = (radius / reference_radius)**5.5
    ell = base_ell * scale
    # Eq. (2.2) gives M4² = 2 Vwarp / ell_D^9, with Vwarp=vwarp*ell^7.
    # The normalizations below use vwarp=1 and a Weyl tower with N(E)=vwarp*(E*ell)^7.
    mkk_v1 = M4 / (sqrt(2) * ell**4.5)
    species_v1 = (M4*M4 * mkk_v1**7)**(1 / 9)
    return {
        "radius_over_ell_D": radius,
        "ell_over_base": scale,
        "ell_over_ell_D": ell,
        "cap_pure_r4_over_abs_R": ALPHA_SQ_OVER_ELL_D6 * t8_squared(sectional_curvatures(0)) / (42 * ell**6),
        "bulk_pure_r4_over_abs_R": ALPHA_SQ_OVER_ELL_D6 * t8_squared(sectional_curvatures(1)) / (42 * ell**6),
        "warped_pure_r4_over_abs_R11": warped_reference / scale**6,
        "circle_powercount_r_minus_6": radius**-6,
        "circle_powercount_r_minus_9": radius**-9,
        "mkk_over_base_fixed_ell_D": 1 / scale,
        "mkk_GeV_at_unit_warped_v7": mkk_v1,
        "species_GeV_at_unit_warped_v7": species_v1,
        "max_warped_v7_single_unit_yukawa_kappa_1": (mkk_v1 * 1e9 / M_YUKAWA_EV)**2,
        "N7_per_v7_fixed_dimensionless_volume": n7_per_v7 * scale**6,
        "unit_flux_relative_D_spacing_at_v7_1": 2 / (n7_per_v7 * scale**6),
        "local_integrated_flux_ratio_fixed_torus_periods": scale**(21 / 11),
    }


def audit(patch):
    reference_radius = patch["Rc_at_filled_end_over_l11"]
    base_ell = patch["ell_over_l11"]
    n7_per_v7 = patch["N7_over_v7_fiducial"]
    warped = warped_cap_at_reference(patch)
    rows = [trajectory(x, reference_radius, base_ell, n7_per_v7, warped["warped_pure_r4_over_abs_R11"])
            for x in (1.36, reference_radius, 2, 3, 5, 7, 10)]
    return {
        "m_yukawa_meV": M_YUKAWA_EV * 1000,
        "alpha_sq_over_ell_D6": ALPHA_SQ_OVER_ELL_D6,
        "alpha_sq_over_standard_lp6": (2*pi)**2 / (3**2 * 2**13),
        "fiducial_tip_r4_ell8": t8_squared(sectional_curvatures(0)),
        "fiducial_bulk_r4_ell8": t8_squared(sectional_curvatures(1)),
        "h7_ricci_scalar_ell2": -42,
        "warped_tip_at_reference": warped,
        "ds_window": [str(F(9, 7)), str(F(3))],
        "fixed_A_x_relative_flux_band_if_B_readjusts": [sqrt(9 / 14), sqrt(3 / 2)],
        "reference_radius": reference_radius,
        "reference_ell": base_ell,
        "reference_N7_over_v7": n7_per_v7,
        "rows": rows,
    }
