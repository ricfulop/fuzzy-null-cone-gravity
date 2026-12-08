"""Conditional cosmology with sudden decay and a specified bath."""
from math import pi, sqrt

M4 = 2.435e18
BBN_MEV = 4.1
DR_MAX = 2.99 + 1.96 * 0.17 - 3.046


def decay_temperature(mass, width_boost=1, visible=1, gstar=10.75):
    gamma = width_boost * mass**3 / (8 * pi * M4**2)
    return 1000 * (90 / (pi**2 * gstar))**0.25 * visible**0.25 * sqrt(gamma * M4)


def reheating(axion_gev, saxion_gev, gravitino_gev):
    axion_temp = decay_temperature(axion_gev)
    boost_visible_only = (BBN_MEV / axion_temp)**2
    dark_factor = 43 / 7  # g* = g*s = 10.75 at reheating.
    dark_fraction_max = DR_MAX / (dark_factor + DR_MAX)
    boost_at_dark_limit = boost_visible_only / sqrt(1 - dark_fraction_max)
    max_f_over_weighted_gauge_charge = M4 / sqrt(
        32 * pi**2 * (boost_visible_only - 1)
    )
    high_gstar = 106.75
    oscillation_T = (90 / (pi**2 * high_gstar))**0.25 * sqrt(axion_gev * M4)
    # Scale factor between H=m and H=Gamma on the radiation-dominated trajectory.
    # g* changes at fixed comoving visible entropy.
    # Entropy conservation gives growth = (Tosc/T) *
    # (g*_osc/g*s_osc) * (g*s(T)/g*(T)).
    # Use g*_osc = g*s_osc, g* = 3.36 and g*s = 3.91 after e+e- annihilation.
    late_gstar, late_gstar_s = 3.36, 3.91
    t_decay_background = decay_temperature(axion_gev, gstar=late_gstar) / 1000
    growth = oscillation_T / t_decay_background * late_gstar_s / late_gstar
    # For r = rho_a/rho_vis before decay and zero pre-existing dark radiation,
    # Bdr*r/(1+(1-Bdr)*r) <= DR_MAX/dark_factor.
    dr_ratio = DR_MAX / dark_factor
    max_r_all_dark = dr_ratio
    growth_before_neutrino_decoupling = oscillation_T * 1000 / BBN_MEV
    return {
        "axion_gravity_MeV_diagnostic": axion_temp,
        "axion_gravity_MeV_gstar_3p36_diagnostic": decay_temperature(axion_gev, gstar=3.36),
        "saxion_gravity_MeV_diagnostic": decay_temperature(saxion_gev),
        "gravitino_gravity_MeV_diagnostic": decay_temperature(gravitino_gev),
        "bbn_MeV": BBN_MEV,
        "bbn_temperature_ratio": BBN_MEV / axion_temp,
        "minimum_gravity_only_mass_GeV": axion_gev * (BBN_MEV / axion_temp)**(2 / 3),
        "width_boost_visible_only_min": boost_visible_only,
        "delta_neff_upper_gaussian_illustration": DR_MAX,
        "decoupled_radiation_branch_max_at_10p75": dark_fraction_max,
        "width_boost_at_max_dr_branch": boost_at_dark_limit,
        "max_f_over_sqrt_sum_d_alpha2_C2_GeV": max_f_over_weighted_gauge_charge,
        "theta1_f_max_GeV_no_domination_instant_osc": M4 * sqrt(6 / growth),
        "axion_oscillation_temperature_GeV_H_eq_m": oscillation_T,
        "illustrative_growth_r_same_entropy": growth,
        "no_domination_entropy_factor_at_f_theta_1e13_GeV": max(1, (1e13 / M4)**2 * growth / 6),
        "all_dark_r_max_pre_neutrino_decoupling": max_r_all_dark,
        "all_dark_rho_a_over_photons_max_after_annihilation": DR_MAX * (7 / 8) * (4 / 11)**(4 / 3),
        "dark_min_dilution_at_4p1_MeV_and_f_theta_1e13_GeV": max(
            1, (1e13 / M4)**2 * growth_before_neutrino_decoupling / (6 * max_r_all_dark)
        ),
        "higgs_tree_matching_quartic_proxy": 125.1**2 / (2 * 246.22**2),
    }
