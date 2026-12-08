"""Evaluate the stated IR equations and observational translations in their domains."""
from fractions import Fraction as Q
from math import cos, sin, sqrt


def calculate():
    # z is the eigenvalue of the rescaled box divided by m^2 in Eq. (3.26).
    response = [{"box_over_m2": z, "einstein_tensor_response": str(Q(z, z - 1)),
                 "mirage_source_response": str(Q(1, z - 1))}
                for z in (0, 2, 10, 100, 1000)]
    # Eq. (3.40): integrate the spherical halo density over the Euclidean ball.
    halos = []
    for x in (0.01, 0.1, 1, 2, 3):
        enclosed = x * sin(x) + cos(x) - 1
        halos.append({"radius_times_m_cross": x, "halo_mass_over_source": enclosed,
                      "radial_force_over_newton": 1 + enclosed})
    # From the retained factor (omega^2 - k^2/5 + m^2) with the vacuum term removed.
    wave = [{"k_over_m": k, "massless_omega2_over_m2": k*k,
             "additional_branch_omega2_over_m2": str(Q(k*k, 5) - 1)}
            for k in (0, 1, 2, 3, 10)]
    eg = []
    for z, value, low, high, gr in (("0.555", "0.36", "0.05", "0.06", "0.401"),
                                     ("0.316", "0.40", "0.09", "0.11", "0.452")):
        eg.append({"z": z, "measured": value, "error_minus": low, "error_plus": high,
                   "fiducial_GR": gr, "measurement_over_GR": str(Q(value) / Q(gr)),
                   "stat_interval_over_GR": [str((Q(value) - Q(low)) / Q(gr)),
                                              str((Q(value) + Q(high)) / Q(gr))]})
    # Positive edge of a 1.96 sigma Gaussian translation of the oLCDM constraint.
    curvature = -Q("0.0024") + Q("1.96") * Q("0.0016")
    return {"linear_tensor_response": response, "static_point_halo": halos, "wave_factors": wave,
            "EG": eg, "GW170817_speed_fraction": ["-3/1000000000000000", "7/10000000000000000"],
            "cassini_gamma_minus_one": ["21/1000000", "23/1000000"],
            "open_flrw": {"oLCDM_DESI_CMB_center": "-0.0024", "oLCDM_DESI_CMB_sigma": "0.0016",
                          "untruncated_gaussian_positive_edge_1p96sigma": str(curvature),
                          "conditional_curvature_radius_over_hubble_radius_lower": 1 / sqrt(float(curvature)),
                          "Milne_omega_k": 1, "exact_coasting_deceleration": 0}}
