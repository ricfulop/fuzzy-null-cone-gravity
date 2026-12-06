"""Deterministic checks of published kernels and explicitly scoped algebra."""
import math
from fractions import Fraction as Q

import mpmath as mp
import numpy as np


def pole_audit():
    # Platania–Wetterich Eq. (9), w=z², alpha=-2/5 (their Fig. 8).
    a = Q(2, 5)
    series = {n: [Q(1) + a, *(a / (2*k + 1) for k in range(1, n+1))]
              for n in (1, 2, 4, 8)}
    rows = []
    for n, coefficients in series.items():
        coefficients = [float(c) for c in coefficients]
        roots = np.polynomial.polynomial.polyroots(coefficients)
        z_roots = sorted([complex(sign*np.sqrt(complex(w))) for sign in (-1, 1) for w in roots],
                         key=lambda z: (round(z.real, 9), z.imag))
        residual = max(abs(np.polynomial.polynomial.polyval(z*z, coefficients))
                       for z in z_roots)
        counts = {}
        for radius in (0.9, 1.2, 5.0):
            counts[str(radius)] = winding(
                lambda z: np.polynomial.polynomial.polyval(z*z, coefficients), radius)
        rows.append({"order_in_w": n, "zeros_in_z": [point(z) for z in z_roots],
                     "max_absolute_residual": format(residual, ".3e"),
                     "discrete_winding_by_radius": counts})

    # P_[1/1](w)=(7/5-(53/75)w)/(1-(3/5)w).
    # Residue of G(z)=1/[z P(z²)] at either simple nonzero root.
    w = Q(105, 53)
    residue = (1 - Q(3, 5)*w) / (2*w*(-Q(53, 75)))
    epsilon = mp.mpf("1e-25")
    tanh = []
    for n in range(6):
        lo, hi = n*mp.pi, (n+mp.mpf("0.5"))*mp.pi - epsilon
        y = bisect(lambda v: v*mp.tan(v)-1, lo, hi)
        tanh.append({"n": n, "positive_imaginary_root": digits(y),
                     "residue": digits(-1/(y*y+2)),
                     "absolute_residual": mp.nstr(abs(y*mp.tan(y)-1), 4)})
    return {"published_atanh_kernel": {"alpha": str(-a), "exact_extra_poles": 0,
                                      "cut_thresholds_z": [-1, 1]},
            "taylor_truncations": rows,
            "pade_1_1": {"w_zero_of_P": str(w), "w_pole_of_P": "5/3",
                         "absolute_z_pole_of_G": digits(mp.sqrt(mp.mpf(w.numerator)/w.denominator)),
                         "propagator_residue_at_each_nonzero_pole": str(residue)},
            "draper_tanh": {"z": "c_X*s, X in {R,C}", "positive_imaginary_poles": tanh}}


def bisect(function, lo, hi):
    if not function(lo) < 0 < function(hi):
        raise ValueError("expected a rising sign bracket")
    for _ in range(150):
        mid = (lo+hi)/2
        if function(mid) > 0:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2


def digits(value):
    return format(float(value), ".12g")


def point(value):
    return [digits(value.real), digits(value.imag)]


def winding(function, radius):
    counts = []
    for n in (2048, 8192):
        nodes = radius*np.exp(2j*np.pi*np.arange(n)/n)
        values = function(nodes)
        phase_steps = np.angle(np.roll(values, -1)/values)
        if max(abs(phase_steps)) >= np.pi/4 or min(abs(values)) < 1e-7:
            raise ValueError("contour undersampled or too close to zero")
        counts.append(round(sum(phase_steps)/(2*np.pi)))
    if counts[0] != counts[1]:
        raise ValueError("winding did not stabilize under refinement")
    return counts[0]


def entire_audit():
    # Log magnitude of the normalized propagator 1/[z exp(H(z))].
    # Modesto Eq. (35), zeta(w)=exp(-w²), appendix monomial p(z)=z⁴.
    rows = []
    for index in range(24, 73):
        radius = mp.mpf(index)/40
        x = radius**8
        h_real_ray = (mp.euler + mp.log(x) + mp.e1(x))/2
        h_growth_ray = (mp.euler + mp.log(x) - mp.ei(x))/2
        rows.append({"radius": float(radius),
                     "exp_linear_damping_ray": float(-radius-mp.log(radius)),
                     "exp_linear_growth_ray": float(radius-mp.log(radius)),
                     "modesto_positive_real_ray": float(-h_real_ray-mp.log(radius)),
                     "modesto_pi_over_8_ray": float(-h_growth_ray-mp.log(radius))})
    return rows


def matter_audit():
    # 1707.01107 Eqs. (4), (5), (9). Positive sign multiplies lambda_4.
    def optimized(lam):
        fg = 5*(1-4*lam)/(18*mp.pi*(1-2*lam)**2)
        fl = (165-8*lam*(61+lam*(-49+4*lam)))/(6*mp.pi*(3+2*lam*(-5+4*lam))**2)
        return fg, fl

    gn, lam = mp.mpf("3.29"), mp.mpf("-4.51")
    fg, fl = optimized(lam)
    fs = mp.mpf("0.0097")
    b_y = mp.mpf(41)/(96*mp.pi**2)
    # 2508.03563 Appendix A: lambda=0, beta_h=0, held-fixed Newton coupling.
    # Removable a=1 limits checked analytically.
    regulators = []
    for a in map(mp.mpf, ("0.1", "0.5", "1", "2", "10", "100")):
        litim = a*(2-2*a+(1+a)*mp.log(a))/(a-1)**3 if a != 1 else mp.mpf(1)/6
        exp = a*(a-1-mp.log(a))/(a-1)**2 if a != 1 else mp.mpf(1)/2
        factor = 5/(3*mp.pi)
        regulators.append({"shape_amplitude": float(a), "litim_f_g_over_G": digits(factor*litim),
                           "exponential_f_g_over_G": digits(factor*exp)})
    return {"optimized_f_g_over_G": digits(fg), "optimized_A_lambda_over_G": digits(fl),
            "optimized_f_g": digits(gn*fg), "optimized_A_lambda": digits(gn*fl),
            "optimized_Lambda_star": str(lam), "optimized_G_star": str(gn),
            "gY_nonzero_fixed_point_1803_04027": digits(mp.sqrt(fs/b_y)),
            "beta_prime_at_nonzero_fixed_point_1803_04027": "0.0194",
            "Litim_exponential_fixed_lambda_zero_beta_h_zero": regulators,
            "spectral_template_2507_17862": {
                "fg_safe_example": 0.00847, "fg_free_examples": [0.013, 0.025, 0.034],
                "fg_coefficients_selected_for_trajectories": True,
                "gY_star_reported": 0.455, "yt_star_reported": 0.462,
                "computed_A_lambda": None
            },
            "source_mass_GeV": {
                "1707.01107": {"top_running": 161, "top_pole": 171, "Higgs": 132},
                "1803.04027": {"top_pole": 178, "top_pole_nonuniversal_benchmark": 182},
                "0912.0208": {"Higgs_at_reference_top_171_2": 126.3},
                "2107.07949": {"three_loop_Higgs_at_top_173_and_zero_quartic": 129}
            }}


def eikonal_audit():
    # Eq. (3.22) of 1407.5597, multiply off-diagonal by M^4 after b=x/M.
    # L*M=10^6, A=3|gamma| M^4 is dimensionless.
    grid = [round(10**(1+index/32), 8) for index in range(65)]
    x_values = sorted(set([1, 2, 4, 20, *grid]))
    cases = []
    for a in (0, 1, 4000000):
        for x in x_values:
            b = mp.mpf(str(x))
            d = mp.log(mp.mpf(10**6)/b)
            w = mp.mpf(a)/b**4
            cases.append({"b_times_M": x, "A": a, "diagonal": digits(d),
                          "lower_eigenvalue": digits(d-w), "upper_eigenvalue": digits(d+w)})
    return cases


def fluctuation_coefficients():
    # Knorr, 2606.18343v1 Eqs. (7)–(9), gauge beta=1.
    g_star = 570*mp.pi/833
    a_h = 7/(20*mp.pi)
    c_h = (5927+3360*(mp.log(2*g_star)-mp.euler))/(9600*mp.pi)
    return {"gauge_beta": 1, "g_star": digits(g_star),
            "A_h_log_coefficient": digits(a_h), "C_h_finite_term": digits(c_h)}


def finite_spin_audit():
    rows = []
    for spin in range(3, 13):
        angle = 3*mp.pi/(2*(spin-1))
        # Choose the (counter)phase to align i*s^(J-1) with the positive real axis.
        correction = mp.j*mp.exp(mp.j*angle*(spin-1))/100
        rows.append({"spin": spin, "arg_s_over_pi": digits(angle/mp.pi),
                     "linearized_modulus": digits(abs(1+correction))})
    return rows


def run():
    with mp.workdps(55):
        return {"pole_audit": pole_audit(), "entire_rays": entire_audit(),
                "matter_audit": matter_audit(), "eikonal": eikonal_audit(),
                "fluctuation_two_point_coefficients": fluctuation_coefficients(),
                "finite_spin_upper_half_plane": finite_spin_audit()}
