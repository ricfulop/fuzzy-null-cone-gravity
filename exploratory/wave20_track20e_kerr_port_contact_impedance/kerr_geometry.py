"""Kerr cylinder geometry in M=1 units, including its small Brown–York eigenvalue."""

from math import pi, sqrt

import mpmath as mp

MSUN_LENGTH = 1476.625
PLANCK_LENGTH = 1.616255e-35


def scales(spin, mass):
    d = 2 * sqrt(1 - spin**2)
    p = 1 + d / 2
    ra = sqrt(2 * p)
    kappa = d / (4 * p)
    mu = mass * MSUN_LENGTH / PLANCK_LENGTH
    return {
        "r_plus": p, "Omega_H": spin / (2 * p), "kappa_H": kappa,
        "r_wall_offset_M": d / (4 * p**2 * mu**2),
        "area_entropy": pi * (ra * mu)**2,
        "lambda_by_slot": dict(zip(
            ("r_plus", "R_A", "1/kappa_H", "(R_A/l_P)/kappa_H"),
            (p, ra, 1 / kappa, ra * mu / kappa),
        )),
    }


def leading(spin, mass, x):
    """x=cos²θ. All entries use the slice-normal orthonormal boundary frame."""
    p, omega, off = (scales(spin, mass)[k] for k in
                     ("r_plus", "Omega_H", "r_wall_offset_M"))
    e = PLANCK_LENGTH / (MSUN_LENGTH * mass)
    d = 2 * (p - 1)
    sigma = p**2 + spin**2 * x
    a_block = (2 * p)**2
    a_r = 8 * p**2 - spin**2 * d * (1 - x)
    frame_drag_derivative = omega * (1 / p - a_r / a_block)
    b = p / sqrt(sigma)
    n_over_e = d / (2 * p * sqrt(sigma))
    surface_trace_over_e = n_over_e * a_r / (2 * a_block)
    twist = -a_block * sqrt(1 - x) * frame_drag_derivative / (2 * sigma**1.5)
    ratio = (surface_trace_over_e / b + (twist / b)**2) * e**2
    return dict(ratio=ratio, coefficient=ratio/e**2, offset=off)


def exact(spin, mass, x):
    """Use unrounded r_w and extract the eigenvalue from the 2x2 determinant."""
    with mp.workdps(118):
        a, mass, x = (mp.mpf(str(v)) for v in (spin, mass, x))
        d = 2 * mp.sqrt(1 - a*a)
        p = 1 + d/2
        e = mp.mpf("1.616255e-35") / (mp.mpf("1476.625") * mass)
        off = d * e**2 / (4*p**2)
        r = p + off
        delta = off * (d + off)
        sigma = r*r + a*a*x
        block = (r*r+a*a)**2 - a*a*delta*(1-x)
        block_r = 4*r*(r*r+a*a) - a*a*2*(r-1)*(1-x)
        n = mp.sqrt(delta/sigma)
        lapse_log_r = ((2*(r-1))/delta + 2*r/sigma - block_r/block)/2
        b = n*lapse_log_r
        s_theta = n*r/sigma
        s_phi = n*block_r/(2*block)-s_theta
        w_r = 2*a/block*(1-r*block_r/block)
        v = -block*mp.sqrt(1-x)*w_r/(2*sigma**mp.mpf("1.5"))

        p00 = -s_theta-s_phi
        p_phiphi = b+s_theta
        p_thetatheta = b+s_phi
        det = p00*p_phiphi-v*v
        plus = (p00+p_phiphi+mp.sqrt((p00-p_phiphi)**2+4*v*v))/2
        minus = det/plus
        ratio = -minus/max(plus,p_thetatheta)
        # χ = ∂t + Ω_H∂φ is not exactly normal to the t cut.
        lapse = mp.sqrt(delta*sigma/block)
        dragging = 2*a*r/block
        shift = (a/(2*p)-dragging)*mp.sqrt(block*(1-x)/sigma)/lapse
        chi_square_scaled = p00-2*v*shift+p_phiphi*shift*shift
        return dict(ratio=float(ratio), Pi00=float(p00), angular_min=float(min(plus,p_thetatheta)),
                    Pi_chi_chi_over_lapse_sq=float(chi_square_scaled))


def audit(events):
    output = []
    for key, data in events.items():
        a, mass = data["a"], data["mass_source"]
        geo = scales(a, mass)
        assert abs(geo["area_entropy"] / data["s"] - 1) < 1e-14
        for slot, value in geo["lambda_by_slot"].items():
            assert abs(value / data["maps"][slot] - 1) < 1e-14
        points = []
        for index in range(101):
            x = index / 100
            lo, hi = leading(a, mass, x), exact(a, mass, x)
            assert hi["Pi00"] < 0 < hi["angular_min"]
            assert hi["Pi_chi_chi_over_lapse_sq"] < 0
            assert abs(hi["ratio"] / lo["ratio"] - 1) < 1e-13
            points.append(dict(cos_theta_squared=x, **hi, leading_coefficient=lo["coefficient"]))
        output.append(dict(key=key, spin=a, mass_source=mass, **geo, points=points))
    return output
