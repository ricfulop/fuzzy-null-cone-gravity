"""Fixed spacetime-volume curvature response and entropy-slope check."""
from fractions import Fraction as F
from math import pi
import mpmath as mp


def geometry(radius, curvature, kind):
    """Exact axis-centered tip and waist geometry in two homogeneous families."""
    root = mp.sqrt(curvature)
    if kind == "static":
        waist = mp.sin(root * radius) / root
        volume = 8 * mp.pi * mp.quad(
            lambda r: (radius - r) * (mp.sin(root * r) / root)**2, [0, radius])
    else:
        waist = mp.tanh(root * radius) / root
        volume = 8 * mp.pi / 3 * mp.quad(
            lambda t: (mp.tanh(root * t) / root)**3, [0, radius])
    return 4 * mp.pi * waist**2, volume


def compute():
    # Solve for the R and Ruu multipliers from Einstein static and de Sitter.
    backgrounds = {"static": (6, 0, F(-1, 3), F(-2, 15)),
                   "de_sitter": (12, -3, F(-2, 3), F(-2, 3))}
    static, ds = backgrounds.values()
    a_r, v_r = static[2] / static[0], static[3] / static[0]
    a_uu = (ds[2] - ds[0] * a_r) / ds[1]
    v_uu = (ds[3] - ds[0] * v_r) / ds[1]
    at_v = (a_r - v_r / 2, a_uu - v_uu / 2)
    rows = []
    with mp.workdps(45):
        for name, (scalar, timelike, _, _) in backgrounds.items():
            for radius in (1, 3):
                curvature = mp.mpf("0.000001") / radius**2
                area0, volume0 = 4 * mp.pi * radius**2, 2 * mp.pi / 3 * radius**4
                _, volume = geometry(radius, curvature, name)
                fixed_radius = mp.findroot(lambda length: geometry(length, curvature, name)[1] / volume0 - 1,
                                           radius)
                area, fixed_volume = geometry(fixed_radius, curvature, name)
                measured = (area / area0 - 1) / (curvature * radius**2)
                predicted = at_v[0] * scalar + at_v[1] * timelike
                rows.append(dict(background=name, radius=radius, fixed_v_coefficient=float(measured),
                                 prediction=float(predicted), error=float(abs(measured - (
                                     mp.mpf(predicted.numerator) / predicted.denominator))),
                                 volume_error=float(abs(fixed_volume / volume0 - 1)),
                                 fixed_radius_volume_ratio=float(volume / volume0)))
    slope = []
    c_log, gamma = 1.5, 0.274
    for level in (64, 256, 1024, 4096, 16384):
        area = 4 * pi * gamma * level
        radius = (area / (4 * pi))**0.5
        alpha = c_log / (pi * radius**2)
        with mp.workdps(45):
            centered = 1 - 2*mp.mpf(c_log) / (4*mp.pi*gamma) * mp.log1p(mp.mpf(2)/(level-1))
            err = abs(centered - (1-alpha))
        slope.append(dict(k=level, radius_over_planck=radius, entropy_loss=alpha,
                          conditional_response_gain=alpha/(1-alpha),
                          discrete_slope_error=float(err)))
    # Contracted Bianchi coefficient: (1/2 - 1/4) dR = -(8 pi G/4) dT.
    bianchi = F(1, 2) - F(1, 4)
    return dict(fixed_duration_area=[str(a_r), str(a_uu)], fixed_duration_v4=[str(v_r), str(v_uu)],
                fixed_v4_area=[str(x) for x in at_v], geometry=rows,
                log_slope=slope, c_log=c_log, gamma=gamma, bianchi_coefficient=str(bianchi),
                leading_verified=at_v == (F(-2, 45), F(-1, 15))
                and max(r["error"] for r in rows) < 1e-6,
                exact_microscopic_variation_available=False, tidal_tensor_determined=False)
