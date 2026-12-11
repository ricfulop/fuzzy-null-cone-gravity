"""Fixed-t heavy dispersion, endpoint tests, and Schwarzschild benchmarks."""
import math

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import j0

from kernel import density, grid, pole, rule


PI = math.pi


def lensing():
    with mp.workdps(45):
        c = mp.mpf(299792458)
        gm, b = mp.mpf("1.3271244e20"), mp.mpf("6.957e8")
        au, hbarc = mp.mpf("1.495978707e11"), mp.mpf("1.973269804e-16")
        epsilon = gm / (c * c * b)
        arcs = 648000 / mp.pi
        # Expand the impact parameter in the turning-point radius first.
        # With x = r_min/r, (1 - x^3)/(1 - x^2) remains regular at x = 1.
        def integral(power):
            def transformed(z):
                x = 1 - z*z
                return 2 / mp.sqrt(2 - z*z) * ((1 + x + x*x) / (1 + x))**power
            return mp.quad(transformed, [0, 1])
        coefficient = 3 * integral(2) + 2 * integral(1)
        shapiro = 4 * gm / c**3 * mp.log(4 * (mp.mpf("1.016") * au) * (mp.mpf("8.43") * au)
                                        / (mp.mpf("1.6") * b)**2)
        answer = {
            "solar_arcsec": 4 * epsilon * arcs,
            "two_pm_coefficient": coefficient,
            "two_pm_microarcsec": coefficient * epsilon**2 * arcs * 10**6,
            "shapiro_us": shapiro * 10**6,
            "solar_uv": (hbarc / (b * mp.mpf("3.29e15")))**2,
            "solar_species_uv": (hbarc / (b * mp.mpf("4.76005e16")))**2,
        }
    answer = {key: float(value) for key, value in answer.items()}
    transform = quad(lambda q: j0(q) * math.exp(-.04*q), 0, 850, limit=350,
                     epsabs=1e-12, epsrel=1e-12)[0]
    answer["fourier_transform_error"] = abs(transform - 1 / math.hypot(1, .04))
    return answer


def absorptive(energy, q2, continuation=False):
    """Spin-2 heavy model, with an optional n=1 fixed-t continuation in the wedge."""
    s = np.atleast_1d(energy).astype(float)
    values = np.zeros(s.size)
    for offset in range(0, len(s), 32):
        ss = s[offset:offset + 32]
        n = np.arange(1, int(ss.max()) + 1)[None, :]
        u = ss[:, None] / n
        physical = (u >= 1) & (u <= 2.5) & (ss[:, None] > q2)
        e = np.where(physical, q2 / u, 0.25)
        contributions = np.where(physical, -pole(n, e) * density(u) * (u / n), 0.)
        den = np.where(ss > q2, q2 * (ss - q2), 1)
        values[offset:offset + len(ss)] = PI * ss**3 / den * np.sum(contributions, axis=1)
    if continuation:
        # For n=1, residue = -e(1-e). The (s-q2) factor cancels
        # the helicity prefactor denominator, leaving pi*s^2*rho(s).
        values = np.where((s >= 1) & (s <= q2), PI * s**2 * density(s), values)
    return values


def dispersion(q2, nu, cutoff, continuation=False, order=16):
    d0 = 1 - q2 / 2
    spacing = np.linspace(0, math.log(cutoff / d0), 126)
    ends = np.unique(np.r_[d0, d0 * np.exp(spacing[1:-1]), cutoff,
                           [x for x in (1.5 - q2 / 2, 2 - q2 / 2, 2.5 - q2 / 2, q2 / 2)
                            if d0 < x < cutoff]])
    d, weights = grid(ends, order)
    rho = absorptive(d.ravel() + q2 / 2, q2, continuation).reshape(d.shape)
    if abs(nu) <= d0:
        values = 2 * nu**2 * rho / (d * (d*d - nu*nu))
        return complex(np.sum(values * weights) / PI)
    rho0 = absorptive(abs(nu) + q2 / 2, q2, continuation)[0]
    subtract = 2 * nu**2 * rho / (d * (d + abs(nu))) - rho0
    pv = np.sum(weights * subtract / (d - abs(nu))) + rho0 * math.log((cutoff - abs(nu)) / (abs(nu) - d0))
    return complex(pv / PI, rho0)


def windowed_sensitivity(cutoff, order=20, continuation=False):
    alpha, mass = 1000., 0.01943270798886
    xs, ws = rule(order)
    q = math.sqrt(2) * (0.5 + (0.5 - 0.0001) * xs)
    w = q * ws * np.exp(1 - 1 / (1 - q*q / 2))
    nu = alpha - q*q / 2
    # b = 10 R_s, R_s = E/(4*pi) in the benchmark's Planck units.
    w *= j0(q * 10 * mass**2 * math.sqrt(alpha) / (4 * PI))
    result = np.array([dispersion(float(qj*qj), float(n), cutoff, continuation) for qj, n in zip(q, nu)])
    return float(abs(w @ nu**2 / (w @ result.real)))


def asymptotic_angular_weight(log_s):
    # In the forward scaling window Q = O(1/log(s)), the gamma ratio
    # tends to n^(-Q/u), with rho(s) / s^2 from the continuous tower.
    u, w = grid([1, 1.75, 2.5], 48)
    upper = 0.05
    return float(PI * np.sum(w * density(u) * (-np.expm1(-2 * log_s * upper / u)))
                 / (2 * log_s))


def check():
    rows = []
    for q2 in (.05, .10, .25, .50, 1., 1.50, 1.90):
        y = absorptive([64., 128.], q2)
        rows.append({"q2": q2, "slope": float(np.log2(y[1] / y[0])),
                     "fixed_q2_bound_exponent": 2 - 2 * q2 / 2.5})
    forward_edge = []
    for q2 in (1e-6, .001, .01, 1.99):
        y = absorptive([64., 128.], q2)
        forward_edge.append({"q2": q2, "slope": float(np.log2(y[1] / y[0]))})
    # Explicit crossed-heavy absorptive wedge that the physical-angle check omits.
    q2, s = 1.8, 1.4
    rho_physical = absorptive(s, q2)[0]
    rho_continued = absorptive(s, q2, True)[0]
    wedge = {"q2": q2, "s": s, "target": float(rho_physical), "continued_n1": float(rho_continued),
             "gap_integral_target": dispersion(q2, 0.06, 128).real,
             "gap_integral_continued": dispersion(q2, 0.06, 128, True).real}
    tail = [{"cutoff": c, "re": dispersion(.25, .5, c).real}
            for c in (16, 64, 128, 1024, 2500, 6000)]
    sens = [{"cutoff": c, "sensitivity": windowed_sensitivity(c)} for c in (2500., 3500., 6000.)]
    sens.append({"cutoff": 2500., "sensitivity": windowed_sensitivity(2500., 20, True),
                 "continued_n1": True})
    return {
        **lensing(), "slope_max": max(row["slope"] for row in rows), "slopes": rows, "additional_slopes": forward_edge,
        "c2_sensitivity": sens[0]["sensitivity"], "c2_cutoffs": sens, "subgap_tail": tail, "wedge": wedge,
        "angular_asymptotic": [{"log_s": k, "log_s_times_weight": k * asymptotic_angular_weight(k)}
                               for k in (20, 50, 100, 300, 1000)],
    }
