"""Positive-ray evaluation of the numerical argument principle in the 16E port."""

import math
from fractions import Fraction

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq, root

from exterior import scattering, separation

THRESHOLDS = (.2, .1, .05, .02, .01, .005, .002, .001, 3e-4, 1e-4,
              1e-5, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14)
PAD = 1.8


def corotation_certificate(spin):
    """Exact rational signs from bounds on the lowest angular eigenvalue."""
    a = Fraction(str(spin))
    intervals = {
        Fraction("0.69"): ("0.276", "0.277", "1.85", "4"),
        Fraction("0.79"): ("0.386", "0.388", "0.89", "1.51"),
    }
    c_lo, c_hi, lam_lo, lam_hi = map(Fraction, intervals[a])
    assert (1 - c_hi)**2 < 1 - a*a < (1 - c_lo)**2
    rayleigh_upper = 4 - Fraction(20, 3) * c_lo + Fraction(10, 21) * c_hi**2
    assert lam_hi > rayleigh_upper
    if a == Fraction("0.69"):
        perturbation = 4 * c_hi + c_hi**2
        correction = Fraction("0.30")
        assert correction * (6 - perturbation) > perturbation**2
        assert lam_lo < 4 - Fraction(20, 3) * c_hi - correction
    else:
        assert lam_lo < 4 - 8 * c_hi
    d_lo = lam_lo * (lam_lo + 2) - 12 * a*a
    d_hi = lam_hi * (lam_hi + 2) - 12 * a*a
    assert d_lo > 0 or d_hi < 0
    return {
        "c_interval_exact": [str(c_lo), str(c_hi)],
        "lambda_interval_exact": [str(lam_lo), str(lam_hi)],
        "frobenius_numerator_real_interval_exact": [str(d_lo), str(d_hi)],
        "phase_sign": -1 if d_lo > 0 else 1,
        "sufficiently_small_gap_local_uhp_count": 0 if d_lo > 0 else 1,
    }


def gap_reflection(z, gap):
    # Principal log in the UHP. The expression using log(1+...) is stable away from the cuts.
    delta_z = 1j / math.pi * np.log1p(-2 * gap / (z + gap))
    return -delta_z / (2 + delta_z)


def make_interpolants(rows, phase_kind):
    k = np.array([row["k"] for row in rows])
    sign = np.sign(k)
    # The parent grid stores the unspliced reflection.
    ph = np.unwrap(np.angle(sign * np.array([complex(*row["R_bh"]) for row in rows])))
    signed_flux_slope = np.array([row["greybody"] / x for row, x in zip(rows, k)])
    return phase_kind(k, ph), phase_kind(k, signed_flux_slope)


def ray_winding(gap, tau, phase, flux_slope, density):
    """Bottom edge from -PAD*gap to +PAD*gap at Im k=0+.

    The real-axis signed flux determines the barrier magnitude. Parameterize each
    branch by the logarithm of the gap cross-ratio, including endpoint limits.
    """
    tmax = 1e8
    n = density * max(48, math.ceil(tau * gap * 6))
    t = np.r_[np.linspace(0, 4, n), np.geomspace(4, tmax, n)[1:]]
    edge = math.atanh(1 / PAD)
    outside_t = np.r_[-np.linspace(edge, 4, n), -np.geomspace(4, tmax, n)[1:]]
    crossings = []

    def detuning(t, inside):
        return gap * (math.tanh(t) if inside else 1 / math.tanh(t))

    def theta(t, inside):
        k = detuning(t, inside)
        angle = (2 * math.atan(2 * t / math.pi) if inside
                 else -math.pi / 2 + math.atan(t / math.pi))
        return float(phase(k)) + tau * k + angle

    for inside, ts in [(False, outside_t), (True, np.r_[-t[:0:-1], t])]:
        angles = [theta(x, inside) for x in ts]
        for a, b, pa, pb in zip(ts, ts[1:], angles, angles[1:]):
            lo, hi = sorted((pa, pb))
            for branch in range(math.ceil(lo / (2*math.pi)), math.floor(hi / (2*math.pi)) + 1):
                ray = 2 * math.pi * branch
                if not lo <= ray < hi:
                    continue
                t_cross = brentq(lambda t: theta(t, inside) - ray, min(a, b), max(a, b), xtol=1e-13)
                k = detuning(t_cross, inside)
                log_barrier_gain = .5 * math.log1p(-k * float(flux_slope(k)))
                log_wall_gain = 0. if inside else -.5 * math.log1p((math.pi / t_cross)**2)
                log_gain = log_barrier_gain + log_wall_gain
                crossings.append({
                    "branch": "inside" if inside else "left_outside",
                    "detuning_M": k, "t": t_cross, "log_gain": log_gain,
                    "direction": 1 if pb > pa else -1,
                })
    return sum(row["direction"] for row in crossings if row["log_gain"] > 0), crossings


def exterior_arc(gap, omega_h, spin, phase, slope, samples=25):
    height = min(.5 * gap, .012)
    edge = PAD * gap
    contour = np.r_[edge + 1j * np.linspace(0, height, samples),
                    np.linspace(edge, -edge, samples)[1:] + 1j * height,
                    -edge + 1j * np.linspace(height, 0, samples)[1:]]
    if gap < 1e-7:
        # The pinned solver's coalescing Frobenius coefficients are ill-conditioned here.
        # Use the small-detuning analytic jet of the sampled phase and signed flux.
        barrier = np.exp(1j * (phase(0) + contour * phase(0, 1)) - .5 * slope(0) * contour)
        method = "linear_corotation_jet"
    else:
        barrier = np.array([scattering(spin, omega_h + k, extent=38, tolerance=8e-12,
                                       flux_check=False, pole_search=True) for k in contour])
        method = "continued_exterior"
    return contour, barrier * gap_reflection(contour, gap), method


def pole_check(guess, gap, tau, omega_h, spin):
    """Refine a representative positive crossing via a complex radial solve."""
    k = guess["detuning_M"]
    y = min(guess["log_gain"] / tau, abs(k + gap) / 10)

    def solve(extent, tolerance):
        def residual(pair):
            z = complex(*pair)
            exterior = scattering(spin, omega_h + z, extent=extent, tolerance=tolerance,
                                  flux_check=False, pole_search=True)
            f = exterior * gap_reflection(z, gap) * np.exp(1j * tau * z) - 1
            return [f.real, f.imag]

        result = root(residual, [k, y], tol=1e-10)
        return result.x, float(np.linalg.norm(residual(result.x)))

    coarse, _ = solve(38, 8e-12)
    refined, residual = solve(49, 8e-13)
    return {
        "M_omega": [omega_h + float(refined[0]), float(refined[1])],
        "residual": residual, "refinement_change": float(np.linalg.norm(refined - coarse)),
    }


def evaluate(bank, grid_read):
    output = {"thresholds_M": THRESHOLDS, "certified_kerr_counts": 0, "events": {}}
    for event, remnant in bank["remnants"].items():
        omega_h, spin = remnant["m_Omega_H"], remnant["a"]
        grid = grid_read(remnant["exterior_grid"])["rows"]
        phase, slope = make_interpolants(grid, CubicSpline)
        alternate_phase, alternate_slope = make_interpolants(grid, PchipInterpolator)
        lam = float(separation(spin, omega_h).real)
        numerator = complex(lam * (lam + 2) - 12 * spin**2, 8 * spin * lam + 12 * omega_h)
        phi = np.angle(-1j * numerator)
        u0 = math.tanh(-math.pi / 2 * math.tan(phi / 2))
        angle_rate = 4 / (math.pi * (1 - u0*u0) * (1 + (2 * math.atanh(u0)/math.pi)**2))
        output["events"][event] = {
            "corotation_phase_rad": float(phi),
            "phase_interpolant_abs_difference_rad": abs(float(phi) - math.remainder(float(phase(0)), 2 * math.pi)),
            "corotation_local_certificate": corotation_certificate(spin),
            "greybody_slope": float(slope(0)),
            "small_gap_root_real_over_h": u0,
            "small_gap_root_imag_over_h2": -.5 * float(slope(0)) * u0 / angle_rate,
            "by_offset": [],
        }
        offsets = output["events"][event]["by_offset"]
        for epsilon in bank["epsilons"]:
            tau = -2 * next(row["rstar_wall_M"] for row in bank["parameter_sets"]
                            if row["remnant"] == event and row["epsilon"] == epsilon)
            offsets.append({"epsilon": epsilon, "propagation_delay_M": tau, "counts": []})
        for gap in THRESHOLDS:
            contour, loop_arc, method = exterior_arc(gap, omega_h, spin, phase, slope)
            for offset in offsets:
                tau = offset["propagation_delay_M"]
                turns, crossings = ray_winding(gap, tau, phase, slope, density=1)
                refined, _ = ray_winding(gap, tau, alternate_phase, alternate_slope, density=2)
                max_arc = float(np.max(abs(loop_arc) * np.exp(-tau * contour.imag)))
                if turns != refined or max_arc >= 1:
                    raise ArithmeticError((event, gap, tau, turns, refined, max_arc))
                output_row = {
                    "threshold_M": gap, "numerical_winding": turns,
                    "alt_winding": refined, "max_sampled_arc_gain": max_arc, "arc_method": method,
                    "min_ray_log_gain_abs": min((abs(row["log_gain"]) for row in crossings), default=None),
                    "threshold_exceeds_resolution_floor": bool(gap >= 128 * math.ulp(omega_h)),
                    "crossings": crossings,
                }
                if gap in (.05, .2) and offset["epsilon"] == 1e-80:
                    viable = [row for row in crossings if row["log_gain"] > 0 and row["branch"] == "inside"]
                    if viable:
                        output_row["representative_pole"] = pole_check(
                            max(viable, key=lambda row: row["log_gain"]), gap, tau, omega_h, spin)
                offset["counts"].append(output_row)
    return output
