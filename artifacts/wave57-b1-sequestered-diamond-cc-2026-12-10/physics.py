"""Fixed-history causal diamonds. Units are H0=1 except for vacuum densities."""
from fractions import Fraction
import json
from math import comb, log10, pi
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
RHO_OBS = Fraction("2.51e-47")
OMEGA_R, OMEGA_M = 9.2e-5, .3153
OMEGA_L = 1 - OMEGA_M - OMEGA_R
TRANSITIONS = {
    "EW": (1e15, Fraction("246")**4),
    "QCD": (1e12, Fraction("0.2")**4),
}


def shift_test():
    # Fraction arithmetic independently evaluates both sides of the subtraction.
    densities = [Fraction("0.002"), Fraction("-0.008"), Fraction("0.01")]
    weights = [Fraction(1, 17), Fraction(4, 17), Fraction(12, 17)]

    def residual(values):
        mean = sum(w * v for w, v in zip(weights, values))
        return [v - mean for v in values]

    def flux_source(values):
        # Trace-average of T=-4*rho, in density units with a fixed flux remainder.
        trace_average = sum(-4 * w * v for w, v in zip(weights, values))
        return [-v - trace_average / 4 + Fraction(3, 11) for v in values]

    rungs = {name: Fraction(scale)**4 for name, scale in
             [("QCD", ".2"), ("EW", "246"), ("SUSY_benchmark", "1e3"),
              ("unification_benchmark", "2e16"), ("species", "3.989027e16")]}
    sweep = [RHO_OBS * Fraction(10)**e for e in range(0, 121)]
    global_residual = flux_residual = Fraction(0)
    for c in {*rungs.values(), *sweep}:
        for sign in (-1, 1):
            shifted = [v + sign * c for v in densities]
            global_residual = max(global_residual,
                                  *(abs(a-b) for a, b in zip(residual(shifted), residual(densities))))
            flux_residual = max(flux_residual,
                                *(abs(a-b) for a, b in zip(flux_source(shifted), flux_source(densities))))
    return {"sweep_decades": 120, "sweep_magnitudes": len(sweep),
            "global_max_residual": float(global_residual), "flux_max_residual": float(flux_residual),
            "largest_unsequestered_ratio": float(max(sweep)/RHO_OBS),
            "rung_ratios": {name: float(value/RHO_OBS) for name, value in rungs.items()}}


def history(initial, end):
    def h_regular(a):
        return (OMEGA_R + OMEGA_M*a + OMEGA_L*a**4)**.5

    def conformal(lo, hi):
        return quad(lambda a: 1/h_regular(a), lo, hi, epsabs=0, epsrel=3e-12)[0]

    half = conformal(initial, end)/2
    tip = brentq(lambda a: conformal(initial, a)-half, initial, end, xtol=5e-30)

    def radius(a):
        return conformal(initial, a) if a <= tip else conformal(a, end)

    def weight(a):
        return (4*pi/3) * a**4/h_regular(a) * radius(a)**3

    def four_volume(lo, hi):
        points = [p for p in (tip, OMEGA_R/OMEGA_M) if lo < p < hi]
        return quad(weight, lo, hi, points=points, epsabs=0, epsrel=3e-10)[0]

    def horizon_ratio(a):
        return h_regular(a)*radius(a)/a

    total = four_volume(initial, end)
    # The expanding and contracting null sheets can cross the apparent horizon.
    grid = sorted({max(initial, 1e-20), tip, end, *(end*10**(-i/12) for i in range(241)
                                                   if initial < end*10**(-i/12) < end)})
    crossings = [brentq(lambda a: horizon_ratio(a)-1, lo, hi, xtol=5e-30)
                 for lo, hi in zip(grid, grid[1:])
                 if (horizon_ratio(lo)-1)*(horizon_ratio(hi)-1) < 0]
    edges = [initial, *crossings, end]
    untrapped = sum(four_volume(lo, hi) for lo, hi in zip(edges, edges[1:])
                    if horizon_ratio((lo+hi)/2) <= 1) / total
    rows = {}
    for label, (z, jump) in TRANSITIONS.items():
        a_transition = 1/(1+z)
        before = (four_volume(initial, min(end, a_transition))/total
                  if initial < a_transition else 0.0)
        after = (four_volume(max(initial, a_transition), end)/total
                 if a_transition < end else 0.0)
        assert abs(before+after-1) < 1e-8
        rows[label] = {"redshift": z, "before_weight": before, "after_weight": after,
                       "early_residual_over_observed": -float(jump/RHO_OBS)*after if before > 0 else None,
                       "late_residual_over_observed": float(jump/RHO_OBS)*before if after > 0 else None}
    return {"a_initial": initial, "a_final": end, "a_equator": tip,
            "volume_H0_minus4": total, "untrapped_fraction": untrapped,
            "apparent_horizon_crossings": crossings, "transitions": rows}


def run():
    histories = [history(lo, hi) for lo, hi in
                 [(0., 1e-14), (0., 1e-11), (0., .01), (0., 1.), (0., 2.), (0., 10.), (.001, 1.)]]
    # Conformal radiation-only benchmark a proportional to eta, T=1.
    exact = Fraction(1, 2048)+sum((-1)**k*comb(3,k)*(1-Fraction(1,2)**(5+k))/(5+k)
                                   for k in range(4))
    numerical = quad(lambda x:x**4*min(x,1-x)**3,0,1,points=[.5])[0]
    assert abs(numerical/float(exact)-1) < 1e-14
    ratios = [abs(v) for h in histories for row in h["transitions"].values()
              for key, v in row.items() if key.endswith("_over_observed") and v is not None]
    return {"shifts": shift_test(), "histories": histories, "phase_max_ratio": max(ratios),
            "phase_max_dex": log10(max(ratios)),
            "radiation_only_volume_integral": str(exact),
            "radiation_control_relative_error": abs(numerical/float(exact)-1)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
