"""Audit X17E: spin and channel robustness of the local small-gap count.

The local count for a gap wall in the adopted Teukolsky flux port is 1 when
phi = arg B(0) = arg(-i D_m) > 0 and 0 when phi < 0 (17E small-gap theorem,
re-derived in report section 3). Since Im D_m > 0, sign(phi) = -sign(Re D_m).

Certified items use the Temple enclosure of angular.py (mpmath interval
arithmetic). The dense scan and the posterior fractions are numerical.
"""

from fractions import Fraction
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

from angular import angular_spectral, certified_re_d_sign, corotation_phase, critical_spin
from teukolsky import Hole
from winding_audit import BarrierInterpolant

HERE = Path(__file__).resolve().parent
CHANNELS = [(2, 2), (2, 1), (3, 3), (3, 2), (3, 1), (4, 4), (4, 3)]
# GWTC-1 Table III (GW150914) and GWTC-2 Table VI (GW190519_153544): median and 90% interval
POSTERIORS = {"GW150914": (0.69, 0.65, 0.74), "GW190519_153544": (0.79, 0.66, 0.86)}


def split_normal_cdf(x, median, lo, hi):
    z90 = 1.6448536269514722
    sigma = (median - lo) / z90 if x < median else (hi - median) / z90
    return 0.5 * (1 + math.erf((x - median) / (sigma * math.sqrt(2))))


def interval_str(iv):
    return [mp.nstr(iv.a, 20), mp.nstr(iv.b, 20)]


def evaluate():
    mp.mp.dps = 30
    a_c = critical_spin()
    certified = {}
    for a in ("0.65", "0.66", "0.69", "0.74", "0.748", "0.7495", "0.79", "0.86"):
        re_d, lam, _ = certified_re_d_sign(Fraction(a))
        certified[a] = {"re_D_interval": interval_str(re_d), "lambda_interval": interval_str(lam),
                        "sign": 1 if re_d.a > 0 else (-1 if re_d.b < 0 else 0)}
    grid = [round(0.60 + 0.0025 * i, 4) for i in range(121)]
    scan = {}
    for ell, m in CHANNELS:
        phis = [float(corotation_phase(mp.mpf(a), ell, m)["phi"]) for a in grid]
        scan[f"{ell},{m}"] = phis
    # radial cross-check of arg B(0) on both sides of a_c (independent of D)
    radial = {}
    for a, ell, m in ((0.74, 2, 2), (0.745, 2, 2), (0.7525, 2, 2), (0.76, 2, 2), (0.69, 3, 3), (0.79, 3, 3)):
        narrow = BarrierInterpolant(Hole(a), 0.01, 20, ell=ell, m=m)
        B0 = complex(narrow(0.0))
        radial[f"a={a},l={ell},m={m}"] = {
            "arg_B0_radial": math.atan2(B0.imag, B0.real),
            "arg_minus_iD": float(corotation_phase(mp.mpf(a), ell, m)["phi"]),
            "abs_B0_minus_1": abs(B0) - 1}
    # Leaver continued fraction vs spectral matrix for every channel (numerical)
    leaver_vs_spectral = {}
    for ell, m in CHANNELS:
        worst = 0.0
        for a in (0.6, 0.75, 0.9):
            row = corotation_phase(mp.mpf(a), ell, m)
            worst = max(worst, float(abs(row["A"] - angular_spectral(row["c"], ell, m))))
        leaver_vs_spectral[f"{ell},{m}"] = worst
    posterior = {}
    for event, (med, lo, hi) in POSTERIORS.items():
        frac_below = split_normal_cdf(float(a_c), med, lo, hi)
        posterior[event] = {
            "median": med, "interval_90": [lo, hi],
            "a_c_inside_interval": bool(lo < float(a_c) < hi),
            "surrogate_prob_spin_below_a_c": frac_below,
            "surrogate_prob_count_differs_from_median": frac_below if med > float(a_c) else 1 - frac_below,
        }
    other_channels_negative = {
        key: bool(all(p < 0 for p, a in zip(vals, grid) if 0.60 <= a <= 0.90))
        for key, vals in scan.items() if key != "2,2"
    }
    return {
        "critical_spin_22_numerical": float(a_c),
        "critical_spin_22_certified_bracket": ["0.748", "0.7495"],
        "certified_re_D": certified,
        "spin_grid": grid, "phi_scan": scan,
        "other_channels_phi_negative_on_0p60_0p90": other_channels_negative,
        "radial_crosscheck": radial, "leaver_vs_spectral_max_abs_diff": leaver_vs_spectral,
        "posterior_surrogate": posterior,
    }


if __name__ == "__main__":
    out = evaluate()
    (HERE / "spin_scan_results.json").write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
