"""Audit X17E: independent spot check of 17E's area-line example (2,2 channel only).

R(z) = prod_{n=-4}^{4} -i (z - n Delta) / (d - i (z - n Delta)), Delta = kappa (surface
gravity, M = 1), d = Delta / 60, z = k_22. The peak loop gain |L| = |B| |R| over the
superradiant band -2 Omega_H < k < 0 uses this audit's own radial solver for B.
Numerical: a 240-point grid refined by golden-section search around the best point.
"""

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from teukolsky import Hole, barrier_B
from winding_audit import EVENTS

HERE = Path(__file__).resolve().parent
T17E_PEAK = {"GW150914": 0.999394, "GW190519_153544": 1.003154}


def area_R(k, kappa):
    d = kappa / 60
    out = 1.0 + 0j
    for n in range(-4, 5):
        x = k - n * kappa
        out *= -1j * x / (d - 1j * x)
    return out


def evaluate():
    out = {}
    for event, spin in EVENTS.items():
        hole = Hole(spin)
        kappa = (hole.rp - hole.rm) / (2 * (hole.rp ** 2 + spin ** 2))
        gain = lambda k: abs(barrier_B(hole, k)) * abs(area_R(k, kappa))
        lo = -2 * hole.omega_h
        ks = np.linspace(lo + 1e-4, -1e-4, 240)
        vals = [gain(k) for k in ks]
        i = int(np.argmax(vals))
        res = minimize_scalar(lambda k: -gain(k), bounds=(ks[max(i - 1, 0)], ks[min(i + 1, len(ks) - 1)]),
                              method="bounded", options={"xatol": 1e-9})
        peak = max(-res.fun, vals[i])
        out[event] = {"kappa": kappa, "grid_points": len(ks), "peak_abs_L": peak,
                      "peak_k": float(res.x), "t17e_peak": T17E_PEAK[event],
                      "abs_diff_vs_t17e": abs(peak - T17E_PEAK[event]),
                      "exceeds_unity": bool(peak > 1)}
    return out


if __name__ == "__main__":
    res = evaluate()
    (HERE / "area_check_results.json").write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))
