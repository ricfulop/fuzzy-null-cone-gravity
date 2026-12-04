"""Audit X17E: regenerate the independent winding replication (numerical)."""

import json
import math
from pathlib import Path

import numpy as np

from teukolsky import Hole, barrier_B, flux_audit
from winding_audit import (EVENTS, BarrierInterpolant, BoxBarrier, refine_pole,
                           small_gap_prediction, winding_counts)

HERE = Path(__file__).resolve().parent
THRESHOLDS = (0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 3e-4, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10)
EPSILONS = (1e-10, 1e-20, 1e-40, 1e-80)
RESOLUTION_LIMIT = 1e-11  # below this |B|-1 ~ 0.35 h falls under the ~1e-13 accuracy of B


def t17e_counts():
    doc = json.loads((HERE / "input" / "t17e_winding_results.json").read_text())
    table = {}
    for event, data in doc["events"].items():
        for off in data["by_offset"]:
            for row in off["counts"]:
                table[(event, off["epsilon"], row["threshold_M"])] = (row["numerical_winding"], row["max_sampled_arc_gain"])
    return table


def evaluate():
    reference = t17e_counts()
    bank = json.loads((HERE / "input" / "echo_template_7ae8031.json").read_text())
    rng = np.random.default_rng(20261203)
    out = {"thresholds_M": list(THRESHOLDS), "epsilons": list(EPSILONS), "events": {}}
    for event, spin in EVENTS.items():
        hole = Hole(spin)
        wide = BarrierInterpolant(hole, 0.365, 240)
        narrow = BarrierInterpolant(hole, 0.01, 24)
        real_err = max(abs(barrier_B(hole, k) - wide(k)) for k in rng.uniform(-0.36, 0.36, 8))
        narrow_err = max(abs(barrier_B(hole, k) - narrow(k))
                         for k in [1e-6 + 5e-7j, -1.8e-6, 1.8e-6 + 9e-7j, 0.004 + 0.003j, -0.007, 3e-5 + 1e-5j])
        taus = {}
        for eps in EPSILONS:
            tau = -2 * hole.rstar_wall(eps)
            tau_bank = -2 * next(r["rstar_wall_M"] for r in bank["parameter_sets"]
                                 if r["remnant"] == event and r["epsilon"] == eps)
            taus[eps] = {"tau_M": tau, "abs_diff_vs_bank": abs(tau - tau_bank)}
        rows = []
        box_errors = []
        for h in THRESHOLDS:
            if h >= 0.01:
                box = BoxBarrier(hole, wide, h)
                # validate edge interpolants against direct solves at random interior edge points
                for _ in range(2):
                    x = rng.uniform(-box.e, box.e)
                    k = complex(x, box.height)
                    box_errors.append(abs(barrier_B(hole, k) - box(np.array([k]))[0]))
                Bfun = box
            else:
                Bfun = narrow
            for eps in EPSILONS:
                tau = taus[eps]["tau_M"]
                res = winding_counts(Bfun, h, tau)
                ref_count, ref_arc = reference[(event, eps, h)]
                rows.append({
                    "threshold_M": h, "epsilon": eps,
                    "ray_crossing_count": res["ray_crossing_count"],
                    "contour_winding": res["contour_winding"],
                    "contour_winding_integer": res["contour_winding_integer"],
                    "contour_unresolved_steps": res["contour_unresolved_steps"],
                    "max_arc_gain": res["max_arc_gain"],
                    "t17e_count": ref_count, "t17e_max_arc_gain": ref_arc,
                    "agrees_with_t17e": bool(res["ray_crossing_count"] == res["contour_winding_integer"] == ref_count),
                    "resolved": bool(h > RESOLUTION_LIMIT),
                })
        # port flip B -> -B at small gaps (direct numerics, resolved range)
        flips = []
        for h in (1e-4, 1e-6):
            for eps in (1e-10, 1e-80):
                res = winding_counts(narrow, h, taus[eps]["tau_M"], port_sign=-1.0)
                flips.append({"threshold_M": h, "epsilon": eps, "count_with_minus_B": res["ray_crossing_count"],
                              "contour_with_minus_B": res["contour_winding_integer"]})
        # corotation phase and small-gap root coefficient
        B0 = complex(narrow(0.0))
        dk = 1e-5
        logderiv = complex((narrow(dk) - narrow(-dk)) / (2 * dk) / B0)
        phi, u0, A, coef = small_gap_prediction(B0, logderiv)
        small_roots = []
        for h in (1e-3, 3e-4, 1e-4):
            guess = complex(h * u0, h * h * coef)
            k, resid = refine_pole(narrow, h, taus[1e-10]["tau_M"], guess)
            small_roots.append({"threshold_M": h, "root_k": [k.real, k.imag], "imag_over_h2": k.imag / h ** 2,
                                "real_over_h": k.real / h, "residual": resid})
        # representative poles at h = 0.05, epsilon = 1e-80, refined with direct solves
        direct = lambda k: np.asarray([barrier_B(hole, kk) for kk in np.atleast_1d(k)]) if np.ndim(k) else barrier_B(hole, k)
        guesses = {"GW150914": 0.35910694 - 2 * hole.omega_h + 1.26133e-6j,
                   "GW190519_153544": 0.44581838 - 2 * hole.omega_h + 5.12571e-6j}
        pk, presid = refine_pole(direct, 0.05, taus[1e-80]["tau_M"], guesses[event])
        flux = [flux_audit(hole, 2 * hole.omega_h + k) for k in (0.015, 0.1, 0.3)]
        out["events"][event] = {
            "spin": spin, "taus": {str(e): v for e, v in taus.items()},
            "interpolant_checks": {"real_axis_max_err": real_err, "narrow_max_err": narrow_err,
                                   "edge_max_err": max(box_errors), "wide_cheb_tail": wide.tail,
                                   "narrow_cheb_tail": narrow.tail},
            "flux_checks": flux,
            "B0": [B0.real, B0.imag], "abs_B0_minus_1": abs(B0) - 1, "corotation_phase_rad": phi,
            "re_logderiv_B_at_0": logderiv.real, "u0": u0, "angle_rate_A": A,
            "predicted_imag_over_h2": coef, "small_gap_roots": small_roots,
            "pole_h0p05_eps1e-80": {"M_omega": [2 * hole.omega_h + pk.real, pk.imag], "residual": presid},
            "port_flip": flips, "rows": rows,
        }
    return out


if __name__ == "__main__":
    result = evaluate()
    (HERE / "winding_audit_results.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
