"""Continuously bracket the projected Yukawa endpoint at fixed solved mass."""
import math

import numpy as np
from scipy.optimize import brentq

from flow import active_state
from model import HBAR, P, rge


def run(row, central_flow):
    mass = row["M_2QD"]
    offset = (2, 0, 0)
    top, state = rge.initial_state(*offset)
    start, end = math.log(top), math.log(rge.MP)

    def margin(y, samples=96):
        events = rge.events_for("N1", mass, "full", decay_y=y, fa=P["f_a"])
        flow = rge.Flow(state, start, end, events, "full", samples=samples)
        return flow.diag.lH_min

    endpoint = brentq(margin, 0.12, 0.35, xtol=1e-10)
    width = 1e-6
    lo, hi = endpoint - width, endpoint + width
    check = margin(lo, samples=500), margin(hi, samples=500)
    spectrum = active_state(central_flow, mass)
    # EWSB mass rotations in a third-generation-aligned single-vector ansatz.
    vev = 246.22 / math.sqrt(2)
    heavy = [mass, mass]
    a, b = np.diag([rge.TOP, *heavy]), np.diag([4.18, *heavy])
    a[1:, 0] = P["y_mix"] * vev
    b[0, 1:] = P["y_mix"] * vev
    _, _, q_right = np.linalg.svd(a)
    d_left, _, _ = np.linalg.svd(b)
    return {
        "y_lo": lo, "y_hi": hi, "margin_lo": check[0], "margin_hi": check[1],
        "y_max_mixed_order": endpoint, "offsets": list(offset), "fixed_mass_GeV": mass,
        "tau_max_s": max(row["tau_Q_s"], row["tau_D_s"]),
        "BBN_y_floor": math.sqrt(32 * math.pi * HBAR / (mass * 0.1)),
        "Q_light_right_hypercharge_overlap": float(np.sum(q_right[-1, 1:] ** 2)),
        "D_light_left_hypercharge_overlap": float(np.sum(d_left[1:, -1] ** 2)),
        "rotated_2QD_threshold_state": spectrum,
        "fcnc_ratio": None,
        "scope": "continuous projected-running bracket at fixed M_2QD; no flavor-complete FCNC calculation",
    }


def generated_portal(flow, pole_mass):
    x = active_state(flow, pole_mass)
    # The shared right-handed D1 receives masses from P*D1L and H*qL.
    # In the degenerate two-copy benchmark the aligned Yukawa norm squared
    # is apportioned equally to its two D directions at matching.
    return {
        "evaluated_scale_GeV": pole_mass,
        "PQ_yukawa": x["ypq"],
        "leading_beta_lambda_HPQ_from_declared_matching_y_mix": -12 * x["ypq"] ** 2 * P["y_mix"] ** 2 / (16 * math.pi ** 2),
        "scope": "nonzero one-loop shared-D1 monomial using the declared aligned decay coefficient",
    }
