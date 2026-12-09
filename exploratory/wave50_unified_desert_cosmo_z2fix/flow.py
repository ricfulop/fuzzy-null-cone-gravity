"""Threshold shooting with explicitly mixed-order reference equations."""
import math

from model import HBAR, HIGGS_JUMP, LHS, P, rge

# The inherited solver has explicit boundaries per particle. Override its
# benchmark defaults before constructing a flow. Every worker imports afresh.
reference_apply = rge.apply_event
reference_events = rge.events_for
rge.N1_BENCH = {
    "M_Phi": (P["M_Phi1"], P["M_Phi2"]),
    "y_nu": tuple(P["y_nu_Phi"]),
    "y_u": tuple(P["y_u_Phi"]),
}


def matching_events(arch, mvl, mode, **kwargs):
    events = reference_events(arch, mvl, mode, **kwargs)
    for i, (_, name, values) in enumerate(events):
        if name == "S":
            values.update(M_S=P["M_S"], lambda_S=P["lambda_S"])
            events[i] = (math.log(P["M_S"]), name, values)
        if name == "PQ":
            values["lambda"] = P["lambda_PQ"]
            events[i] = (math.log(math.sqrt(2 * P["lambda_PQ"]) * kwargs["fa"]), name, values)
    return sorted(events)


def matching_event(kind, values, phase, state, time):
    if kind == "S":
        state[8] += HIGGS_JUMP
        state[9] = LHS
        state[10] = P["lambda_S"]
        phase.S = True
        phase.refresh()
    else:
        reference_apply(kind, values, phase, state, time)


rge.events_for = matching_events
rge.apply_event = matching_event


def solve(offsets=(0, 0, 0), y=None, fa=None):
    y = P["y_mix"] if y is None else y
    fa = P["f_a"] if fa is None else fa
    point = rge.Point("N1", *offsets, mode="full", decay_y=y, fa=fa)
    solution = point.solve(rge.MVL_SEED["N1"])
    if not solution["found"]:
        return dict(offsets=list(offsets), M_U=None, min_lambda_H=None, max_alpha=None,
                    max_abs_lambda=None, reason="unification root not resolved"), None
    upper = solution["_flow"]
    mass = solution["M_VL_GeV"]
    lower = rge.Flow(point.x0, point.t0, math.log(mass), rge.events_for("N1", None, "full"), "full")
    diagnostics = [lower.diag, upper.diag]
    upper.segments[:0] = lower.segments
    return {
        "offsets": list(offsets), "M_U": solution["M_U_GeV"], "M_2QD": mass,
        "alpha_U": solution["alpha_U"], "inverse_alpha_residual": solution["max_inv_alpha_residual"],
        "proton_proxy_floor_GeV": solution["superk_floor_GeV"],
        "min_lambda_H": min(d.lH_min for d in diagnostics),
        "min_lambda_S": min(d.lS_min for d in diagnostics),
        "max_alpha": max(d.max_alpha for d in diagnostics),
        "max_abs_lambda": max(d.max_quart for d in diagnostics),
        "max_yukawa_squared": max(d.max_yuk2 for d in diagnostics),
        "flow_end_GeV": math.exp(upper.t_end),
        "tau_Q_s": 32 * math.pi * HBAR / (y ** 2 * mass),
        "tau_D_s": 16 * math.pi * HBAR / (y ** 2 * mass),
    }, upper


def active_state(flow, mass):
    """Take the above-threshold boundary when the endpoint has two states."""
    t = math.log(mass)
    for segment, phase in reversed(flow.segments):
        if segment.t[0] - 1e-12 <= t <= segment.t[-1] + 1e-12:
            return dict(zip(rge.NAMES, map(float, segment.sol(t)), strict=True))
    raise ValueError("scale outside running interval")


def box_point(offsets):
    return solve(offsets)[0]
