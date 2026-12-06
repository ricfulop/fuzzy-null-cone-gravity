"""Replay of 24P's documented HMC protocol on the independent X24P kernel (Probes A and B).

24P archived per-sweep phases, observables and diagnostics, the start and end positions of
each chunk and the PCG64 state at each chunk start, but no per-trajectory momenta.  To
re-integrate 24P's own trajectories we re-run its documented update rule from an archived
chunk start, consuming the random stream in the documented order:

    p ~ N(0, 1)^(10 x d); step = h * U(0.9, 1.1); L = integer in [7, 15];
    leapfrog (half kick, L drifts with full kicks, final half kick) on S_B - log|Pf|;
    accept if log U < -dH; then, on sweep index i with i % 8 == 0, an exact radial Gibbs
    refresh x -> x * (g / S_B)^(1/4) with g ~ Gamma(108, 1);
    warm-up only: every 50 sweeps up to sweep 500, h <- clip(h exp(0.5 (acc/50 - 0.78)),
    0.012, 0.13).

This file is new audit code.  The evaluator is kernel.Kernel (X24I/23H lineage); no 24P
code is imported or copied.  Tracking is verified sweep by sweep against the archive, and
the first sweep at which the replay leaves tolerance is recorded.
"""
from __future__ import annotations

import math

import numpy as np

STEPS = (7, 15)
JITTER = (0.9, 1.1)
REFRESH_EVERY = 8
GAMMA_SHAPE = 108.0
ADAPT = {"batch": 50, "target": 0.78, "max_index": 500, "clip": (0.012, 0.13), "h0": 0.047}


def leapfrog(kernel, x, p, ev, step, L, nodes=True):
    """24P leapfrog form; returns end state and per-node (phase, logpf, min_pivot)."""
    p = p - 0.5 * step * ev["g"]
    trail = []
    for j in range(L):
        x = x + step * p
        ev = kernel.evaluate(x)
        if nodes:
            ph, _ = kernel.phase_pr(ev["M"])
            trail.append((ph, ev["logpf"], ev["min_pivot"], x))
        p = p - (0.5 if j == L - 1 else 1.0) * step * ev["g"]
    return x, p, ev, trail


def node_stats(phase0, trail):
    pts = np.array([phase0] + [t[0] for t in trail])
    inc = np.angle(pts[1:] * pts[:-1].conj())
    winding = float(np.rint((inc.sum() - np.angle(pts[-1] / phase0)) / (2 * np.pi)))
    return float(np.max(np.abs(inc))), winding, inc


def replay_chunk(kernel, x0, rng_state, h, first_index, n_sweeps, warmup, archive=None,
                 tol=None, keep_states=True, clock=None):
    """Replay n_sweeps of one 24P chunk.  Returns per-sweep records and tracking report."""
    rng = np.random.default_rng()
    rng.bit_generator.state = rng_state
    x = np.array(x0, float, copy=True)
    ev = kernel.evaluate(x)
    phase, _ = kernel.phase_pr(ev["M"])
    acc_batch = 0
    rows, states = [], []
    lost_at = None
    for k in range(n_sweeps):
        index = first_index + k + 1
        p = rng.standard_normal(x.shape)
        step = h * rng.uniform(*JITTER)
        L = int(rng.integers(STEPS[0], STEPS[1] + 1))
        if keep_states:
            states.append({"sweep": k, "index": index, "x0": x.copy(), "p0": p.copy(),
                           "step": step, "L": L, "phase0": phase, "h": h})
        xt, q, evt, trail = leapfrog(kernel, x, p, ev, step, L)
        dH = (evt["S"] - ev["S"]) + 0.5 * (float(np.sum(q * q)) - float(np.sum(p * p)))
        u = rng.random()
        accepted = bool(math.log(u) < -dH)
        max_inc, winding, _ = node_stats(phase, trail)
        min_logpf = min(t[1] for t in trail)
        min_piv = min(t[2] for t in trail)
        if accepted:
            x, ev, phase = xt, evt, trail[-1][0]
        obs = kernel.observables(x, ev["sb"])
        logpf_rec = float(ev["logpf"])
        refresh = index % REFRESH_EVERY == 0
        if refresh:
            scale = (rng.gamma(GAMMA_SHAPE) / ev["sb"]) ** 0.25
            x = x * scale
            ev = kernel.evaluate(x)
        if warmup:
            acc_batch += int(accepted)
            if index <= ADAPT["max_index"] and index % ADAPT["batch"] == 0:
                h = float(np.clip(h * math.exp(0.5 * (acc_batch / ADAPT["batch"] - ADAPT["target"])),
                                  *ADAPT["clip"]))
                acc_batch = 0
        row = {"sweep": k, "index": index, "accepted": accepted, "dH": float(dH), "L": L,
               "step": float(step), "max_inc": max_inc, "winding": winding,
               "phase": [phase.real, phase.imag], "obs": obs.tolist(), "refresh": refresh,
               "logpf": logpf_rec,
               "min_logpf_nodes": float(min_logpf), "min_pivot_nodes": float(min_piv)}
        if keep_states:
            states[-1].update(accepted=accepted, max_inc=max_inc, dH=float(dH))
        if archive is not None and lost_at is None:
            match = compare_row(row, archive, k, tol)
            row["match"] = match
            if not match["ok"]:
                lost_at = k
        rows.append(row)
        if clock is not None and not clock():
            break
    return {"rows": rows, "states": states, "lost_at": lost_at, "final_x": x, "h": h}


def compare_row(row, archive, k, tol):
    """Compare one replayed sweep with the archived 24P record of the same sweep."""
    phase_a = archive["phase"][k]
    obs_a = archive["observables"][k]
    diag_a = archive["diagnostics"][k]
    dphase = abs(complex(*row["phase"]) - phase_a)
    obs = np.array(row["obs"])
    dobs = float(np.max(np.abs(obs - obs_a) / np.maximum(1.0, np.abs(obs_a))))
    same_discrete = (int(diag_a[0]) == row["L"] and bool(diag_a[2]) == row["accepted"]
                     and bool(diag_a[7]) == row["refresh"])
    dstep = abs(diag_a[1] - row["step"])
    ddh = abs(diag_a[6] - row["dH"])
    dinc = abs(diag_a[4] - (row["max_inc"] if row["accepted"] else 0.0))
    ok = (same_discrete and dphase <= tol["phase"] and dobs <= tol["obs"]
          and dstep <= tol["step"] and ddh <= tol["dH"] and dinc <= tol["node"])
    return {"ok": bool(ok), "dphase": float(dphase), "dobs": dobs, "dstep": float(dstep),
            "ddH": float(ddh), "dnode": float(dinc), "discrete": bool(same_discrete)}


def hamiltonian(ev, p):
    return ev["S"] + 0.5 * float(np.sum(p * p))


def refine(kernel, x0, p0, step, L, levels=(1, 2, 4)):
    """Forward/backward re-integration of one trajectory at step/s with s*L steps."""
    ev0 = kernel.evaluate(x0)
    ph0, _ = kernel.phase_pr(ev0["M"])
    H0 = hamiltonian(ev0, p0)
    out = []
    for s in levels:
        x1, p1, ev1, trail = leapfrog(kernel, x0, p0, ev0, step / s, L * s)
        H1 = hamiltonian(ev1, p1)
        xb, pb, evb, _ = leapfrog(kernel, x1, -p1, ev1, step / s, L * s, nodes=False)
        Hb = hamiltonian(evb, pb)
        max_inc, winding, inc = node_stats(ph0, trail)
        logpfs = np.array([t[1] for t in trail])
        # angular part of log|Pf|: |Pf| is homogeneous of degree 8d = 192 in x, so remove
        # 4d log(r^2) to separate the radial breathing of a trajectory from a near-zero passage
        deg = 4 * kernel.d
        ang = logpfs - deg * np.log([np.sum(t[3] ** 2) / kernel.N for t in trail])
        ang0 = ev0["logpf"] - deg * math.log(np.sum(x0 ** 2) / kernel.N)
        jmax = int(np.argmax(np.abs(inc)))
        nodes_x = [t[3] for t in trail]
        out.append({
            "level": s, "step": step / s, "L": L * s, "dH": float(H1 - H0),
            "rev_dx": float(np.linalg.norm(xb - x0) / max(1.0, np.linalg.norm(x0))),
            "rev_dp": float(np.linalg.norm(-pb - p0) / max(1.0, np.linalg.norm(p0))),
            "rev_dH": float(abs(Hb - H0)),
            "max_inc": max_inc, "winding": winding,
            "end_phase": [trail[-1][0].real, trail[-1][0].imag],
            "x_end": x1, "min_logpf": float(logpfs.min()),
            "dip": float(logpfs.min() - 0.5 * (ev0["logpf"] + ev1["logpf"])),
            "argmin_node": int(np.argmin(logpfs)),
            "dip_angular": float(ang.min() - 0.5 * (ang0 + ang[-1])),
            "argmin_angular_node": int(np.argmin(ang)), "argmax_increment_node": jmax,
            "x_dip": nodes_x[int(np.argmin(ang))], "x_jump": nodes_x[jmax],
            "min_pivot": float(min(t[2] for t in trail)),
        })
    return {"H0": H0, "phase0": [ph0.real, ph0.imag], "logpf0": ev0["logpf"], "levels": out}


def smallest_singular(kernel, x):
    M = kernel.evaluate(x)["M"]
    s = np.linalg.svd(M, compute_uv=False)
    return float(s[-1]), float(s[0])
