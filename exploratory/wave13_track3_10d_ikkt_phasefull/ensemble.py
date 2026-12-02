"""Independent phase-quenched HMC proposals with exact complex reweighting."""

from __future__ import annotations

from time import perf_counter

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from ikkt import Model
from samples import interval_sign, phase_summary, weighted_summary


def tilt_to_positive_quartic(model):
    if model.signature == "E":
        return np.ones(model.dimension)
    a, b = model.quartic[1, 2], model.quartic[0, 1]
    tilt = np.full(model.dimension, a**(-0.25))
    tilt[0] = b**(-0.5) * a**0.25
    return tilt


def history(model, seed, warm, draws, steps, contour, measure, stride=1, floor=0.0):
    rng = np.random.default_rng(seed)
    y = rng.normal(size=(model.dimension, model.rank)) / np.sqrt(model.n)
    contour = contour[:, None]
    step = 0.07 / np.sqrt(model.n / 2)
    accepted = adapt_accepted = 0
    singular = 0
    weights, observations, amplitudes = [], [], []
    trajectory_length = (steps, steps+1)

    def positive_score(field):
        point = contour*field
        boson, grad = model.boson(point, with_gradient=True)
        matrix = model.fermion(point)
        if floor:
            adjoint = matrix.conj().T
            gram = adjoint @ matrix
            gram.flat[::len(gram)+1] += floor**2
            factor, lower = cho_factor(gram, overwrite_a=True, check_finite=False)
            inv = cho_solve((factor, lower), adjoint, check_finite=False)
            logabs = float(np.log(np.diag(factor).real).sum()/2)
        else:
            inv, logabs = model.inverse(matrix)
        fer = model.fermion_gradient(inv)
        return boson.real-logabs, (contour*(grad-fer)).real, logabs

    energy, gradient, sampling_log = positive_score(y)
    for index in range(warm + draws*stride):
        p0 = rng.normal(size=y.shape)
        proposal = y.copy()
        h = step * rng.uniform(0.8, 1.2)
        momentum = p0 - 0.5*h*gradient
        count = rng.integers(trajectory_length[0], trajectory_length[1]+1)
        success = 0
        try:
            for k in range(count):
                proposal += h*momentum
                if np.max(np.abs(proposal)) > 1e10:
                    raise np.linalg.LinAlgError("divergent proposal")
                e_new, g_new, proposal_log = positive_score(proposal)
                if not np.isfinite(e_new) or not np.all(np.isfinite(g_new)):
                    raise np.linalg.LinAlgError("nonfinite trajectory")
                momentum -= h*g_new*(0.5 if k == count-1 else 1)
            exponent = energy - e_new + np.sum(p0*p0-momentum*momentum)/2
            if np.log(rng.uniform()) < exponent:
                y, energy, gradient, sampling_log = proposal, e_new, g_new, proposal_log
                success = 1
        except np.linalg.LinAlgError:
            singular += 1

        if index < warm:
            adapt_accepted += success
            if (index+1) % 10 == 0:
                step *= np.exp(0.45*(adapt_accepted/10-0.78))
                adapt_accepted = 0
            continue
        accepted += success
        if (index-warm) % stride == 0:
            point = contour*y
            boson = sum(model.boson(point)[:3])
            fermion_phase, exact_log = model.weight(model.fermion(point))
            phase = fermion_phase*np.exp(-1j*boson.imag)
            weights.append((phase, fermion_phase))
            amplitudes.append(np.exp(min(exact_log-sampling_log, 0.0)) if floor else 1.0)
            observations.append(measure(model, point))
    return {
        "weights": np.asarray(weights), "observations": observations, "amplitudes": np.asarray(amplitudes),
        "acceptance": accepted/(draws*stride), "step": float(step),
        "singular_trajectories": singular, "seed": seed,
    }


def summarize(model, histories, projected):
    observations = {
        name: np.asarray([obs[name] for row in histories for obs in row["observations"]])
        for name in histories[0]["observations"][0]
    }
    weights = np.concatenate([row["weights"] for row in histories])
    phase, fermion_phase = weights.T
    amplitudes = np.concatenate([row["amplitudes"] for row in histories])
    blocks = 4*len(histories)
    projected_real = bool(projected)
    raw_full = weighted_summary(observations, phase*amplitudes, blocks)
    full_overlap = phase_summary(phase.real if projected_real else phase, blocks, amplitudes)
    if projected_real:
        # Reflection is antiunitary for the Euclidean fermion weight. The real
        # product uses both Re(w) Re(O) and -Im(w) Im(O).
        # Multiply observables by phase before taking real parts of the block
        # numerators. Direct ratio is required when the denominator fluctuates.
        from samples import ratio_summary
        den_b = (phase.real*amplitudes).reshape(blocks, -1).sum(axis=1)
        full = {
            name: ratio_summary(den_b, ((phase*value).real*amplitudes).reshape(blocks, -1).sum(axis=1))
            for name, value in observations.items()
        }
    else:
        full = raw_full
    return ({
        "draws": len(phase), "blocks": blocks,
        "chains": [{k: v for k, v in row.items() if k not in ("weights", "observations", "amplitudes")}
                   for row in histories],
        "fermion_phase": phase_summary(fermion_phase, blocks, amplitudes),
        "mean_importance_amplitude": float(amplitudes.mean()),
        "chain_weight_diagnostics": [{
            "mean_full_weight_real": float(np.mean(r["weights"][:, 0].real*r["amplitudes"])),
            "mean_full_weight_imag": float(np.mean(r["weights"][:, 0].imag*r["amplitudes"])),
            "fermion_negative_real_fraction": float(np.mean(r["weights"][:, 1].real < 0)),
            "fermion_real_sign_changes": int(np.count_nonzero(np.diff(np.signbit(r["weights"][:, 1].real)))),
        } for r in histories],
        "overlap": full_overlap,
        "phase_full": full,
        "unpaired_phase_full": raw_full if projected_real else None,
        "phase_quenched": weighted_summary(observations, amplitudes, blocks),
        "phase_full_denominator_resolved": (
            full_overlap["raw_weight_ess"] >= 16
            and (full_overlap["denominator_z"] is None or full_overlap["denominator_z"] >= 5)
        ),
    }, observations, phase)


def measure_hessian(model, x):
    obs = model.observables(x)
    inverse, _ = model.inverse(model.fermion(x))
    hessian = model.trace_mk2(inverse) / model.n**2
    obs["mk2_e"] = hessian[:model.split].sum()
    obs["mk2_i"] = hessian[model.split:].sum()
    obs["mk2_total"] = hessian.sum()
    obs["mk2_e3"] = hessian[1:4].sum()
    obs["mk2_i7"] = hessian.sum() - obs["mk2_e3"]
    return obs


def measure_controls(model, x):
    obs = model.observables(x)
    gram = x @ x.T / model.n
    eigenvalues = np.linalg.eigvalsh(gram.real)[::-1]
    for i, value in enumerate(eigenvalues):
        obs[f"lambda_{i}"] = value
    return obs


def ensemble_point(config):
    started = perf_counter()
    model = Model(**{k: v for k, v in config.items() if k != "mode"})
    mode = config["mode"]
    chains = []
    draws, warm, leapfrog_steps = (64, 56, 5) if model.n >= 6 else (128, 80, 8)
    if mode == "reference":
        draws, warm, leapfrog_steps = 640, 180, 8
    if mode == "polarised":
        warm = 160
    for seed in (2901, 8130, 7174, 3402):
        chains.append(history(
            model, seed+model.n*10+model.dimension, warm, draws, leapfrog_steps,
            tilt_to_positive_quartic(model) if mode == "reference" else np.ones(model.dimension),
            measure_hessian if mode == "hessian" else (measure_controls if mode == "polarised" else Model.observables),
            stride=1,
        ))
    summary, obs, weights = summarize(model, chains, projected=model.signature == "E")
    for channel in ("mk2_e", "mk2_i", "mk2_total"):
        if channel in obs:
            summary.setdefault("trace_sign", {})[channel] = (
                interval_sign(summary["phase_full"][channel])
                if summary["phase_full_denominator_resolved"] else "unresolved_denominator"
            )
    summary["extent_ratios"] = {
        "phase_full": None, "phase_quenched": None,
    }
    for label in ("phase_full", "phase_quenched"):
        moments = summary[label]
        if not moments["ti"] or not moments["te"]:
            continue
        v = moments["ti"]
        denominator = complex(v["re"], v["im"])
        u = moments["te"]
        if denominator != 0:
            from samples import complex_record
            summary["extent_ratios"][label] = complex_record(complex(u["re"], u["im"])/denominator)
    summary.update(config=config, elapsed_s=perf_counter()-started)
    if mode == "sdp":
        from phase_sdp import bound_from_ensemble
        summary["phase_sdp"] = bound_from_ensemble(model, obs, weights, summary["blocks"])
    return summary
