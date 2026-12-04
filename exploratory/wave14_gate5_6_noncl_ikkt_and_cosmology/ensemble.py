"""Independent phase-quenched HMC proposals with exact complex reweighting."""

from __future__ import annotations

import numpy as np
from scipy.linalg import cho_factor, cho_solve



def history(model, seed, warm, draws, steps, contour, measure, stride=1, floor=0.0):
    rng = np.random.default_rng(seed)
    y = rng.normal(size=(model.dimension, model.rank)) / np.sqrt(model.n)
    contour = contour[:, None]
    step = 0.07 / np.sqrt(model.n / 2)
    accepted = adapt_accepted = 0
    singular = 0
    weights, observations, amplitudes, forces = [], [], [], []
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
            physical = contour * model.score(point)
            forces.append([np.sqrt(np.mean(abs(physical)**2)), np.sqrt(np.mean(gradient**2))])
    return {
        "weights": np.asarray(weights), "observations": observations, "amplitudes": np.asarray(amplitudes),
        "acceptance": accepted/(draws*stride), "step": float(step),
        "singular_trajectories": singular, "seed": seed, "forces": np.array(forces),
    }
