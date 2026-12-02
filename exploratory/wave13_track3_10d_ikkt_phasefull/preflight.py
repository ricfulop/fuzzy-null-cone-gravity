"""Independent quadrature, quasi-Monte Carlo, and cooled complex Langevin."""

from __future__ import annotations

from functools import lru_cache
from math import sqrt

import numpy as np
from scipy.special import ndtri, roots_legendre
from scipy.stats import qmc

from ikkt import Model, comm, determinant_phase_log
from samples import complex_record, phase_summary, ratio_summary

OBSERVABLES = ("t2", "sym", "x0sq")


def su2_reference(mass2, order):
    """Integrate the three Gram eigenvalues of the isotropic D=10, N=2 model."""
    base, weights = roots_legendre(order)
    grid = (base + 1) / 2
    weights = weights / 2
    top, second, third = np.meshgrid(14 * grid, grid, grid, indexing="ij")
    a, b, c = top, top * second, top * second * third
    dw = np.einsum("i,j,k->ijk", 14 * weights, weights, weights) * top**2 * second
    quartic = 2 * (a * b + b * c + a * c)
    radius2 = a + b + c
    # Wishart Jacobian (D-4)/2 = 3 and Pfaffian (det Gram)^4.
    density = dw * (a * b * c)**7 * (a-b) * (a-c) * (b-c)
    density *= np.exp(-quartic - mass2 * radius2)
    extent = np.sum(density * radius2) / density.sum() / 20
    return {
        "t2": float(extent),
        "sym": float(np.sum(density * quartic) / density.sum() / 4),
        "x0sq": float(extent),
    }


@lru_cache
def legendre(order):
    return roots_legendre(order)


def radial_weights(power, quartic, quadratic, order):
    """Gaussian-scaled Legendre rule for u = r^2 on each sample ray."""
    a, b = quartic.real, quadratic.real
    mode = 2 * power / (b + np.sqrt(b*b + 8*a*power))
    width = 1 / np.sqrt(2*a + power / mode**2)
    left, right = np.maximum(mode-11*width, 0), mode + 15*width
    node, weight = legendre(order)
    u = (right-left)[:, None] / 2 * (1 + node) + left[:, None]
    shift = power * np.log(mode) - a * mode**2 - b * mode
    measure = ((right-left) / 2)[:, None] * weight * np.exp(
        power * np.log(u) - quartic[:, None]*u**2 - quadratic[:, None]*u - shift[:, None]
    )
    return shift, np.stack([np.sum(measure * u**k, axis=1) for k in (0, 1, 2)], axis=1)


def reference(model, seed, power):
    """Independent scrambled directional integration with exact radial degree.

    The Lorentzian reference is additionally evaluated on a convergent rotated
    contour. The integrand is polynomial times an entire exponential.
    """
    n = model.n
    batches = 8
    seed_sequence = np.random.SeedSequence(seed).spawn(batches)
    if model.signature == "L":
        a, b = model.quartic[1, 2], model.quartic[0, 1]
        tilt = np.full(10, a**(-0.25))
        tilt[0] = b**(-0.5) * a**0.25
    else:
        tilt = np.ones(10)
    vectors = []
    for block in seed_sequence:
        uniform = qmc.Sobol(d=10*model.rank, scramble=True, seed=int(block.generate_state(1)[0]))
        vectors.append(ndtri(uniform.random_base2(power)))
    x = np.concatenate(vectors).reshape(-1, 10, model.rank)
    x /= np.sqrt(np.sum(x*x, axis=(1, 2), keepdims=True))
    x = x * tilt[None, :, None]
    q2, q4, ferlog, ferphase = ([] for _ in range(4))
    rank8 = n == 3 and model.signature == "E"
    for sample in x:
        quartic, quadratic, _, _ = model.boson(sample)
        if n == 2:
            # Homogeneity and SO(10,C) reduce the Pfaffian to det(Gram)^4.
            gram = sample.T @ sample
            if model.signature == "L":
                gram -= 2 * np.outer(sample[0], sample[0])
            phase, logabs = determinant_phase_log(gram)
            phase, logabs = phase**4, 4*logabs
        else:
            point = sample
            if rank8:
                q, _ = np.linalg.qr(sample, mode="complete")
                point = np.vstack((np.zeros((1, model.rank)), (q.T @ sample)[:9]))
            phase, logabs = model.weight(model.fermion(point))
        q4.append(quartic)
        q2.append(quadratic)
        ferlog.append(logabs)
        ferphase.append(phase)
    q4, q2 = np.asarray(q4), np.asarray(q2)
    scale, radial = radial_weights((x.shape[1]*x.shape[2] + model.degree)/2-1, q4, q2, 72)
    scale_check, radial_check = radial_weights(
        (x.shape[1]*x.shape[2] + model.degree)/2-1, q4, q2, 52
    )
    overall = scale + np.asarray(ferlog)
    positive = np.exp(overall - np.max(overall))
    weighted = positive * np.asarray(ferphase)
    den = weighted * radial[:, 0]
    extent = np.sum(x*x, axis=(1, 2)) / (10*n)
    x0 = np.sum(x[:, 0]**2, axis=1) / n
    values = {
        "t2": weighted * radial[:, 1] * extent,
        "sym": weighted * radial[:, 2] * q4 / n**2,
        "x0sq": weighted * radial[:, 1] * x0,
    }
    den_blocks = den.reshape(batches, -1).sum(axis=1)
    summary = {
        k: ratio_summary(den_blocks, v.reshape(batches, -1).sum(axis=1)) for k, v in values.items()
    }
    radial_error = float(
        np.max(np.abs(radial - radial_check)) / np.max(np.abs(radial))
    )
    if not np.array_equal(scale, scale_check):
        raise RuntimeError("Inconsistent radial scaling across quadratures")
    # This effective sample size is an importance-overlap diagnostic.
    reference_phase = den / np.where(np.abs(den) > 0, np.abs(den), 1)
    return {
        "moments": summary, "blocks": batches, "points": len(x),
        "reference_overlap": phase_summary(reference_phase, batches, np.abs(den)),
        "positive_orientation_fraction": float(np.mean(np.real(ferphase) > 0)),
        "negative_orientation_fraction_E": (
            float(np.mean(np.real(ferphase) < 0)) if model.signature == "E" else None
        ),
        "radial_rule_delta": radial_error,
        "contour": [complex_record(v) for v in tilt],
    }


def hermiticity(matrices):
    return float(np.sum(np.abs(matrices - matrices.conj().transpose(0, 2, 1))**2))


def cool(model, x):
    matrices = model.fields(x)
    initial = hermiticity(matrices)
    if initial < 1e-22:
        return x, initial, initial
    generator = np.sum(comm(matrices, matrices.conj().transpose(0, 2, 1)), axis=0)
    eigenvalues, basis = np.linalg.eigh(generator)
    diagonal_coordinates = basis.conj().T @ matrices @ basis
    exponent = eigenvalues[:, None] - eigenvalues[None, :]
    alpha = 0.04 / max(1.0, np.max(np.abs(eigenvalues)))
    for _ in range(6):
        new_matrices = basis @ (np.exp(-alpha*exponent)*diagonal_coordinates) @ basis.conj().T
        final = hermiticity(new_matrices)
        if final < initial:
            return model.coordinates(new_matrices), initial, final
        alpha /= 2
    return x, initial, initial


def drift_tail(magnitudes, weights):
    """Profile both a Pareto density and an exponential excess law."""
    u, w = np.asarray(magnitudes), np.asarray(weights)
    sort = np.argsort(u)
    u, w = u[sort], w[sort]
    cdf = np.cumsum(w) / w.sum()
    mean = np.average(u, weights=w)
    variance = np.average((u-mean)**2, weights=w)
    skew = np.average((u-mean)**3, weights=w) / variance**1.5
    thresholds = []
    for quantile in (0.90, 0.95, 0.975):
        start = np.searchsorted(cdf, quantile)
        tail, positive = u[start:], w[start:]
        threshold = tail[0]
        if len(tail) < 16 or threshold <= 0 or tail[-1] == threshold:
            continue
        p = 1 + 1 / np.average(np.log(tail/threshold), weights=positive)
        rate = 1 / np.average(tail-threshold, weights=positive)
        log_pareto = np.log((p-1)/threshold) - p*np.log(tail/threshold)
        log_exp = np.log(rate) - rate*(tail-threshold)
        thresholds.append({
            "quantile": quantile, "threshold": float(threshold), "points": len(tail),
            "density_p": float(p), "exp_rate": float(rate),
            "exp_minus_power_loglik_per_point": float(np.average(log_exp-log_pareto, weights=positive)),
        })
    histogram_edges = np.geomspace(u[0], u[-1]*(1+1e-12), 29)
    histogram, _ = np.histogram(u, bins=histogram_edges, weights=w/w.sum())
    return {
        "skewness": float(skew), "fits": thresholds, "max": float(u[-1]),
        "screen_p_gt_3": len(thresholds) == 3 and min(row["density_p"] for row in thresholds) > 3,
        "exp_preferred_all_windows": len(thresholds) == 3 and all(
            row["exp_minus_power_loglik_per_point"] > 0 for row in thresholds
        ),
        "histogram_edges": histogram_edges.tolist(), "histogram_mass": histogram.tolist(),
    }


def langevin(model, seed, step_max, warm=4.0, block_time=2.0, blocks=8, cap=5.0):
    rng = np.random.default_rng(seed)
    shape = (model.dimension, model.rank)
    x = rng.normal(size=shape).astype(complex) / np.sqrt(model.n)
    time = 0.0
    before = after = 0.0
    values = {k: np.zeros(blocks, complex) for k in (*OBSERVABLES, "cs045", "i3")}
    times = np.zeros(blocks)
    magnitudes, weights = [], []
    step_count, reduced, cooled = 0, 0, 0
    failed = None
    dt_min = step_max
    while time < warm + blocks*block_time - 1e-12:
        try:
            k = -model.score(x)
        except np.linalg.LinAlgError:
            failed = "singular drift"
            break
        u = float(np.linalg.norm(k) / sqrt(x.size))
        if not np.isfinite(u) or np.max(np.abs(x)) > 1e3 or step_count > 250_000:
            failed = "nonfinite field or step limit"
            break
        adaptive_step = step_max * min(1.0, cap / max(1e-30, u))
        reduced += int(adaptive_step < step_max)
        dt_min = min(dt_min, adaptive_step)
        index = int(np.floor((time-warm + 1e-12)/block_time))
        end = warm if time < warm-1e-12 else warm + (index+1)*block_time
        dt = min(adaptive_step, end-time)
        if index >= 0:
            obs = model.observables(x)
            for name in values:
                values[name][index] += dt*obs[name]
            times[index] += dt
            magnitudes.append(u)
            weights.append(dt)
        x += dt*k + sqrt(2*dt)*rng.normal(size=shape)
        if step_count % 4 == 0:
            x, norm, cooled_norm = cool(model, x)
            if index >= 0:
                before += norm
                after += cooled_norm
                cooled += int(cooled_norm < norm)
        time += dt
        step_count += 1
    return {
        "seed": seed, "step_max": step_max, "failed": failed, "steps": step_count,
        "dt_min": dt_min, "adaptive_fraction": reduced / max(step_count, 1),
        "cooling_ratio": after / before if before else None,
        "nontrivial_cooling_steps": cooled, "blocks": values, "times": times,
        "drift": magnitudes, "drift_time": weights,
    }


def combine_chains(chains):
    times = np.concatenate([row["times"] for row in chains])
    measures = {
        k: ratio_summary(times, np.concatenate([row["blocks"][k] for row in chains]))
        for k in chains[0]["blocks"]
    }
    records = [{k: v for k, v in row.items() if k not in ("blocks", "times", "drift", "drift_time")}
               for row in chains]
    drift = np.concatenate([row["drift"] for row in chains])
    weighted = np.concatenate([row["drift_time"] for row in chains])
    return {
        "moments": measures, "chains": records,
        "drift_tail": drift_tail(drift, weighted) if len(drift) > 500 else None,
    }


def compare_observables(fine, comparison, max_error=0.08):
    result = {}
    for name in OBSERVABLES:
        a, b = fine[name], comparison[name]
        if a is None or b is None:
            result[name] = {"pass": False, "available": False}
            continue
        central = complex(a["re"]-b["re"], a["im"]-b["im"])
        absolute = abs(complex(b["re"], b["im"]))
        se = complex(np.hypot(a["se_re"], b["se_re"]), np.hypot(a["se_im"], b["se_im"]))
        limited_precision = abs(se) > max_error * absolute
        # An absolute tolerance relative to the observable's scale also applies
        # to the component predicted to vanish.
        within = all(
            delta <= max(3*error, 0.02*absolute)
            for delta, error in [(abs(central.real), se.real), (abs(central.imag), se.imag)]
        )
        result[name] = {
            "pass": bool(within and not limited_precision), "available": True,
            "delta": complex_record(central, se), "relative_se": float(abs(se) / absolute),
        }
    return result


def exact_n2_summary(mass2):
    fine, coarse = su2_reference(mass2, 100), su2_reference(mass2, 72)
    return {k: complex_record(fine[k], abs(fine[k]-coarse[k])) for k in OBSERVABLES}


def evaluate_gate(model, reference_data, coarse, fine):
    ref = reference_data["moments"]
    overlap = reference_data["reference_overlap"]
    resolution = overlap["denominator_z"]
    adequate_reference = (
        overlap["raw_weight_ess"] >= 64 and (resolution is None or resolution >= 5)
        and reference_data["radial_rule_delta"] < 1e-7
    )
    n2_quadrature = None
    if model.n == 2 and model.signature == "E":
        n2_quadrature = exact_n2_summary(model.mass2)
        cross_check = compare_observables(ref, n2_quadrature)
        adequate_reference &= all(row["pass"] for row in cross_check.values())
        ref = n2_quadrature
    checks = {
        "reference_resolved": bool(adequate_reference),
        "no_runaway": all(row["failed"] is None for arm in (coarse, fine) for row in arm["chains"]),
        "cooling_reduces_norm": model.signature == "E" and model.n < 4 or all(
            row["cooling_ratio"] is not None and row["cooling_ratio"] < 1
            for arm in (coarse, fine) for row in arm["chains"]
        ),
        "adaptive_steps_observed": all(
            any(row["adaptive_fraction"] > 0 for row in arm["chains"]) for arm in (coarse, fine)
        ),
        "power_screen": all(arm["drift_tail"] and arm["drift_tail"]["screen_p_gt_3"] for arm in (coarse, fine)),
        "exponential_tail_screen": all(
            arm["drift_tail"] and arm["drift_tail"]["exp_preferred_all_windows"] for arm in (coarse, fine)
        ),
    }
    comparison = compare_observables(fine["moments"], ref)
    step_comparison = compare_observables(fine["moments"], coarse["moments"])
    checks.update(
        observables_match=all(row["pass"] for row in comparison.values()),
        step_halving_stable=all(row["pass"] for row in step_comparison.values()),
    )
    return {
        "checks": checks, "pass": all(checks.values()), "reference_comparison": comparison,
        "step_comparison": step_comparison, "quadrature_E_N2": n2_quadrature,
    }


def run_point(n, signature):
    model = Model(n=n, signature=signature)
    reference_data = reference(model, 3830+n, 7 if n == 4 else 9)
    coarse, fine = [
        combine_chains([
            langevin(model, seed+n, step, cap=3.0)
            for seed in (810, 1337, 2112)
        ])
        for step in (0.012, 0.006)
    ]
    return {
        "n": n, "signature": signature, "mass2": model.mass2,
        "damping": model.damping if signature == "L" else None,
        "reference": reference_data, "coarse": coarse, "fine": fine,
        "gate": evaluate_gate(model, reference_data, coarse, fine),
    }
