"""Phase-corrected contour quadratures, HMC overlap, and full IKKT saddle tests."""

from concurrent.futures import ProcessPoolExecutor
from itertools import product
import json
from math import comb, factorial, prod

import numpy as np
from scipy.special import ndtri, roots_legendre
from scipy.stats import beta, chi2, gamma, genpareto, qmc

from ensemble import history
from exact_su2 import refined_lorentzian_reference
from ikkt import Model, comm
from samples import complex_record, ratio_summary

TILT = np.exp(1j * np.pi * np.array([-3] + [1]*9) / 16)


def complex_pair(x):
    return [float(np.real(x)), float(np.imag(x))]


def spectral_su2(unit, rotated=True):
    """Independent Sobol importance rule in ordered spatial Gram eigenvalues.

    Integrate the temporal Gaussian and its polynomial insertion analytically.
    """
    top = gamma.ppf(unit[:, 0], 8., scale=.32)
    v = beta.ppf(unit[:, 1], 4., 3.)
    u = beta.ppf(unit[:, 2], 3., 3.)
    logq = gamma.logpdf(top, 8., scale=.32) + beta.logpdf(v, 4., 3.) + beta.logpdf(u, 3., 3.)
    eigen = np.array([top, top*v, top*v*u])
    a, b, c = eigen
    if rotated:
        temporal, spatial = TILT[0], TILT[1]
    else:
        temporal = spatial = 1.
    g = spatial**2 * eigen
    spatial_sum = g.sum(axis=0)
    quartic = 2*(1-1j)*(g[0]*g[1]+g[0]*g[2]+g[1]*g[2])
    precision = 1 + 2*(1+1j)*(spatial_sum-g)
    var = .5 / precision
    gaussian = np.prod(precision**(-.5), axis=0)
    spectral = (a*b*c)**6.5*(a-b)*(a-c)*(b-c)*top**2*v
    weight = spectral*gaussian*np.exp(-quartic-spatial_sum-logq)
    # Constant spatial contour factor from the Pfaffian and measure.
    weight *= spatial**(27+24)
    normal, num = np.zeros(len(unit), complex), np.zeros(len(unit), complex)
    for powers in product(range(5), repeat=3):
        degree = sum(powers)
        if degree > 4:
            continue
        coefficient = (-1)**degree*comb(4, degree)*factorial(degree)/prod(factorial(p) for p in powers)
        for j, p in enumerate(powers):
            coefficient = coefficient*prod(range(1, 2*p, 2))*(var[j]/g[j])**p
        normal += coefficient
        num += coefficient * ((2*np.asarray(powers)[:, None]+1)*var).sum(axis=0)/2
    # Temporal tilt cancels in analytic Gaussian integration (including Jacobian).
    assert abs(temporal) == 1 or np.isclose(abs(temporal), 1)
    return weight*normal, weight*num


def overlap(weights):
    total = np.sum(weights)
    absolute = np.abs(weights).sum()
    return {
        "phase_factor": float(abs(total)/absolute),
        "amplitude_kish_ess": float(absolute**2/np.sum(abs(weights)**2)),
        "phase_adjusted_raw_ess": float(abs(total)**2/np.sum(abs(weights)**2)),
        "max_normalized_absolute_weight": float(max(abs(weights))/absolute),
    }


def summarize_blocks(den, num):
    record = ratio_summary(np.sum(den, axis=1), np.sum(num, axis=1))
    record.update(overlap(den.ravel()))
    block_means = den.mean(axis=1)
    record["denominator_signal_over_block_se"] = float(
        abs(block_means.mean())/(np.std(block_means, ddof=1)/np.sqrt(len(block_means))))
    return record


def run_su2():
    reference = refined_lorentzian_reference()
    arms = {}
    for rotated in (False, True):
        for power in (15, 17):
            den, num = [], []
            for seed in range(8):
                d, n = spectral_su2(qmc.Sobol(3, scramble=True, seed=14050+seed).random_base2(power), rotated)
                den.append(d)
                num.append(n)
            arms[f"{'tilted' if rotated else 'real'}_{power}"] = summarize_blocks(np.array(den), np.array(num))
    return {"reference": reference, "independent_spectral_rules": arms}


RADIAL_NODES = {n: roots_legendre(n) for n in (24, 48, 96)}


def radial(v, a, b, shape, order=48):
    """Integrate u=r² against u^(shape-1) exp(-a u-bu²)."""
    center = 2*(shape-1)/(a.real + np.sqrt(a.real**2+8*b*(shape-1)))
    width = 1/np.sqrt((shape-1)/center**2+2*b)
    lower, upper = max(0., center-12*width), center+16*width
    gl_x, gl_w = RADIAL_NODES[order]
    u = ((upper-lower)/2)*gl_x + (lower+upper)/2
    log = (shape-1)*np.log(u)-a*u-b*u*u
    offset = float(max(log.real))
    weights = gl_w*np.exp(log-offset)*(upper-lower)/2
    return offset, weights.sum(), v*np.dot(weights, u)


def spectral_su3_draws(power, seed):
    """Wishart/Bartlett angular pushforward with conditional radial quadrature."""
    model = Model(3, signature="L")
    r = model.rank
    nodes = qmc.Sobol(r*(r+1)//2+r, scramble=True, seed=seed).random_base2(power)
    upper = np.zeros((len(nodes), r, r))
    diag = np.arange(r)
    upper[:, diag, diag] = np.sqrt(chi2.ppf(nodes[:, :r], 9-diag))
    i, j = np.triu_indices(r, k=1)
    upper[:, i, j] = ndtri(nodes[:, r:r+len(i)])
    y = np.zeros((len(nodes), 10, r))
    y[:, 0, :] = ndtri(nodes[:, -r:])
    y[:, 1:9, :] = upper
    y /= np.sqrt(np.sum(y*y, axis=(1, 2)))[:, None, None]
    x = y * TILT[None, :, None]
    logs = np.empty(len(nodes))
    den, num = np.empty(len(nodes), complex), np.empty(len(nodes), complex)
    max_radial_change = 0.
    for i, field in enumerate(x):
        phase, magnitude = model.weight(model.fermion(field))
        b, a, _, _ = model.boson(field)
        shape = (10*model.rank+model.degree)/2
        v = np.sum(field[0]**2)/model.n
        offset, d, n = radial(v, a, b.real, shape)
        if i % 128 == 0:
            h, exact_d, exact_n = radial(v, a, b.real, shape, 96)
            max_radial_change = max(max_radial_change, abs((d/exact_d)*np.exp(offset-h)-1),
                                    abs((n/exact_n)*np.exp(offset-h)-1))
        logs[i] = magnitude+offset
        den[i], num[i] = d*phase, n*phase
    return logs, den, num, max_radial_change


def spectral_su3():
    arms = {}
    for power in (10, 12):
        with ProcessPoolExecutor(max_workers=4) as pool:
            tasks = [pool.submit(spectral_su3_draws, power, 14200+i) for i in range(8)]
            rows = [task.result() for task in tasks]
        scale = max(np.max(r[0]) for r in rows)
        amp = np.exp(np.stack([r[0] for r in rows])-scale)
        den = np.stack([r[1] for r in rows])*amp
        num = np.stack([r[2] for r in rows])*amp
        arms[str(power)] = summarize_blocks(den, num)
        arms[str(power)]["max_48_vs_96_radial_relative_change"] = max(r[3] for r in rows)
    return arms


def tail_tests(values):
    """Exponential-versus-generalized Pareto likelihood at fixed quantiles."""
    rows = []
    for q in (.90, .95, .975):
        cutoff = np.quantile(values, q)
        excess = values[values > cutoff]-cutoff
        shape, _, scale = genpareto.fit(excess, floc=0)
        log_p = np.sum(genpareto.logpdf(excess, shape, loc=0, scale=scale))
        log_e = -len(excess)*(np.log(excess.mean())+1)
        improvement = 2*(log_p-log_e)-2
        rows.append({"q": q, "n": len(excess), "threshold": float(cutoff), "shape": float(shape),
                     "delta_AIC_exp_minus_gpd": float(improvement),
                     "pareto_preferred": bool(shape > 0 and improvement > 2)})
    return rows


def extent_only(model, point):
    return np.sum(point[0]**2)/model.n


def sample_hmc(n, floor, seed):
    model = Model(n, signature="L")
    row = history(model, seed, 160, 1024, 7, TILT, extent_only, floor=floor)
    return row


def run_hmc(n):
    arms = {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        tasks = {(floor, i): pool.submit(sample_hmc, n, floor, 14400+100*n+10*j+i)
                 for j, floor in enumerate((.16, .30)) for i in range(4)}
        for floor in (.16, .30):
            rows = [tasks[floor, i].result() for i in range(4)]
            den = np.stack([r["weights"][:, 0]*r["amplitudes"] for r in rows])
            num = den*np.stack([r["observations"] for r in rows])
            # 8 blocks per chain, plus a four-chain blocking sensitivity check.
            arms[str(floor)] = summarize_blocks(den.reshape(32, -1), num.reshape(32, -1))
            arms[str(floor)]["whole_chain_blocks"] = summarize_blocks(den, num)
            magnitude = np.concatenate([r["forces"] for r in rows])
            means = np.concatenate([r["amplitudes"] for r in rows])
            arms[str(floor)].update({
                "mean_amplitude_correction": float(means.mean()),
                "chains": [{k: r[k] for k in ("seed", "step", "acceptance", "singular_trajectories")} for r in rows],
                "physical_log_drift_tails": tail_tests(magnitude[:, 0]),
                "softened_proposal_force_tails": tail_tests(magnitude[:, 1]),
            })
    return arms


def spin_matrices(n):
    j = (n-1)/2
    m = np.arange(j, -j-1, -1)
    raising = np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)), 1)
    return np.array([(raising+raising.T)/2, (raising-raising.T)/2j, np.diag(m)])


def saddles():
    model = Model(4, signature="L")
    spin = spin_matrices(4)
    casimir = np.trace(spin[2]@spin[2]).real
    seeds = np.zeros((10, 4, 4), complex)
    seeds[1:4] = spin
    basis = model.coordinates(seeds)
    radial_squares = np.roots([2*(1-1j), model.mass2, -model.degree/(3*4*casimir)])
    rows = []
    for square in radial_squares:
        point = np.sqrt(square)*basis
        matrices = model.fields(point)
        fermion = model.fermion(point)
        phase, logpf = model.weight(fermion)
        action, _ = model.boson(point, with_gradient=True)
        effective = action-logpf-1j*np.angle(phase)
        gradient = model.score(point)
        # Differentiate the full holomorphic score in every ambient coordinate.
        hess = np.empty((point.size, point.size), complex)
        step = 1e-5
        for i in range(point.size):
            delta = np.zeros(point.shape)
            delta.flat[i] = step
            hess[:, i] = ((model.score(point+delta)-model.score(point-delta))/(2*step)).ravel()
        s = np.linalg.svd(hess, compute_uv=False)
        rows.append({"radius_squared": complex_pair(square), "effective_action_principal": complex_pair(effective),
                     "full_gradient_rms": float(np.sqrt(np.mean(abs(gradient)**2))),
                     "gradient_max_component": float(max(abs(gradient.ravel()))),
                     "max_commutator_frobenius": float(max(
                         np.linalg.norm(comm(matrices[i], matrices[j])) for i in range(10) for j in range(i))),
                     "fermion_condition": float(np.linalg.cond(fermion)),
                     "hessian_near_zero_count_1e_7": int(np.count_nonzero(s < 1e-7)),
                     "hessian_min_resolved_singular_value": float(min(s[s >= 1e-7])),
                     "hessian_max_transpose_asymmetry": float(max(abs(hess-hess.T).ravel())),
                     "unoccupied_axes": [0, 4, 5, 6, 7, 8, 9]})
    actions = np.array([row["effective_action_principal"] for row in rows])
    return {"saddles": rows, "orbit_dimension_expected": 33,
            "difference_effective_action_second_minus_first": (actions[1]-actions[0]).tolist(),
            "intersection_numbers": None, "global_dominance": None}


def comparison(result, target, target_se):
    relative = abs(result["re"]-target)/abs(target)
    delta_se = abs(result["re"]-target)/np.hypot(result["se_re"], target_se)
    return {"relative_error": float(relative), "combined_standard_errors": float(delta_se),
            "passes": bool(relative <= .02 and delta_se < 1.5)}


def run(output, progress):
    results = {}
    results["su2"] = run_su2()
    ref = results["su2"]["reference"]["x0sq"]
    check = comparison(results["su2"]["independent_spectral_rules"]["tilted_17"], ref["re"], ref["se_re"])
    results["su2"]["quadrature_comparison"] = check
    progress(1, "SU(2) finite spectral reference cross-check", {"su2_reference_real": ref["re"],
             "su2_relative_error": check["relative_error"]})
    results["su3_spectral"] = spectral_su3()
    progress(2, "SU(3) angular cubature overlap", {"su3_angular_ess": results["su3_spectral"]["12"]["phase_adjusted_raw_ess"]})
    results["hmc"] = {str(n): run_hmc(n) for n in (2, 3)}
    for floor, r in results["hmc"]["2"].items():
        r["comparison_to_exact"] = comparison(r, ref["re"], ref["se_re"])
    progress(3, "HMC ensemble overlap", {"su3_hmc_ess": results["hmc"]["3"]["0.16"]["phase_adjusted_raw_ess"]})
    results["su4"] = saddles()
    max_gradient = max(r["full_gradient_rms"] for r in results["su4"]["saddles"])
    progress(4, "SU(4) full saddle gradients", {"su4_max_gradient_rms": max_gradient})
    results["gate_5a"] = {
        "verdict": "hold",
        "su2_independent_spectral_crosscheck": check["passes"],
        "su3_certified_exact_reference": False,
        "physical_log_drift_exponential_tail_proved": False,
        "su4_nonabelian_full_saddle_test": max_gradient < 1e-10,
        "su4_intersection_and_dominance_resolved": False,
        "gpu_usd": 0,
    }
    (output/"ikkt_results.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    return results
