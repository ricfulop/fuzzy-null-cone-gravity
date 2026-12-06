"""Bounded massless Euclidean IKKT phase-density and paired path checks."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from time import perf_counter, process_time

import numpy as np


STARTS = ("spread", "near-commuting")
DIVISORS = (1, 2, 4)
EPSILON = 0.04
BASE_STEPS = 8
PAIR_COUNT = 24
JUMP_LIMIT = 0.01
JUMP_ANGLE = np.pi / 2
PRODUCTION_DIVISOR = 2
REFERENCES = {4: (0.5239, 0.0103), 5: (0.2137, 0.0275)}
FIXTURE = Path(__file__).with_name("p12_su5_positions.npz")


def _model(n):
    from reference_model import Model
    return Model(n)


def _start(model, family, rng):
    shape = (10, model.d)
    if family == "spread":
        return rng.normal(0, 0.45, shape)
    x = rng.normal(0, 0.18, shape)
    rank = model.n - 1
    x[:, -rank:] += rng.normal(0, 0.85, (10, rank))
    return x


def _clock():
    return process_time(), perf_counter()


def _elapsed(clocks):
    cpu_start, wall_start = clocks
    return {"cpu_s": process_time() - cpu_start, "wall_s": perf_counter() - wall_start}


def _initial(model, x):
    state = model.evaluate(x)
    return x, state, model.phase(state[2])


def _bin(phase, bins):
    # The interval is [-pi, pi), including both signed-zero branch-cut variants.
    return int(((np.angle(phase) + np.pi) % (2 * np.pi)) * bins / (2 * np.pi)) % bins


def _path(model, current, momentum, step, steps, monitor=False):
    from reference_model import verlet
    x, state, phase = current
    trace = [] if monitor else None
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        trial, q, update = verlet(model, x, momentum, state, step, steps, trace)
        delta = float(update[0] - state[0] + (np.sum(q*q) - np.sum(momentum*momentum)) / 2)
        if not np.isfinite(delta):
            raise FloatingPointError("nonfinite Hamiltonian increment")
        if monitor:
            points = np.asarray([phase, *(model.phase(s[2]) for _, s in trace)])
            increments = np.angle(points[1:] * points[:-1].conj())
            if not np.all(np.isfinite(increments)):
                raise FloatingPointError("nonfinite phase path")
            maximum = float(np.max(np.abs(increments)))
            endpoint_angle = np.angle(points[-1] * phase.conjugate())
            winding = round((increments.sum() - endpoint_angle) / (2 * np.pi))
            return (trial, update, points[-1]), delta, maximum, winding
        endpoint = model.phase(update[2])
        if not np.isfinite(endpoint):
            raise FloatingPointError("nonfinite endpoint phase")
        return (trial, update, endpoint), delta, None, None


def _paired(model, positions, rng, steps, epsilon=EPSILON):
    maxima = {str(d): [] for d in DIVISORS}
    windings = {str(d): [] for d in DIVISORS}
    failures = {str(d): 0 for d in DIVISORS}
    accepted = {str(d): 0 for d in DIVISORS}
    accepted_jumps = accepted.copy()
    endpoint_angles = {str(d): [] for d in DIVISORS[:-1]}
    endpoint_positions = {str(d): [] for d in DIVISORS[:-1]}

    for x in positions:
        p = rng.standard_normal(x.shape)
        log_u = -rng.exponential()
        endpoints = {}
        try:
            current = _initial(model, x)
        except FloatingPointError:
            current = None
        for d in DIVISORS:
            key = str(d)
            try:
                if current is None:
                    raise FloatingPointError("invalid starting configuration")
                endpoint, delta, maximum, winding = _path(
                    model, current, p, epsilon / d, steps * d, monitor=True,
                )
            except FloatingPointError:
                failures[key] += 1
                continue
            maxima[key].append(maximum)
            windings[key].append(winding)
            mh_accepted = log_u < -delta
            accepted[key] += int(mh_accepted)
            accepted_jumps[key] += int(mh_accepted and maximum > JUMP_ANGLE)
            endpoints[key] = (endpoint[0], endpoint[2])

        if "4" in endpoints:
            fine_x, fine_phase = endpoints["4"]
            for key, values in endpoint_angles.items():
                if key in endpoints:
                    trial, phase = endpoints[key]
                    values.append(float(abs(np.angle(phase * fine_phase.conjugate()))))
                    endpoint_positions[key].append(float(np.linalg.norm(trial - fine_x)))

    count = len(positions)
    jumps = {k: failures[k] + sum(x > JUMP_ANGLE for x in values)
             for k, values in maxima.items()}
    return {
        "trajectories": count,
        "jump_fractions": {k: v / count if count else None for k, v in jumps.items()},
        "jump_counts_including_failures": jumps,
        "accepted_only_jump_counts": accepted_jumps,
        "accepted_only_jump_fractions": {
            k: accepted_jumps[k] / v if v else None for k, v in accepted.items()
        },
        "epsilon": epsilon,
        "duration": epsilon * steps,
        "zero_jump_95pct_upper_bound_if_independent": 1 - 0.05**(1 / count) if count else None,
        "numeric_failures": failures,
        "phase_path_maxima_rad": maxima,
        "phase_path_windings": windings,
        "phase_quenched_accepts_using_shared_uniform": accepted,
        "paired_endpoint_angle_difference_vs_quarter_rad": endpoint_angles,
        "paired_endpoint_position_norm_difference_vs_quarter": endpoint_positions,
    }


def refinement(quick=False, *, positions=None):
    """P12 uses the same x, momentum, duration and MH uniform for all divisors.

    All proposals count, and a failed path counts as a jump. The node diagnostic
    can miss excursion between nodes. Quick mode uses unthermalized positions.
    """
    clocks = _clock()
    steps = 1 if quick else BASE_STEPS
    origin = "caller-supplied 24P positions"
    fingerprint = None
    if positions is None and not quick and FIXTURE.is_file():
        raw = FIXTURE.read_bytes()
        fingerprint = sha256(raw).hexdigest()
        with np.load(BytesIO(raw), allow_pickle=False) as archive:
            positions = {key: archive[key] for key in STARTS if key in archive}
        origin = FIXTURE.name
    if positions is None and quick:
        model = _model(5)
        rng = np.random.default_rng(260201)
        positions = {key: [_start(model, key, rng)] for key in STARTS}
        origin = "synthetic quick inputs"
    if positions is None:
        origin = "missing 24P production positions"
    rows = {}
    model = _model(5) if positions is not None else None
    for i, key in enumerate(STARTS):
        x = np.asarray((positions or {}).get(key, np.empty((0, 10, 24))), dtype=float)
        if x.ndim != 3 or x.shape[1:] != (10, 24) or not np.all(np.isfinite(x)):
            raise ValueError(f"{key} positions must be finite with shape (samples,10,24)")
        x = x[:1 if quick else PAIR_COUNT]
        if len(np.unique(x.reshape(len(x), 240), axis=0)) != len(x):
            raise ValueError(f"{key} positions must be distinct")
        rows[key] = _paired(model, x, np.random.default_rng(260210 + i), steps)
    return {
        **rows,
        "quick": quick,
        "size": 5,
        "epsilon": EPSILON,
        "duration": EPSILON * steps,
        "threshold_rad": float(JUMP_ANGLE),
        "sample_origin": origin,
        "fixture_sha256": fingerprint,
        **_elapsed(clocks),
    }


def _qualified(report):
    archived = report.get("paired_protocol") == "24P-nominal-h"
    if (report.get("exploratory") is True or report.get("quick") is not False or report.get("size") != 5
            or report.get("threshold_rad") != JUMP_ANGLE):
        return False
    if not archived and (report.get("epsilon") != EPSILON
                         or report.get("duration") != EPSILON * BASE_STEPS):
        return False
    for key in STARTS:
        row = report.get(key, {})
        if archived:
            expected_h = dict(zip(STARTS, (0.04426293307845967, 0.044707782951533555)))
            if row.get("epsilon") != expected_h[key] or row.get("duration") != 11 * expected_h[key]:
                return False
            accepted_fractions = row.get("accepted_only_jump_fractions", {})
            if any(accepted_fractions.get(d) is None or accepted_fractions[d] > JUMP_LIMIT
                   for d in ("2", "4")):
                return False
        count = row.get("trajectories")
        if type(count) is not int or count < PAIR_COUNT:
            return False
        for divisor in ("2", "4"):
            jump = row.get("jump_fractions", {}).get(divisor)
            if type(jump) not in (float, int) or not 0 <= jump <= JUMP_LIMIT:
                return False
    return True


def _checkpoint(raw):
    with np.load(BytesIO(raw), allow_pickle=False) as archive:
        arrays = {}
        suffix = "_literal_hex"
        for key in archive.files:
            item = archive[key]
            if key.endswith(suffix):
                item = np.load(BytesIO(bytes.fromhex(item.item().decode("ascii"))),
                               allow_pickle=False)
                key = key.removesuffix(suffix)
            arrays[key] = item
    return arrays


def _boundary_positions(archive_dir):
    positions, provenance = {}, {}
    for family in STARTS:
        distinct = []
        for chunk in (1, 2):
            name = f"{family}_{chunk}.npz"
            raw = (Path(archive_dir) / name).read_bytes()
            saved = _checkpoint(raw)
            meta = json.loads(saved["metadata"].item())
            if (meta["start"] != family or meta["chunk"] != chunk
                    or meta["status"] != "complete"):
                raise ValueError(f"{name} is not a complete 24P production checkpoint")
            indices = {}
            for key in ("initial_position", "final_position"):
                x = saved[key]
                if x.shape != (10, 24) or not np.all(np.isfinite(x)):
                    raise ValueError(f"{name} has an invalid {key}")
                for i, seen in enumerate(distinct):
                    if np.array_equal(x, seen):
                        break
                else:
                    i = len(distinct)
                    distinct.append(x)
                indices[key] = i
            provenance[name] = {"sha256": sha256(raw).hexdigest(), "position_indices": indices}
        positions[family] = np.asarray(distinct)
    return positions, provenance


def replay_24p_positions(archive_dir, *, stride=16):
    """Return fixture arrays and provenance from archived 24P chunks 1 and 2.

    This is local deterministic replay of a bounded prefix, around 768 HMC
    updates at the default stride. The runner can package the returned arrays.
    """
    if type(stride) is not int or not 2 <= stride <= 16:
        raise ValueError("24P fixture stride must be an integer from 2 to 16")
    model = _model(5)
    samples, provenance = {}, {}
    per_chunk = PAIR_COUNT // 2
    for family in STARTS:
        positions = []
        for chunk in (1, 2):
            name = f"{family}_{chunk}.npz"
            raw = (Path(archive_dir) / name).read_bytes()
            saved = _checkpoint(raw)
            meta = json.loads(saved["metadata"].item())
            target = stride * per_chunk
            stop = min(stride * (per_chunk + 4), len(saved["diagnostics"]), meta["sweep_count"])
            if (meta["start"] != family or meta["chunk"] != chunk
                    or meta["status"] != "complete" or stop < target):
                raise ValueError(f"{name} is not a complete 24P production checkpoint")
            rng = np.random.default_rng()
            rng.bit_generator.state = meta["initial_rng"]
            prior = int(meta["cumulative_sweeps"]) - meta["sweep_count"]
            current = _initial(model, saved["initial_position"])
            offsets = []
            for index in range(stop):
                p = rng.standard_normal(current[0].shape)
                step = meta["h"] * rng.uniform(0.9, 1.1)
                steps = int(rng.integers(7, 16))
                failed = accepted = False
                try:
                    endpoint, delta, _, _ = _path(model, current, p, step, steps)
                    accepted = np.log(rng.random()) < -delta
                    if accepted:
                        current = endpoint
                except FloatingPointError:
                    failed = True
                diagnostic = saved["diagnostics"][index]
                refresh = (prior + index + 1) % 8 == 0
                if (steps != diagnostic[0] or not np.isclose(step, diagnostic[1], rtol=1e-14, atol=0)
                        or accepted != bool(diagnostic[2]) or failed != bool(diagnostic[3])
                        or refresh != bool(diagnostic[7])
                        or abs(current[2] - saved["phase"][index]) > 1e-7):
                    raise ValueError(f"{name} trace differs at sweep {index + 1}")
                if refresh:
                    current = _refresh_24p_radius(model, current, rng)
                if (index + 1) % stride == 0 and all(not np.array_equal(current[0], x) for x in positions):
                    positions.append(current[0].copy())
                    offsets.append(index + 1)
                    if len(offsets) == per_chunk:
                        break
            if len(offsets) != per_chunk:
                raise ValueError(f"{name} yielded only {len(offsets)} distinct replay positions")
            provenance[name] = {"sha256": sha256(raw).hexdigest(), "one_based_sweeps": offsets}
        samples[family] = np.asarray(positions)
    return samples, provenance



def archived_refinement(archive_dir, *, boundary_only=False, stride=8):
    """Match each 24P nominal step size and use eleven baseline leapfrog steps."""
    clocks = _clock()
    if boundary_only:
        positions, provenance = _boundary_positions(archive_dir)
    else:
        positions, provenance = replay_24p_positions(archive_dir, stride=stride)
    model = _model(5)
    rows = {}
    for i, family in enumerate(STARTS):
        frozen_steps = set()
        for chunk in (1, 2):
            name = f"{family}_{chunk}.npz"
            saved = _checkpoint((Path(archive_dir) / name).read_bytes())
            metadata = json.loads(saved["metadata"].item())
            frozen_steps.add(metadata["h"])
        if len(frozen_steps) != 1:
            raise ValueError("24P nominal step changed between production chunks")
        x = positions[family]
        distinct = len(np.unique(x.reshape(-1, 240), axis=0))
        if not boundary_only and distinct != PAIR_COUNT:
            raise ValueError(f"{family} replay yielded only {distinct} distinct positions")
        momenta = 4 if boundary_only else 1
        trials = np.repeat(x, momenta, axis=0)
        row = _paired(model, trials, np.random.default_rng(260210 + i), 11, frozen_steps.pop())
        row.update(distinct_positions=distinct, momenta_per_position=momenta)
        if boundary_only:
            row.pop("zero_jump_95pct_upper_bound_if_independent")
        rows[family] = row
    return {
        **rows, "size": 5, "quick": False,
        "threshold_rad": float(JUMP_ANGLE), "paired_protocol": "24P-nominal-h",
        "exploratory": boundary_only,
        "sample_origin": (
            "24P production checkpoint boundaries" if boundary_only
            else "24P verified archived production replay"
        ),
        "replay_sources": provenance, **_elapsed(clocks),
    }


def _refresh_24p_radius(model, current, rng):
    x, state, phase = current
    _, gradient, matrix, sb, logpf = state
    scale = (rng.gamma(108.) / sb)**.25
    _, grad_sb = model.boson(x, model.adjoint(x))
    sb *= scale**4
    logpf += 8 * model.d * np.log(scale)
    return (x * scale, (sb - logpf, scale**3 * grad_sb + (gradient - grad_sb) / scale,
                        matrix * scale, sb, logpf), phase)


@dataclass(frozen=True)
class Budget:
    replicas: int
    train: int
    frozen_warmup: int
    held_out: int
    bins: int
    base_steps: int


QUICK = Budget(2, 4, 2, 8, 4, 1)
PILOT = Budget(4, 128, 64, 384, 8, BASE_STEPS)


def _move(model, rng, current, bias, steps):
    p = rng.standard_normal(current[0].shape)
    log_u = -rng.exponential()
    try:
        endpoint, delta, _, _ = _path(model, current, p, EPSILON / PRODUCTION_DIVISOR,
                                       steps * PRODUCTION_DIVISOR)
    except FloatingPointError:
        return current, False, True
    bins = len(bias)
    correction = bias[_bin(endpoint[2], bins)] - bias[_bin(current[2], bins)]
    accepted = log_u < -delta - correction
    return endpoint if accepted else current, accepted, False


def _train(model, rng, current, budget):
    # Bounded Wang-Landau: raise the log penalty of the visited bin, with
    # preassigned successively smaller increments. Freeze even if coverage is poor.
    bias = np.zeros(budget.bins)
    visits = np.zeros(budget.bins, dtype=int)
    for i in range(budget.train):
        current, _, _ = _move(model, rng, current, bias, budget.base_steps)
        idx = _bin(current[2], budget.bins)
        bias[idx] += 0.5 / (2 ** (4 * i // budget.train))
        bias -= bias.mean()
        visits[idx] += 1
    bias.setflags(write=False)
    return current, bias, visits


def _holdout(model, rng, current, bias, budget, warmup):
    clocks = _clock()
    for _ in range(warmup):
        current, _, _ = _move(model, rng, current, bias, budget.base_steps)
    warmup_time = _elapsed(clocks)
    clocks = _clock()
    phases, indices = [], []
    accepted = failures = 0
    for _ in range(budget.held_out):
        current, moved, failed = _move(model, rng, current, bias, budget.base_steps)
        phases.append(current[2])
        indices.append(_bin(current[2], budget.bins))
        accepted += moved
        failures += failed
    draws = np.asarray(phases), np.asarray(indices), accepted, failures
    return draws, {"warmup": warmup_time, "held_out_sampling": _elapsed(clocks)}


def _blocked_variance(phases, weights, block):
    """Delete-block jackknife trace of the complex self-normalized mean."""
    blocks = len(phases) // block
    if blocks < 8:
        return None
    stop = blocks * block
    w = weights[:stop].reshape(blocks, block).sum(axis=1)
    wz = (weights[:stop] * phases[:stop]).reshape(blocks, block).sum(axis=1)
    denominator = w.sum() - w
    if np.any(denominator <= 0):
        return None
    leave_out = (wz.sum() - wz) / denominator
    return float((blocks - 1) * np.mean(np.abs(leave_out - leave_out.mean())**2))


def _vector(z):
    return [float(z.real), float(z.imag)]


def _measure(phases, indices, accepted, failures, bias, budget):
    # The frozen target is proportional to exp(-U - bias). Each retained
    # state, including repeats after rejection, gets the inverse tilt exp(bias).
    weights = np.exp(bias[indices] - np.max(bias[indices]))
    phase = complex(np.average(phases, weights=weights))
    width = 2 * np.pi / len(bias)
    midpoint = complex(np.average(np.exp(1j * (-np.pi + width * (indices + 0.5))),
                                  weights=weights))
    counts = np.bincount(indices, minlength=len(bias))
    masses = np.bincount(indices, weights=weights, minlength=len(bias))
    pq_masses = masses / weights.sum()
    phase_sums = np.zeros(len(bias), dtype=complex)
    np.add.at(phase_sums, indices, weights * phases)
    conditional = [_vector(total / mass) if mass else None
                   for total, mass in zip(phase_sums, masses)]
    edge_count = np.count_nonzero(np.diff(indices))
    ess = float(weights.sum()**2 / np.dot(weights, weights))
    variances = [_blocked_variance(phases, weights, block) for block in (16, 32)]
    low, high = variances
    stable = low is not None and high is not None and low > 0 and 0.5 <= high / low <= 2
    mixing = bool(
        stable and accepted / len(phases) >= 0.25 and failures / len(phases) <= 0.01
        and np.min(counts) >= 4 and edge_count >= 24 and ess >= len(phases) / 4
    )
    return {
        "phase": _vector(phase),
        "phase_modulus": abs(phase),
        "bin_center_phase": _vector(midpoint),
        "bin_center_shift": abs(phase - midpoint),
        "bin_center_error_bound": float(2 * np.sin(width / 4)),
        "phase_quenched_bin_masses": pq_masses.tolist(),
        "conditional_bin_phases": conditional,
        "importance_ess_ignoring_autocorrelation": ess,
        "within_replica_covariance_trace": max(variances) if None not in variances else None,
        "jackknife_covariance_trace_by_block": dict(zip(("16", "32"), variances)),
        "held_out_draws": budget.held_out,
        "bin_counts": counts.tolist(),
        "bin_transitions": int(edge_count),
        "acceptance": accepted / len(phases),
        "numeric_failure_fraction": failures / len(phases),
        "mixing_pass": mixing,
    }


def _replica(model, family, seed, budget, biased):
    clocks = _clock()
    rng = np.random.default_rng(seed)
    current = _initial(model, _start(model, family, rng))
    bias = np.zeros(budget.bins)
    visits = np.zeros(budget.bins, dtype=int)
    if biased:
        current, bias, visits = _train(model, rng, current, budget)
    training_time = _elapsed(clocks)
    warmup = budget.frozen_warmup + (0 if biased else budget.train)
    draws, timings = _holdout(model, rng, current, bias, budget, warmup)
    row = _measure(*draws, bias, budget)
    row.update(_elapsed(clocks), start=family, warmup_draws=warmup,
               bias=bias.tolist(), training_visits=visits.tolist(),
               timings={"setup_and_training": training_time, **timings})
    if biased:
        row["mixing_pass"] &= bool(np.all(visits > 0))
    return row


def _pool(rows):
    phases = np.array([complex(*row["phase"]) for row in rows])
    estimate = complex(phases.mean())
    between = float(np.var(phases, ddof=1) / len(phases))
    within = [row["within_replica_covariance_trace"] for row in rows]
    within_mean = float(np.sum(within) / len(rows)**2) if None not in within else None
    # Replica dispersion already carries MC noise. The maximum provides a floor
    # from conditional chain errors without counting that noise twice.
    variance = max(between, within_mean) if within_mean is not None else None
    return {
        "phase": _vector(estimate),
        "phase_modulus": abs(estimate),
        "complex_se": float(np.sqrt(variance)) if variance is not None else None,
        "complex_variance_of_mean": variance,
        "between_replica_variance_of_mean": between,
        "within_replica_variance_of_mean": within_mean,
        "cpu_s": sum(row["cpu_s"] for row in rows),
        "wall_s": sum(row["wall_s"] for row in rows),
        "rows": rows,
    }


def _compare(n, budget, quick, exploratory):
    clocks = _clock()
    model = _model(n)
    biased, direct = [], []
    seeds = np.random.SeedSequence([260220, n]).spawn(2 * budget.replicas)
    for i in range(budget.replicas):
        family = STARTS[i % len(STARTS)]
        biased.append(_replica(model, family, seeds[2*i], budget, True))
        direct.append(_replica(model, family, seeds[2*i + 1], budget, False))
    density, ordinary = _pool(biased), _pool(direct)
    reference, historical_se = REFERENCES[n]
    se = density["complex_se"]
    direct_se = ordinary["complex_se"]
    reference_z = direct_z = gain = None
    if se is not None and direct_se is not None:
        reference_z = float(abs(density["phase_modulus"] - reference) / np.hypot(se, historical_se))
        combined_se = np.hypot(se, direct_se)
        if combined_se > 0:
            direct_z = float(abs(complex(*density["phase"]) - complex(*ordinary["phase"]))
                             / combined_se)
        density_cost_variance = density["cpu_s"] * se**2
        if density_cost_variance > 0:
            gain = ordinary["cpu_s"] * direct_se**2 / density_cost_variance

    mixing = (
        not exploratory and not quick and all(row["mixing_pass"] for row in biased + direct)
        and direct_z is not None and direct_z <= 3
    )
    return {
        "grade": "EXPLORATORY" if exploratory or quick else "QUALIFIED-PATH-PILOT",
        "held_out": True,
        "replicas": budget.replicas,
        "mixing_pass": mixing,
        "reference_z": reference_z,
        "efficiency_gain": gain,
        "historical_reference": {"modulus": reference, "se": historical_se,
                                 "status": "marginal" if n == 5 else "finite-N historical"},
        "same_measure_direct_z": direct_z,
        "density": density,
        "ordinary_reweighting": ordinary,
        "budget": vars(budget),
        "efficiency_metric": "ordinary / biased all-chain CPU times complex variance of mean",
        "finite_binning": "exact phase in weighted bin averages; midpoint shift and bound diagnostic",
        "finite_volume": "fixed matrix size; no infinite-N systematic error inferred",
        **_elapsed(clocks),
    }


def run(quick=False, *, qualification=None, allow_exploratory=False, budget=None):
    """Use a successful SU(5) P12 check or explicitly run an exploratory comparison."""
    if qualification is None and not quick:
        qualification = refinement()
    qualified = qualification is not None and _qualified(qualification)
    if not qualified and not quick and not allow_exploratory:
        return {str(n): {"grade": "HOLD-P12", "held_out": False, "replicas": 0,
                         "mixing_pass": False, "reference_z": None, "efficiency_gain": None}
                for n in REFERENCES}
    budget = budget or (QUICK if quick else PILOT)
    rows = {str(n): _compare(n, budget, quick, exploratory=not qualified) for n in REFERENCES}
    su4, su5 = (rows[key]["density"] for key in ("4", "5"))
    se4, se5 = su4["complex_se"], su5["complex_se"]
    rows["5"]["finite_size_comparison_to_su4"] = {
        "su5_minus_su4_phase_modulus": su5["phase_modulus"] - su4["phase_modulus"],
        "combined_complex_se": float(np.hypot(se4, se5)) if se4 is not None and se5 is not None else None,
        "scope": "two fixed matrix sizes; no estimate of the infinite-N limit",
    }
    return rows
