"""Restricted-density Fourier benchmark on exactly solvable phase controls."""
import cmath
from dataclasses import dataclass
import json
import math
from pathlib import Path
import random

import orx_run


@dataclass(frozen=True)
class PhaseControl:
    name: str
    variance: float
    shift: float

    def density(self, phase):
        left = math.exp(-((phase - self.shift) ** 2) / (2 * self.variance))
        right = math.exp(-((phase + self.shift) ** 2) / (2 * self.variance))
        return (left + right) / 2

    def tilted_envelope(self, center, width, slope):
        lower, upper = center - width / 2, center + width / 2
        maxima = []
        for mean in (-self.shift, self.shift):
            peak = min(upper, max(lower, mean - self.variance * slope / width))
            exponent = -((peak - mean) ** 2) / (2 * self.variance)
            exponent -= slope * (peak - center) / width
            maxima.append(math.exp(exponent))
        # The maximum of the mixture is bounded by the sum of component maxima.
        return math.fsum(maxima) / 2 * (1 + 1e-12)

    @property
    def truth(self):
        return math.exp(-self.variance / 2) * math.cos(self.shift)

    def direct_draw(self, rng):
        center = self.shift if rng.getrandbits(1) else -self.shift
        return rng.gauss(center, math.sqrt(self.variance))


def tilted_samples(control, center, width, slope, count, rng):
    envelope = control.tilted_envelope(center, width, slope)
    samples = []
    for proposals in range(1, 32 * count + 1):
        offset = rng.random() - 0.5
        density = control.density(center + width * offset) * math.exp(-slope * offset)
        if rng.random() * envelope < density:
            samples.append(offset)
            if len(samples) == count:
                return samples, proposals
    raise RuntimeError("Restricted rejection sampler exceeded its proposal cap")


def quadrature_slope(control, center, width):
    # Simpson quadrature on the tilted first moment, followed by bisection.
    offsets = [k / 64 - 0.5 for k in range(65)]
    coefficients = [
        offset * control.density(center + width * offset) * simpson_weight(k, 64)
        for k, offset in enumerate(offsets)
    ]
    lower, upper = -16.0, 16.0

    def moment(slope):
        return math.fsum(term * math.exp(-slope * u) for term, u in zip(coefficients, offsets))

    if moment(lower) <= 0 or moment(upper) >= 0:
        raise RuntimeError("No restricted mean root in the quadrature bracket")
    for _ in range(36):
        midpoint = (lower + upper) / 2
        if moment(midpoint) > 0:
            lower = midpoint
        else:
            upper = midpoint
    return (lower + upper) / 2


def sample_slope(control, center, width, gate, rng):
    slope = 0.0
    proposals = 0
    for batch in range(1, gate["slope_batches"] + 1):
        samples, attempts = tilted_samples(control, center, width, slope, gate["batch_size"], rng)
        proposals += attempts
        # d E[u] / d slope = -Var(u). Use the variance of a uniform window
        # as the scale for the diminishing-gain root update.
        slope += 12 * math.fsum(samples) / len(samples) / batch
    return slope, proposals


def exponential_integral(exponent):
    if abs(exponent) < 1e-5:
        return 1 + exponent / 2 + exponent**2 / 6 + exponent**3 / 24
    return (cmath.exp(exponent) - 1) / exponent


def piecewise_phase(slopes, width):
    boundary = 0.0
    terms = []
    masses = []
    for index, slope in enumerate(slopes):
        scale = math.exp(boundary)
        terms.append((scale * cmath.exp(1j * index * width)
                      * exponential_integral(slope + 1j * width)).real)
        masses.append(scale * exponential_integral(slope).real)
        boundary += slope
    return math.fsum(terms) / math.fsum(masses)


def simpson_weight(index, count):
    if index in (0, count):
        return 1
    return 4 if index % 2 else 2


def quartic_phase(slopes, width):
    # Fit d log rho / dz = linear*z + cubic*z**3, z = phase / cutoff.
    count = len(slopes)
    coordinates = [(index + 0.5) / count for index in range(count)]
    second = math.fsum(z**2 for z in coordinates)
    fourth = math.fsum(z**4 for z in coordinates)
    sixth = math.fsum(z**6 for z in coordinates)
    linear_rhs = count * math.fsum(z * slope for z, slope in zip(coordinates, slopes))
    cubic_rhs = count * math.fsum(z**3 * slope for z, slope in zip(coordinates, slopes))
    determinant = second * sixth - fourth**2
    linear = (linear_rhs * sixth - cubic_rhs * fourth) / determinant
    cubic = (cubic_rhs * second - linear_rhs * fourth) / determinant

    steps = 16 * count
    cutoff = width * count
    values = []
    for index in range(steps + 1):
        z = index / steps
        log_density = linear * z**2 / 2 + cubic * z**4 / 4
        values.append((log_density, math.cos(cutoff * z)))
    peak = max(log_density for log_density, _ in values)
    masses = [
        simpson_weight(index, steps) * math.exp(log_density - peak)
        for index, (log_density, _) in enumerate(values)
    ]
    return math.fsum(mass * cosine for mass, (_, cosine) in zip(masses, values)) / math.fsum(masses)


METHODS = (piecewise_phase, quartic_phase)


def evaluate(control, max_width, gate):
    cutoff = gate["tail_standard_deviations"] * math.sqrt(control.variance) + control.shift
    count = math.ceil(cutoff / max_width)
    width = cutoff / count
    centers = [(index + 0.5) * width for index in range(count)]
    oracle = [quadrature_slope(control, center, width) for center in centers]
    replications = {method.__name__: [] for method in METHODS}
    direct = []
    budgets = []
    for seed in gate["seeds"]:
        rng = random.Random(seed)
        sampled = [sample_slope(control, center, width, gate, rng) for center in centers]
        slopes, proposals = zip(*sampled)
        budget = sum(proposals)
        direct_rng = random.Random(seed ^ 0x972938)
        direct.append(math.fsum(math.cos(control.direct_draw(direct_rng))
                                for _ in range(budget)) / budget)
        budgets.append(budget)
        for method in METHODS:
            replications[method.__name__].append(method(slopes, width))
    return width, oracle, replications, direct, budgets


def relative_rmse(values, truth):
    return math.sqrt(math.fsum((value - truth)**2 for value in values) / len(values)) / abs(truth)


def main():
    gate = json.loads(Path(__file__).with_name("design_gate.json").read_text())
    controls = [PhaseControl(**case) for case in gate["cases"]]
    widths = gate["max_window_widths"]
    with orx_run.progress(phase="phase_benchmark", total=len(controls) * len(widths),
                          unit="cases and resolutions") as progress:
        oracle_passes = 0
        sample_passes = 0
        summary = {}
        for case_index, control in enumerate(controls):
            truth = control.truth
            oracle_gates = {method.__name__: True for method in METHODS}
            for width_index, max_width in enumerate(widths):
                width, oracle, replicates, direct, budgets = evaluate(control, max_width, gate)
                direct_error = relative_rmse(direct, truth)
                fine = width_index == len(widths) - 1
                for method in METHODS:
                    name = method.__name__
                    sample_error = relative_rmse(replicates[name], truth)
                    oracle_error = abs(method(oracle, width) - truth) / abs(truth)
                    gain = direct_error / sample_error
                    oracle_gates[name] &= oracle_error <= gate["max_relative_oracle_error"]
                    row = dict(case=control.name, method=name, width=width, truth=truth,
                               oracle_error=oracle_error, relative_rmse=sample_error, rmse_gain=gain)
                    progress.row("controls", **row)
                    if fine:
                        oracle_ok = oracle_gates[name]
                        passed = (oracle_ok and sample_error <= gate["max_relative_rmse"]
                                  and gain >= gate["min_direct_to_method_rmse"])
                        oracle_passes += oracle_ok
                        sample_passes += passed
                        summary[f"{control.name}/{name}"] = "PASS" if passed else "HOLD"
                    print(json.dumps({**row, "direct": direct, "replicates": replicates[name],
                                      "proposal_budgets": budgets}, allow_nan=False), flush=True)
                progress.step(case_index * len(widths) + width_index + 1,
                              sample_passes=sample_passes, oracle_passes=oracle_passes)
        print(json.dumps(summary, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
