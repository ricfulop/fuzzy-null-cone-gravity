"""Paired, held-out contour pilot. No sampling on the deformed weight."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
from time import process_time

import numpy as np

from contour import Contour, Integrand
from sample_io import read as read_samples


def uniform_ball(rng, shape, radius):
    direction = rng.standard_normal(shape)
    return direction * (radius * rng.random() ** (1 / direction.size) / np.linalg.norm(direction))


def volume_rows(rng, temporal, count):
    return np.stack([np.concatenate((uniform_ball(rng, 15, np.sqrt(4*temporal)),
                                     uniform_ball(rng, 135, 2)))
                     for _ in range(count)])


def estimates(weights, obs, block):
    n = len(weights)
    partition_and_obs = weights[:, None] * obs
    sums = partition_and_obs.sum(axis=0)
    abs_sum = abs(weights).sum()
    total_blocks = n // block
    leave = sums - partition_and_obs.reshape(total_blocks, block, -1).sum(axis=1)
    abs_leave = abs_sum - abs(weights).reshape(total_blocks, block).sum(axis=1)
    ratios = sums[1:] / sums[0]
    leave_ratios = leave[:, 1:] / leave[:, :1]
    phase = abs(sums[0]) / abs_sum
    phase_leave = abs(leave[:, 0]) / abs_leave

    def se(x):
        return np.sqrt((1-1/total_blocks) * np.sum(abs(x-x.mean(axis=0))**2, axis=0))

    denom_se = se(leave[:, 0] / (n-block))
    return dict(phase=phase, phase_se=se(phase_leave), snr=abs(sums[0]/n) / denom_se if denom_se > abs_sum/n*1e-14 else None,
                max_weight_fraction=max(abs(weights)) / abs_sum, ess=abs_sum**2 / (abs(weights)**2).sum(),
                partition=[float(sums[0].real/n), float(sums[0].imag/n)],
                ratios=[[float(r.real), float(r.imag)] for r in ratios],
                ratios_se=se(leave_ratios).tolist()), phase_leave, leave/(n-block), leave_ratios


def paired(test_real, test_new, block):
    a, la, pa, oa = estimates(*test_real, block)
    b, lb, pb, ob = estimates(*test_new, block)

    def se(x):
        return np.sqrt((1-1/len(x)) * np.sum(abs(x-x.mean(axis=0))**2, axis=0))

    def z(delta, err):
        if err == 0:
            return 0.0 if delta == 0 else None
        return float(delta / err)

    phase_gain = b["phase"] - a["phase"]
    # The signed integral itself (common normalization), plus the ratios.
    p_delta = complex(*b["partition"]) - complex(*a["partition"])
    obs_deltas = np.array([complex(*v) for v in b["ratios"]]) - np.array([complex(*v) for v in a["ratios"]])
    return dict(real=a, deformed=b, phase_gain=phase_gain, phase_gain_z=z(phase_gain, se(lb-la)),
                snr_ratio=b["snr"] / a["snr"] if b["snr"] is not None and a["snr"] else None,
                blocks=len(la), block_size=block,
                paired_partition_abs_change=abs(p_delta), partition_change_se=se(pb[:, 0]-pa[:, 0]),
                partition_change_z=z(abs(p_delta), se(pb[:, 0]-pa[:, 0])),
                paired_obs_change=abs(obs_deltas).tolist(), paired_obs_change_se=se(ob-oa).tolist(),
                obs_change_z=[z(a, b) for a, b in zip(abs(obs_deltas), se(ob-oa))])


def run(n, temporal=None, draw_index=None):
    lorentzian = temporal is not None
    integrand = Integrand(n, lorentzian)
    rng = np.random.default_rng(np.random.SeedSequence([260206, n, int(100 * (temporal or 0))]))
    if lorentzian:
        train = volume_rows(rng, temporal, 64)
        test_rng = np.random.default_rng(np.random.SeedSequence([262, n, draw_index]))
        test = volume_rows(test_rng, temporal, 128)
        block = 1
        rad = (.999 * np.sqrt(n*temporal), .999 * np.sqrt(n))
        counts = None
        train_source = "64 independent volume draws"
    else:
        samples, counts = read_samples(f"su{n}_samples.npz")
        x = samples.reshape(2, 512, -1)
        counts = counts.tolist()
        train = x[:, :128:4].reshape(64, -1)
        # Discard 64 retained rows between tuning and testing within each chain.
        test = x[:, 192:].reshape(640, -1)
        block = 80
        rad = (1.25 * float(np.quantile(np.linalg.norm(train, axis=1), .9)),)
        train_source = "32 thinned tuning rows per continuation, then a lag of at least 64 retained rows"

    feature = rng.standard_normal(train.shape[1])
    feature /= np.linalg.norm(feature)
    chart = Contour(rad, n*n-1, train.shape[1]-1, feature, (0., 0.))

    def evaluate(rows, candidate, reference=None):
        evaluated = []
        for i, x in enumerate(rows):
            z, j = candidate.map(x)
            if reference is not None and j == 0 and z[candidate.axis].imag == 0:
                evaluated.append(reference[i])
            else:
                log_abs, phase, obs = integrand.eval(z if any(candidate.theta) else x)
                evaluated.append((log_abs + j.real, phase * np.exp(1j*j.imag), obs))
        return evaluated

    def scale(rows, normalization):
        w = np.array([np.exp(logabs - logq) * phase for (logabs, phase, _), logq in
                      zip(rows, normalization)])
        return w, np.stack([row[2] for row in rows])

    train0 = evaluate(train, chart)
    norm = np.full(len(train), max(row[0] for row in train0)) if lorentzian else [r[0] for r in train0]
    ranking = []
    for theta in [(0., 0.), (.2, 0.), (-.2, 0.), (.5, 0.), (-.5, 0.), (0., .15),
                  (0., -.15), (0., .35), (0., -.35), (.2, .15), (-.2, -.15)]:
        sample = evaluate(train, replace(chart, theta=theta), train0)
        weights, _ = scale(sample, norm)
        ranking.append(dict(theta=theta, phase=float(abs(weights.sum()) / abs(weights).sum())))
    selected = max(ranking, key=lambda row: row["phase"])
    learned = replace(chart, theta=selected["theta"])
    base = evaluate(test, chart)
    alt = evaluate(test, learned, base)
    norm = np.full(len(test), max(r[0] for r in base)) if lorentzian else [r[0] for r in base]
    rest = paired(scale(base, norm), scale(alt, norm), block)
    if not lorentzian:
        control = replace(chart, theta=(.2, .15))
        active = evaluate(test, control, base)
        rest["active_control"] = paired(scale(base, norm), scale(active, norm), block)
        rest["active_control"]["changed_rows"] = sum(a is not b for a, b in zip(base, active))
        if n == 3:
            signs = np.sign(np.array([r[1].real for r in base]).reshape(2, -1))
            rest["sign_flips_by_start"] = np.count_nonzero(np.diff(signs), axis=1).tolist()
        rest["by_start"] = [
            paired(scale(base[i:i+320], norm[i:i+320]), scale(alt[i:i+320], norm[i:i+320]), block)
            for i in (0, 320)
        ]
    rest.update(n=n, temporal_cutoff=temporal, spatial_cutoff=1. if lorentzian else None,
                rows=len(test), training_rows=len(train), train_source=train_source, ranking=ranking,
                selected=selected, radii=rad, chain_counts=counts,
                changed_rows=sum(b is not a for a, b in zip(base, alt)))
    return rest, chart, learned, test, integrand


def timing(chart, learned, test, integrand):
    from dataclasses import replace

    # Benchmark a nonzero map even if the trained winner is the identity.
    probe = replace(learned, theta=(.2, .15))
    totals = []
    for repeat in range(5):
        row = []
        for active in (0, 1, 2):
            loops = 100_000 if active == 2 else 30
            points = test[:32]
            start = process_time()
            for index in range(loops):
                x = points[index % len(points)]
                if active == 0:
                    integrand.eval(x)
                elif active == 1:
                    z, log_j = probe.map(x)
                    v, phase, _ = integrand.eval(z)
                    _ = (v + log_j.real, phase*np.exp(1j*log_j.imag))
                else:
                    probe.map(x)
            row.append((process_time()-start)/loops)
        totals.append(row)
    a, b, c = np.median(totals, axis=0)
    return dict(per_eval_real_s=a, per_eval_complex_with_map_s=b, per_map_and_logdet_s=c,
                map_over_reference=c/a, combined_ratio=b/a, cpu_trial_seconds=totals)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["euclidean", "lorentzian"])
    parser.add_argument("sizes", nargs="*", type=int)
    args = parser.parse_args()
    matrix = ([(n,) for n in (args.sizes or (3, 4, 5))] if args.mode == "euclidean"
              else [(4, .5, 0), (4, 1., 1), (4, 1.25, 2)])
    for config in matrix:
        result, chart, learned, samples, integrand = run(*config)
        result["timing"] = timing(chart, learned, samples, integrand)
        name = f"euclidean_su{config[0]}" if len(config) == 1 else f"lorentzian_su4_cutoff_{config[1]:g}".replace(".", "p")
        Path(f"{name}.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(name, result["selected"], result["real"]["snr"], result["deformed"]["snr"], flush=True)


if __name__ == "__main__":
    main()
