"""Synthetic coverage calibration for a complex reweighted covariance."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PHASES = np.array([1, -1, 1j, -1j])
QUADRUPOLES = np.array([0, .5, .5j, -.5])


def design():
    return json.loads((HERE / "design_gate.json").read_text())


def state_moments():
    return np.stack([
        PHASES, PHASES * QUADRUPOLES, PHASES * QUADRUPOLES.conj(),
        PHASES * np.abs(QUADRUPOLES)**2,
    ], axis=-1)


def exact_truth(phase_mean):
    z = Fraction(phase_mean)
    b = Fraction(3, 8) - z / 2
    c = Fraction(1, 8)
    return -b / (4 * z) - (b*b - 2*c*c) / (4*z*z), b*c / (2*z*z)


def connected(moment_totals):
    d, u_plus, u_minus, m = np.moveaxis(moment_totals, -1, 0)
    resolved = np.abs(d) > 1e-13
    safe = np.where(resolved, d, 1)
    return np.where(resolved, m / safe - (u_plus / safe) * (u_minus / safe), np.nan)


def sample_batch(rng, case, batch_size, sample_count):
    z = float(Fraction(case["phase_mean"]))
    probabilities = [3/8 + z/2, 3/8 - z/2, 1/8, 1/8]
    shape = batch_size, sample_count
    redraw = rng.choice(4, size=shape, p=probabilities)
    refresh = rng.random(shape) < case["reset_probability"]
    refresh[:, 0] = True
    last_refresh = np.maximum.accumulate(
        np.where(refresh, np.arange(sample_count), 0), axis=1
    )
    return np.take_along_axis(redraw, last_refresh, axis=1)


def block_diagnostics(moments, block_size, truth, multiplier, floor):
    records, length, width = moments.shape
    block_count = length // block_size
    blocks = moments.reshape(records, block_count, block_size, width).sum(axis=2)
    full = blocks.sum(axis=1)
    estimate = connected(full)
    deleted = connected(full[:, None, :] - blocks)
    factor = (block_count - 1) / block_count
    real_se = np.sqrt(factor * ((deleted.real - deleted.real.mean(axis=1, keepdims=True))**2).sum(axis=1))
    imag_se = np.sqrt(factor * ((deleted.imag - deleted.imag.mean(axis=1, keepdims=True))**2).sum(axis=1))
    phase_deleted = (full[:, None, 0] - blocks[:, :, 0]) / (length - block_size)
    phase_residuals = phase_deleted - phase_deleted.mean(axis=1, keepdims=True)
    phase_se = np.sqrt(factor * (np.abs(phase_residuals)**2).sum(axis=1))
    phase_pass = np.abs(full[:, 0] / length) > floor * phase_se
    usable = np.isfinite(real_se) & np.isfinite(imag_se) & np.isfinite(estimate)
    return np.array([
        (usable & (np.abs(estimate.real - float(truth[0])) <= multiplier * real_se)).sum(),
        (usable & (np.abs(estimate.imag - float(truth[1])) <= multiplier * imag_se)).sum(),
        (~(phase_pass & usable)).sum(),
        (~usable).sum(),
    ])


def simulate(case, config, rng):
    truth = exact_truth(case["phase_mean"])
    counts = np.zeros((len(config["block_sizes"]), 4), dtype=int)
    for start in range(0, config["replicates"], config["batch_size"]):
        batch_size = min(config["batch_size"], config["replicates"] - start)
        states = sample_batch(rng, case, batch_size, config["samples_per_replicate"])
        moments = state_moments()[states]
        for index, size in enumerate(config["block_sizes"]):
            counts[index] += block_diagnostics(
                moments, size, truth, config["normal_multiplier"], config["phase_snr_floor"]
            )
    return {
        "id": case["id"],
        "truth": [str(part) for part in truth],
        "replicates": config["replicates"],
        "block_results": [
            dict(zip(("block_size", "cover_real", "cover_imag", "phase_hold", "undefined"),
                     (size, *map(int, row)), strict=True))
            for size, row in zip(config["block_sizes"], counts, strict=True)
        ],
    }


def summarize(rows, gate):
    iid, sticky, weak = rows
    iid_naive = iid["block_results"][0]
    sticky_naive, sticky_block = sticky["block_results"]
    weak_block = weak["block_results"][1]
    iid_min = min(iid_naive["cover_real"], iid_naive["cover_imag"]) / iid["replicates"]
    sticky_min = min(sticky_block["cover_real"], sticky_block["cover_imag"]) / sticky["replicates"]
    gain = min(sticky_block[axis] - sticky_naive[axis] for axis in ("cover_real", "cover_imag")) / sticky["replicates"]
    sticky_hold = sticky_block["phase_hold"] / sticky["replicates"]
    weak_hold = weak_block["phase_hold"] / weak["replicates"]
    passed = (
        iid_min >= gate["iid_min_coverage"]
        and sticky_min >= gate["sticky_block_min_coverage"]
        and gain >= gate["sticky_min_coverage_gain"]
        and sticky_hold <= gate["sticky_max_phase_hold"]
        and weak_hold >= gate["weak_min_phase_hold"]
    )
    return {
        "verdict": "SYNTHETIC-PASS" if passed else "SYNTHETIC-HOLD",
        "iid_min_coverage": iid_min,
        "sticky_block_min_coverage": sticky_min,
        "sticky_min_coverage_gain": gain,
        "sticky_phase_hold": sticky_hold,
        "weak_phase_hold": weak_hold,
        "ikkt_samples": 0,
    }


def serialize(value):
    return json.dumps(value, allow_nan=False, sort_keys=True)


def verify_handoff(candidate, replayed):
    if serialize(candidate) != serialize(replayed):
        raise ValueError("handoff disagrees with exact replay")


def progress(report):
    sentinel = "::" + "".join(map(chr, (111, 114, 120))) + "::"
    print(sentinel, serialize(report), flush=True)


def main():
    config = design()
    rng = np.random.default_rng(config["seed"])
    rows = []
    progress({"phase": "calibrate", "step": 0, "of": 3, "unit": "cases"})
    for case in config["cases"]:
        rows.append(simulate(case, config, rng))
        progress({"phase": "calibrate", "step": len(rows), "of": 3, "unit": "cases"})
    summary = summarize(rows, config["gate"])
    progress({"m": {k: v for k, v in summary.items() if k != "verdict"}})
    print("HANDOFF", serialize({"cases": rows, "summary": summary}), flush=True)


if __name__ == "__main__":
    main()
