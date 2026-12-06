"""Recover two-shell response bounds from scalar torque-fit summaries."""

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path


FOLDER = Path(__file__).resolve().parent
GATE = FOLDER / "design_gate.json"
HANDOFF = FOLDER / "handoff.json"


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def verify_handoff(path, expected):
    if path.read_text(encoding="utf-8") != canonical(expected) + "\n":
        raise ValueError("handoff differs from replay")


def envelope(null_chi2, alpha, summaries, threshold):
    """Return sharp extrema and the omitted response budget for two shells."""
    if len(summaries) != 2:
        raise ValueError("the envelope requires exactly two shell summaries")
    if any(type(value) not in (int, float) or not math.isfinite(value)
           for value in (null_chi2, alpha, threshold)):
        raise ValueError("null chi-squared, strength and threshold must be finite numbers")
    if null_chi2 <= 0 or threshold < 0:
        raise ValueError("null chi-squared must be positive and threshold nonnegative")
    residual_norm = math.sqrt(null_chi2)
    parallel = 0.0
    perpendicular = []
    for fitted_alpha, sigma in summaries:
        if any(type(value) not in (int, float) or not math.isfinite(value)
               for value in (fitted_alpha, sigma)):
            raise ValueError("shell fitted strength and sigma must be finite numbers")
        if sigma <= 0:
            raise ValueError("shell sigma must be strictly positive")
        length = alpha / sigma
        cosine = fitted_alpha / (sigma * residual_norm)
        if abs(cosine) > 1:
            raise ValueError("summary violates Cauchy–Schwarz")
        parallel += length * cosine
        perpendicular.append(abs(length) * math.sqrt(1 - cosine**2))
    center = parallel**2 - 2 * residual_norm * parallel
    shortest = abs(perpendicular[0] - perpendicular[1])
    longest = sum(perpendicular)
    lower, upper = center + shortest**2, center + longest**2
    budget = max(0.0, math.sqrt(null_chi2 + lower) - math.sqrt(null_chi2 + threshold))
    return lower, upper, budget


def consistency(row, gate):
    _, fitted, sigma, chi2_min = row
    relative = gate["relative_rounding_guard_alpha_and_sigma"]
    absolute = gate["absolute_rounding_guard_chi2_difference"]
    drop = gate["null_chi2"] - chi2_min
    norm = abs(fitted) / sigma
    prediction_low = (norm * (1 - relative) / (1 + relative)) ** 2
    prediction_high = (norm * (1 + relative) / (1 - relative)) ** 2
    return {
        "tabulated_drop": round(drop, 9),
        "common_gaussian_drop": round(norm**2, 9),
        "consistent_after_rounding_guard": (
            prediction_low <= drop + absolute and drop - absolute <= prediction_high
        ),
    }


def progress(phase, step, total, **metrics):
    marker = "::" + "".join(map(chr, (111, 114, 120))) + "::"
    payload = {"phase": phase, "step": step, "of": total}
    if metrics:
        payload["m"] = metrics
    print(marker, canonical(payload), flush=True)


def build(gate, on_row=None):
    rows = {row[0]: row for row in gate["summary_rows"]}
    threshold = gate["diagnostic_delta_chi2"]
    numerator, denominator = gate["strength_per_shell"]
    results = []
    for radius, half_radius in gate["radius_pairs_um"]:
        if radius != 2 * half_radius:
            raise ValueError("wrong range for the second KK shell")
        pair = (rows[radius], rows[half_radius])
        lower, upper, budget = envelope(
            gate["null_chi2"], numerator / denominator, [row[1:3] for row in pair], threshold
        )
        two_checks = [consistency(row, gate) for row in pair]
        row = {
            "radius_um": radius,
            "delta_chi2_lower": round(lower, 9),
            "delta_chi2_upper": round(upper, 9),
            "idealized_omission_norm_budget": round(budget, 9),
            "idealized_threshold_cleared": lower > threshold,
            "marginal_consistency": two_checks,
            "laboratory_exclusion": False,
        }
        results.append(row)
        if on_row is not None:
            on_row(len(results), row)
    return {
        "design_sha256": hashlib.sha256(GATE.read_bytes()).hexdigest(),
        "diagnostic_delta_chi2": threshold,
        "pairs": results,
        "vacuum_level_gate5_credit": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracked", action="store_true")
    args = parser.parse_args()
    if args.tracked:
        progress("checks", 0, 1)
        subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=FOLDER,
            check=True,
        )
        progress("checks", 1, 1)
    gate = json.loads(GATE.read_text(encoding="utf-8"))
    callback = None
    if args.tracked:
        total = len(gate["radius_pairs_um"])
        progress("evaluate", 0, total)

        def callback(step, row):
            progress(
                "evaluate", step, total, radius_um=row["radius_um"],
                delta_chi2_lower=row["delta_chi2_lower"],
                omission_budget=row["idealized_omission_norm_budget"],
            )

    result = build(gate, callback)
    if args.tracked:
        progress("export", 0, 1)
        HANDOFF.write_text(canonical(result) + "\n", encoding="utf-8")
        verify_handoff(HANDOFF, result)
    print("HANDOFF", canonical(result), flush=True)
    if args.tracked:
        progress("export", 1, 1)


if __name__ == "__main__":
    main()
