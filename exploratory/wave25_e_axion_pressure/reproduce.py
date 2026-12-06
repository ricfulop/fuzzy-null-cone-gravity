"""Evaluate the background pressure of the exponential two-body decay spectrum."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def serialize(value):
    return json.dumps(value, allow_nan=False, indent=2, sort_keys=True) + "\n"


def check_handoff(path, result):
    if path.read_bytes() != serialize(result).encode("utf-8"):
        raise ValueError("handoff differs from deterministic replay")


def decay_spectrum(alpha, steps, endpoint):
    """Simpson weights in u, with x = u**6 and momentum x**alpha."""
    if steps <= 0 or steps % 2:
        raise ValueError("Simpson quadrature requires a positive even step count")
    step = endpoint**(1 / 6) / steps
    spectrum = []
    for n in range(1, steps + 1):
        u = n * step
        x = u**6
        coefficient = 1 if n == steps else (4 if n % 2 else 2)
        weight = coefficient * step / 3 * 6 * u**5 * math.exp(-x)
        spectrum.append((weight, x**alpha))
    return spectrum


def pressure_and_energy(q, spectrum):
    energy = trace = massless_energy = 0.0
    for weight, momentum in spectrum:
        daughter_energy = math.hypot(momentum, q)
        energy += weight * daughter_energy
        trace += weight * q**2 / daughter_energy
        massless_energy += weight * momentum
    return trace / energy, (energy - massless_energy) / energy


def pressure_cutoff(epsilon, spectrum, iterations):
    lo, hi = 0.0, 1.0
    if pressure_and_energy(hi, spectrum)[0] <= epsilon:
        raise ValueError("frozen cutoff bracket does not contain the root")
    for _ in range(iterations):
        mid = (lo + hi) / 2
        deficit, _ = pressure_and_energy(mid, spectrum)
        if deficit > epsilon:
            hi = mid
        else:
            lo = mid
    return (hi + lo) / 2


def progress(**values):
    prefix = bytes((111, 114, 120)).decode()
    print(f"::{prefix}:: " + json.dumps(values, allow_nan=False), flush=True)


def replay(design, report=None):
    rows = []
    coarse, fine = design["steps"]
    early, late = design["decay_time_endpoints"]
    epsilons = design["max_one_minus_three_w"]
    total = len(design["backgrounds"]) * len(epsilons)
    for label, (numerator, denominator) in design["backgrounds"].items():
        alpha = numerator / denominator
        short = decay_spectrum(alpha, fine, early)
        low = decay_spectrum(alpha, coarse, late)
        high = decay_spectrum(alpha, fine, late)
        for epsilon in epsilons:
            interval = design["bisection_steps"]
            cutoff = pressure_cutoff(epsilon, high, interval)
            lower_resolution = pressure_cutoff(epsilon, low, interval)
            shorter = pressure_cutoff(epsilon, short, interval)
            mono = math.sqrt(epsilon / (1 - epsilon))
            _, energy_correction = pressure_and_energy(cutoff, high)
            rows.append({
                "background": label,
                "pressure_deficit_cut": epsilon,
                "spectral_mass_to_momentum_cut": cutoff,
                "single_momentum_cut": mono,
                "spectral_over_single_momentum_cut": cutoff / mono,
                "relative_energy_correction_at_cut": energy_correction,
                "cut_disagreement_step": abs(cutoff - lower_resolution),
                "cut_disagreement_tail": abs(cutoff - shorter),
            })
            if report:
                report(phase="integrate", step=len(rows), of=total, unit="cuts")
    worst = max(max(row["cut_disagreement_step"], row["cut_disagreement_tail"]) for row in rows)
    if worst >= design["maximum_cutoff_disagreement"]:
        raise ValueError("cutoff convergence gate failed")
    return {
        "schema": design["schema"],
        "scope": design["scope"],
        "rows": rows,
        "rows_count": len(rows),
        "max_cutoff_disagreement": worst,
        "largest_single_momentum_relative_bias": max(
            abs(row["spectral_over_single_momentum_cut"] - 1) for row in rows
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--tracked", action="store_true")
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    design = json.loads((HERE / "design_gate.json").read_text())
    if args.tracked:
        progress(phase="checks", step=0, of=1, unit="suite")
        subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
            check=True,
            cwd=HERE,
        )
        progress(phase="checks", step=1, of=1, unit="suite")
        progress(phase="integrate", step=0, of=4, unit="cuts")
    payload = replay(design, progress if args.tracked else None)
    if args.tracked:
        progress(phase="export", step=0, of=1, unit="handoff")
        path = HERE / "handoff.json"
        path.write_text(serialize(payload), encoding="utf-8")
        check_handoff(path, payload)
        progress(phase="export", step=1, of=1, unit="handoff", m={
            name: payload[name]
            for name in ("max_cutoff_disagreement", "largest_single_momentum_relative_bias", "rows_count")
        })
    if args.check:
        check_handoff(args.check, payload)
        print("handoff matches deterministic replay")
    else:
        print(serialize(payload), end="")


if __name__ == "__main__":
    main()
