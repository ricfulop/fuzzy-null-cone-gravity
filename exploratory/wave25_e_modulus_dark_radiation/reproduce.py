"""Replay the continuous modulus-decay branching corridor."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def reject_constant(value):
    raise ValueError(f"invalid JSON value: {value}")


def serialize(value):
    return json.dumps(value, allow_nan=False, indent=2, sort_keys=True) + "\n"


def verify_handoff(path, expected):
    if path.read_bytes() != serialize(expected).encode("utf-8"):
        raise ValueError("handoff differs from deterministic replay")


def integrate(hubble_over_width, initial_visible, steps_per_time, checkpoints):
    """Return the injected comoving radiation W at each time checkpoint."""
    prefactor = 2 * hubble_over_width / math.sqrt(1 + initial_visible)
    step = 1 / steps_per_time

    def rates(time, square_scale, radiation):
        decay_source = math.exp(-time) * math.sqrt(square_scale)
        return prefactor * math.sqrt(decay_source + initial_visible + radiation), decay_source

    square_scale = 1.0
    radiation = 0.0
    completed = 0
    result = []
    for checkpoint in checkpoints:
        target = checkpoint * steps_per_time
        for index in range(completed, target):
            time = index * step
            a1, w1 = rates(time, square_scale, radiation)
            a2, w2 = rates(time + step / 2, square_scale + step * a1 / 2, radiation + step * w1 / 2)
            a3, w3 = rates(time + step / 2, square_scale + step * a2 / 2, radiation + step * w2 / 2)
            a4, w4 = rates(time + step, square_scale + step * a3, radiation + step * w3)
            square_scale += (step / 6) * (a1 + 2 * a2 + 2 * a3 + a4)
            radiation += (step / 6) * (w1 + 2 * w2 + 2 * w3 + w4)
        result.append(radiation)
        completed = target
    return result


def branching_cutoff(limit, g_neutrino, g_decay, initial_visible, injected):
    entropy_factor = (43 / 7) * (g_neutrino / g_decay) ** (1 / 3)
    pure_cutoff = limit / (entropy_factor + limit)
    injected_fraction = injected / (initial_visible + injected)
    return pure_cutoff / injected_fraction, pure_cutoff


def progress(**payload):
    print("::" + bytes((111, 114, 120)).decode() + ":: " + json.dumps(payload, allow_nan=False), flush=True)


def replay(design, report=None):
    cases = list(product(
        design["initial_hubble_over_decay_width"],
        design["initial_visible_over_modulus_energy"],
    ))
    coarse, fine = design["time_steps_per_decay_time"]
    checkpoints = design["checkpoints_in_decay_times"]
    limit = design["delta_neff_ceiling"]
    g_neutrino = design["g_neutrino_decoupling"]
    rows = []
    for index, (hubble, visible) in enumerate(cases, start=1):
        _, coarse_last = integrate(hubble, visible, coarse, checkpoints)
        fine_early, fine_last = integrate(hubble, visible, fine, checkpoints)
        for g in design["g_decay"]:
            final, pure = branching_cutoff(limit, g_neutrino, g, visible, fine_last)
            low_res, _ = branching_cutoff(limit, g_neutrino, g, visible, coarse_last)
            early, _ = branching_cutoff(limit, g_neutrino, g, visible, fine_early)
            row = {
                "hubble_over_decay_width": hubble,
                "initial_visible_over_modulus": visible,
                "g_decay": g,
                "final_injected_comoving_radiation": fine_last,
                "pure_modulus_branching_cut": pure,
                "continuous_decay_branching_cut": final,
                "relaxation_factor": final / pure,
                "branching_step_disagreement": abs(final - low_res),
                "branching_tail_disagreement": abs(final - early),
            }
            rows.append(row)
        if report:
            report(phase="integrate", step=index, of=len(cases), unit="histories", m={
                "max_relaxation": max(row["relaxation_factor"] for row in rows),
                "initial_visible_ratio": visible,
            })
    worst_step = max(row["branching_step_disagreement"] for row in rows)
    worst_tail = max(row["branching_tail_disagreement"] for row in rows)
    if max(worst_step, worst_tail) >= design["max_abs_branching_disagreement"]:
        raise ValueError("Numerical convergence gate failed")
    materially_shifted = sum(row["relaxation_factor"] > design["material_shift_factor"] for row in rows)
    return {
        "schema": design["schema"],
        "scope": design["scope"],
        "gate_5": design["gate_5"],
        "likelihood_source": design["likelihood_source"],
        "histories": len(cases),
        "rows_count": len(rows),
        "materially_shifted_rows": materially_shifted,
        "max_relaxation": max(row["relaxation_factor"] for row in rows),
        "max_branching_step_disagreement": worst_step,
        "max_branching_tail_disagreement": worst_tail,
        "rows": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--tracked", action="store_true")
    mode.add_argument("--check", type=Path, help="Check one prior handoff against the replay.")
    args = parser.parse_args()
    design = json.loads((HERE / "design_gate.json").read_text(), parse_constant=reject_constant)
    if args.tracked:
        progress(phase="checks", step=0, of=1, unit="suite")
        subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
            cwd=HERE,
            check=True,
        )
        progress(phase="checks", step=1, of=1, unit="suite")
        progress(phase="integrate", step=0, of=12, unit="histories")
    result = replay(design, report=progress if args.tracked else None)
    if args.tracked:
        progress(phase="export", step=0, of=1, unit="handoff")
        out = HERE / "handoff.json"
        out.write_text(serialize(result), encoding="utf-8")
        verify_handoff(out, result)
        progress(phase="export", step=1, of=1, unit="handoff", m={
            key: result[key]
            for key in ("max_relaxation", "materially_shifted_rows", "max_branching_step_disagreement", "max_branching_tail_disagreement")
        })
        print(serialize(result), end="")
    elif args.check:
        verify_handoff(args.check, result)
        print("handoff matches deterministic replay")
    else:
        print(serialize(result), end="")


if __name__ == "__main__":
    main()
