#!/usr/bin/env python3
"""N = 5 kernel pre-flight for the Wave 25 D-sub SU(5) pilot.

Gate: pilot/design_gate.json, committed before this script was first run. No sampling.

Compares the vendored Track 24I kernel (vendor/kernel/model.py) with its independent
dense reference (vendor/kernel/reference.py) at three frozen configurations. It also runs
the reversal check, the continuity check along a 2-step leapfrog path, and the negative
control, which deletes the gamma-bar-10 term. The same protocol at N = 4 is a sanity
row only. Writes preflight_n5.json as strict RFC 8259 JSON (allow_nan=False).
"""
import hashlib
import json
import math
import os
import platform
import sys
import time

import numpy as np
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "vendor"))

from kernel.model import Model, verlet  # noqa: E402  (vendored and pinned, see design_gate.json)
from kernel.reference import DenseReference  # noqa: E402

SEED = 52001
TOLERANCE = {"relative_force": 2e-6, "action_abs": 2e-9, "logabs_abs": 2e-9,
             "phase_abs": 2e-9, "reverse_relative": 2e-9}
REVERSAL_STEP = 0.012   # the step the 24I kernel checks use for their reversal
SUBSTEPS = 32           # per drift segment, as in the 24I continuity check
PHASE_JUMP_LIMIT = math.pi / 2


def relative(a, b):
    return float(np.linalg.norm(a - b) / max(1.0, np.linalg.norm(b)))


def configurations(rng, model, n):
    """Three frozen configurations: generic, Cartan-shifted and near the anchor."""
    out = []
    for index in range(3):
        x = rng.normal(0, 0.45, (10, model.d))
        if index == 1:
            x = x * 0.35
            x[:, -(n - 1):] += rng.normal(0, 0.8, (10, n - 1))
        if index == 2:
            x = model.reference + x * 0.23
        out.append(x)
    return out


def compare(model, ref, x):
    """The five direct checks of the vendored kernel against the dense reference."""
    state = model.evaluate(x)
    action_ref, logabs_ref, phase_ref, grad_ref = ref.evaluate(x)
    return {
        "relative_force": relative(state[1], grad_ref),
        "action_abs": float(abs(state[3] - action_ref)),
        "logabs_abs": float(abs(state[4] - logabs_ref)),
        "phase_abs": float(abs(model.phase(state[2]) - phase_ref)),
    }


def reversal_and_continuity(model, x, rng):
    state = model.evaluate(x)
    p = rng.standard_normal(x.shape)
    trace = []
    trial, q, trial_state = verlet(model, x, p, state, REVERSAL_STEP, 2, trace)
    back, _, _ = verlet(model, trial, -q, trial_state, REVERSAL_STEP, 2)
    trajectory = [x, *(point for point, _ in trace)]
    phases = []
    for left, right in zip(trajectory[:-1], trajectory[1:]):
        for alpha in np.arange(SUBSTEPS) / SUBSTEPS:
            point = left + alpha * (right - left)
            phases.append(model.phase(model.matrix(model.adjoint(point))))
    phases.append(model.phase(trial_state[2]))
    phases = np.array(phases)
    increments = np.angle(phases[1:] * phases[:-1].conj())
    return {"reverse_relative": relative(back, x),
            "max_phase_increment": float(np.max(np.abs(increments)))}


def passes(row):
    ok = all(row[key] <= TOLERANCE[key] for key in TOLERANCE)
    return bool(ok and row["max_phase_increment"] < PHASE_JUMP_LIMIT)


def run_protocol(n, rng):
    model = Model(n)
    ref = DenseReference(model.basis, model.reference)
    mutation = Model(n, drop_last=True)
    rows = []
    for index, x in enumerate(configurations(rng, model, n)):
        row = compare(model, ref, x)
        row.update(reversal_and_continuity(model, x, rng))
        negative = compare(mutation, ref, x)
        row["negative_control_max_direct_error"] = max(negative.values())
        row["negative_control_fails"] = any(negative[k] > TOLERANCE[k] for k in TOLERANCE)
        row["config_index"] = index
        row["passes"] = passes(row)
        rows.append(row)
    return {"N": n, "d": model.d, "fermion_matrix_size": 16 * model.d, "rows": rows,
            "all_pass": all(r["passes"] for r in rows),
            "negative_control_fails_on_every_config": all(r["negative_control_fails"] for r in rows)}


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    started_cpu, started_wall = time.process_time(), time.time()
    load1 = os.getloadavg()[0]
    rng = np.random.default_rng(SEED)
    n5 = run_protocol(5, rng)
    rng_sanity = np.random.default_rng(SEED + 1)
    n4 = run_protocol(4, rng_sanity)
    verdict = ("PREFLIGHT-PASS" if n5["all_pass"] and n5["negative_control_fails_on_every_config"]
               else "PREFLIGHT-FAIL")
    output = {
        "gate": "pilot/design_gate.json",
        "verdict": verdict,
        "N5": n5,
        "sanity_N4": n4,
        "tolerance": TOLERANCE,
        "phase_jump_limit": PHASE_JUMP_LIMIT,
        "seed": SEED,
        "vendored_sha256": {name: sha256(os.path.join(HERE, "vendor", name))
                            for name in ("kernel/model.py", "kernel/reference.py")},
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__, "platform": platform.platform(),
                        "load1_at_start": load1},
        "cpu_seconds": time.process_time() - started_cpu,
        "wall_seconds": time.time() - started_wall,
    }
    with open(os.path.join(HERE, "preflight_n5.json"), "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"verdict": verdict, "N5_all_pass": n5["all_pass"],
                      "negative_control": n5["negative_control_fails_on_every_config"],
                      "N4_sanity_all_pass": n4["all_pass"]}, sort_keys=True))


if __name__ == "__main__":
    main()
