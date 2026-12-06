"""Fixed geometry cross-checks, independent phase and force, and timing."""
import time

import numpy as np

from kernel.model import Model, verlet, weyl
from kernel.reference import DenseReference
from shape_diagnostics import rows
from storage import DESIGN, ROOT, dump, wait_for_load


def relative(a, b):
    return np.linalg.norm(a - b) / max(1., np.linalg.norm(b))


def run():
    begin = time.process_time()
    load = wait_for_load()
    rng = np.random.default_rng(DESIGN["kernel"]["seed"])
    output = {}
    for n in (2, 3, 4):
        model = Model(n)
        ref = DenseReference(model.basis, model.reference)
        mutation = Model(n, drop_last=True)
        cases = []
        for index in range(DESIGN["kernel"]["checks_per_N"]):
            x = rng.normal(0, .45, (10, model.d))
            if index == 1:
                x *= .35
                x[:, -(n - 1):] += rng.normal(0, .8, (10, n - 1))
            if index == 2:
                x = model.reference + x * .23
            state = model.evaluate(x)
            action, logabs, phase, grad = ref.evaluate(x)
            p = rng.standard_normal(x.shape)
            h = .012
            dense_trace = []
            trial, q, trial_state = verlet(model, x, p, state, h, 2, dense_trace)
            back, back_p, _ = verlet(model, trial, -q, trial_state, h, 2)
            trajectory = [x, *(point for point, _ in dense_trace)]
            phases, alt_phases = [], []
            for left, right in zip(trajectory[:-1], trajectory[1:]):
                for alpha in np.arange(32) / 32:
                    point = left + alpha * (right - left)
                    phases.append(model.phase(model.matrix(model.adjoint(point))))
                    alt_phases.append(ref.evaluate(point, force=False)[2])
            phases.append(model.phase(trial_state[2]))
            alt_phases.append(ref.evaluate(trial, force=False)[2])
            phases, alt_phases = np.array(phases), np.array(alt_phases)
            increments = np.angle(phases[1:] * phases[:-1].conj())
            alt_increments = np.angle(alt_phases[1:] * alt_phases[:-1].conj())
            direction = p / np.linalg.norm(p)
            eps = 1e-5
            plus = ref.evaluate(x + eps * direction, force=False)
            minus = ref.evaluate(x - eps * direction, force=False)
            fd = ((plus[0] - plus[1]) - (minus[0] - minus[1])) / (2 * eps)
            dmatrix = model.matrix(model.adjoint(direction))
            phase_derivative = .5 * np.trace(np.linalg.solve(state[2], dmatrix)).imag
            flipped = x.copy()
            flipped[-1] *= -1
            scale = 1.31
            scaled = model.evaluate(scale * x)
            cases.append({
                "action": abs(float(action - state[3])), "logabs": abs(float(logabs - state[4])),
                "phase": abs(phase - phases[0]), "force": relative(state[1], grad),
                "skew_max": float(np.max(np.abs(state[2] + state[2].T))),
                "directional_force": abs(fd - np.vdot(state[1], direction)) / max(1., abs(fd)),
                "max_path_increment": float(np.max(np.abs(increments))),
                "path_phase_crosscheck": float(np.max(np.abs(phases - alt_phases))),
                "path_increment_crosscheck": float(np.max(np.abs(increments - alt_increments))),
                "path_telescope": abs(np.exp(1j * increments.sum()) - phases[-1] / phases[0]),
                "phase_derivative": abs(np.angle(plus[2] / minus[2]) / (2 * eps) - phase_derivative),
                "reflect": abs(model.phase(model.matrix(model.adjoint(flipped))) - phases[0].conjugate()),
                "reversal": max(relative(back, x), relative(back_p, -p)),
                "quartic_homogeneity": abs(scaled[3] / state[3] - scale**4),
                "pf_homogeneity": abs(scaled[4] - state[4] - 8 * model.d * np.log(scale)),
                "mutation_logabs": abs(mutation.evaluate(x)[4] - logabs),
            })
        n_timing = 20
        begin_sweep = time.process_time()
        for _ in range(n_timing):
            p = rng.standard_normal(x.shape)
            y, _, final = verlet(model, x, p, state, h, 11)
            model.phase(final[2])
            rows(model, y, final[3])
        gram = np.einsum("aij,bji->ab", model.basis, model.basis)
        gam = weyl()[:9]
        clifford = max(np.max(np.abs(a @ b + b @ a - 2 * (i == j) * np.eye(16)))
                       for i, a in enumerate(gam) for j, b in enumerate(gam))
        output[str(n)] = {
            "cases": cases, "dimension": 16 * model.d,
            "generator_check": float(np.max(np.abs(gram - np.eye(model.d)))),
            "clifford_check": float(clifford),
            "anchor_logabs": model.anchor_logabs,
            "anchor_disagreement": abs(model.anchor_logabs - ref.anchor_logabs) + abs(model.phase0 - ref.phase0),
            "cpu_seconds_per_sweep": (time.process_time() - begin_sweep) / n_timing,
        }
    output["cpu_seconds"] = time.process_time() - begin
    output["load1"] = load
    dump(ROOT / "kernel" / "cross_checks.json", output)
    print("kernel max relative force", max(c["force"] for n in ("2", "3", "4")
                                           for c in output[n]["cases"]), flush=True)


def grades(checks):
    t = DESIGN["kernel"]
    keys = {"action": "action_abs", "logabs": "logabs_abs", "phase": "phase_abs",
            "force": "relative_force", "reversal": "reverse_relative",
            "path_phase_crosscheck": "phase_abs", "path_increment_crosscheck": "phase_abs",
            "path_telescope": "phase_abs", "reflect": "phase_abs", "pf_homogeneity": "logabs_abs",
            "skew_max": "phase_abs", "quartic_homogeneity": "action_abs",
            "directional_force": "relative_force", "phase_derivative": "relative_force"}
    entries = [checks[str(n)] for n in (2, 3, 4)]
    passed = all(
        a["dimension"] == 16 * (n*n - 1)
        and max(a["anchor_disagreement"], a["generator_check"], a["clifford_check"]) <= t["phase_abs"]
        and all(c["max_path_increment"] < np.pi/2 and all(c[k] <= t[v] for k, v in keys.items())
                for c in a["cases"]) for n, a in zip((2, 3, 4), entries))
    wrong_rejected = all(max(c["mutation_logabs"] for c in a["cases"]) > t["logabs_abs"] for a in entries)
    return {"kernel": "PASS" if passed else "FAIL",
            "negative_fermion": "PASS" if wrong_rejected else "FAIL"}
