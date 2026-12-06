"""Checkpointed, serial phase-quenched HMC on real traceless Hermitian coordinates."""
import json
import time

import numpy as np

from kernel.model import Model, verlet
from shape_diagnostics import rows
from storage import DESIGN, ROOT, checkpoint, wait_for_load


def chain_files(name):
    return sorted((ROOT / "chains").glob(f"{name}_[0-9][0-9][0-9][0-9].npz"))


def sample(name, previous_stages=0.):
    config = DESIGN["chains"][name]
    cap = DESIGN["budget_core_seconds"][name]
    rng = np.random.default_rng(config["seed"])
    total_cpu, count, accepted_warm = 0., 0, 0
    h = config["h"]
    files = chain_files(name)
    n = config["N"]
    wait_for_load()
    model = Model(n)
    if files:
        with np.load(files[-1], allow_pickle=False) as last:
            meta = json.loads(str(last["metadata"]))
            assert meta["config"] == config
            x = last["final_position"]
            total_cpu, count, h = meta["total_cpu"], meta["end"], meta["h"]
            rng.bit_generator.state = meta["rng"]
            accepted_warm = meta["warmup_accept_count"]
    else:
        x = rng.normal(0, .45 if name != "su4_commuting" else .18, (10, model.d))
        if name == "su4_commuting":
            x[:, -(n - 1):] += rng.normal(0, .85, (10, n-1))
    while count < config["target"]:
        load = wait_for_load()
        remaining = min(cap - total_cpu, 28680 - previous_stages - total_cpu - 9000 *
                        int(name == "su4_spread"))
        if remaining <= 3:
            break
        started = time.process_time()
        start = count
        state = model.evaluate(x)
        phase = model.phase(state[2])
        output = []
        while count < min(start + 1000, config["target"]):
            if time.process_time() - started >= min(1550., remaining - 2):
                break
            p = rng.standard_normal(x.shape)
            step = h * rng.uniform(.9, 1.1)
            length = int(rng.integers(config["min_steps"], config["max_steps"] + 1))
            trace = []
            numerical_failure = False
            try:
                with np.errstate(over="raise", divide="raise", invalid="raise"):
                    trial, q, update = verlet(model, x, p, state, step, length, trace)
                    delta = update[0] - state[0] + (np.sum(q*q) - np.sum(p*p)) / 2
                numerical_failure = not np.isfinite(delta)
            except FloatingPointError:
                numerical_failure = True
                delta = np.inf
            accepted = np.log(rng.random()) < -delta and not numerical_failure
            max_increment = 0.
            winding = 0.
            if accepted:
                points = [phase, *(model.phase(s[2]) for _, s in trace)]
                increments = np.angle(np.array(points[1:]) * np.conj(points[:-1]))
                max_increment = np.max(np.abs(increments))
                winding = np.rint((increments.sum() - np.angle(points[-1] / phase)) / (2 * np.pi))
                x, state, phase = trial, update, points[-1]
            ward_before_refresh = 4 * state[3]
            count += 1
            if count <= 500:
                accepted_warm += int(accepted)
                if count % 50 == 0:
                    h = float(np.clip(h * np.exp(.5 * (accepted_warm / 50 - .78)), .012, .13))
                    accepted_warm = 0
            if count % 8 == 0:
                t = (rng.gamma(18 * model.d / 4) / state[3])**.25
                x = x * t
                # Use exact homogeneity; re-evaluate at the start of each checkpoint.
                _, gradient, matrix, sb, logabs = state
                _, boson_gradient = model.boson(x / t, model.adjoint(x / t))
                gradient = t**3 * boson_gradient + (gradient - boson_gradient) / t
                new_logabs = logabs + 8 * model.d * np.log(t)
                state = (t**4 * sb - new_logabs, gradient, matrix * t, t**4 * sb, new_logabs)
            values = rows(model, x, state[3])
            values[0] = ward_before_refresh
            output.append(np.r_[phase.real, phase.imag, accepted, numerical_failure,
                                max_increment, winding, values])
        if not output:
            break
        cpu = time.process_time() - started
        total_cpu += cpu
        meta = dict(start=start, end=count, cpu=cpu, total_cpu=total_cpu,
                    load1=load, config=config, rng=rng.bit_generator.state,
                    h=h, warmup_accept_count=accepted_warm)
        checkpoint(ROOT / "chains" / f"{name}_{len(files):04d}.npz",
                   rows=output, final_position=x, metadata=json.dumps(meta, allow_nan=False))
        files = chain_files(name)
        print(f"{name}: {count}/{config['target']} rows, {total_cpu:.2f} CPU s, "
              f"chunk acceptance {np.mean(np.asarray(output)[:, 2]):.3f}", flush=True)
        yield count, total_cpu
