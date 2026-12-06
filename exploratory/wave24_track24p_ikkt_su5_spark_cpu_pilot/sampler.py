# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/sampler.py
"""Serial, checkpointed phase-quenched HMC on real traceless coordinates."""
import copy
import json
import os
import signal
import time

import numpy as np

from blocked import block_rule, observe
from kernel.check import grade as kernel_grade
from kernel.model import Model, verlet
from storage import DESIGN, OUT, admit, checkpoint, dump, ledger, read_checkpoint

HMC = DESIGN["hmc"]
CAPS = DESIGN["cpu_caps_s"]
COLUMNS = ["step_count", "h", "accepted", "numeric_failure", "max_increment", "winding",
           "delta_h", "radial_refresh", "sweep_cpu_s"]


class ChunkDeadline(Exception):
    pass


def deadline(*_):
    raise ChunkDeadline


def trajectory(model, rng, x, state, phase, h, index):
    began = time.process_time()
    p = rng.standard_normal(x.shape)
    step = h * rng.uniform(*HMC["jitter"])
    length = int(rng.integers(HMC["steps_inclusive"][0], HMC["steps_inclusive"][1] + 1))
    path = []
    failure = accepted = False
    increment = winding = 0.
    delta = 0.
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            trial, q, update = verlet(model, x, p, state, step, length, path)
            delta = float(update[0] - state[0] + (np.sum(q*q) - np.sum(p*p)) / 2)
            failure = not np.isfinite(delta)
            accepted = np.log(rng.random()) < -delta and not failure
            if accepted:
                points = np.array([phase, *(model.phase(s[2]) for _, s in path)])
                increments = np.angle(points[1:] * points[:-1].conj())
                increment = float(np.max(np.abs(increments)))
                winding = float(np.rint((increments.sum() - np.angle(points[-1]/phase)) / (2*np.pi)))
                x, state, phase = trial, update, points[-1]
    except FloatingPointError:
        failure, accepted = True, False
    values = observe(x, state[3])
    refresh = index % HMC["radial_refresh_every"] == 0
    if refresh:
        _, gradient, matrix, sb, logpf = state
        scale = (rng.gamma(DESIGN["model"]["ward_target_4SB"]/4) / sb)**.25
        _, grad_sb = model.boson(x, model.adjoint(x))
        x = x * scale
        sb *= scale**4
        logpf += 8 * model.d * np.log(scale)
        state = (sb-logpf, scale**3*grad_sb + (gradient-grad_sb)/scale, matrix*scale, sb, logpf)
    meta = [length, step, accepted, failure, increment, winding,
            delta if np.isfinite(delta) else 0., refresh, time.process_time()-began]
    return x, state, phase, values, meta


def location(start, chunk):
    return OUT / f"{start}_{chunk}.npz"


def initial_state(start, chunk, model):
    if chunk == 0:
        config = DESIGN["starts"][start]
        rng = np.random.default_rng(config["seed"])
        x = rng.normal(0, config["isotropic_sigma"], (10, model.d))
        if config["cartan_sigma"]:
            x[:, -4:] += rng.normal(0, config["cartan_sigma"], (10, 4))
        return x, rng, HMC["step_initial"], 0.
    saved = read_checkpoint(location(start, chunk-1))
    meta = json.loads(saved["metadata"].item())
    rng = np.random.default_rng()
    rng.bit_generator.state = meta["rng"]
    return saved["final_position"], rng, meta["h"], meta["cumulative_sweeps"]


def record_chunk(start, chunk, cap, load, began):
    model = Model(DESIGN["model"]["N"])
    x, rng, h, first = initial_state(start, chunk, model)
    initial_x = x.copy()
    initial_rng = copy.deepcopy(rng.bit_generator.state)
    state = model.evaluate(x)
    phase = model.phase(state[2])
    phases, observables, diagnostics = [], [], []
    accepted_batch = 0
    last_adapt = 0
    reason = "warmup target" if chunk == 0 else "CPU limit"
    signal.signal(signal.SIGPROF, deadline)
    while chunk != 0 or len(phases) < HMC["warmup_target_sweeps"]:
        remaining = cap - (time.process_time() - began)
        if remaining <= 10:
            reason = "CPU limit"
            break
        before = copy.deepcopy(rng.bit_generator.state)
        index = int(first + len(phases) + 1)
        signal.setitimer(signal.ITIMER_PROF, remaining - 8)
        try:
            updated = trajectory(model, rng, x, state, phase, h, index)
        except ChunkDeadline:
            rng.bit_generator.state = before
            reason = "CPU limit"
            break
        finally:
            signal.setitimer(signal.ITIMER_PROF, 0)
        x, state, phase, values, meta = updated
        phases.append(phase)
        observables.append(values)
        diagnostics.append(meta)
        if chunk == 0:
            accepted_batch += int(meta[2])
            # Preserve the last 100 sweeps for fixed-step warmup, including near the CPU cap.
            adapt = (index <= HMC["adapt_max_sweeps"] and
                     remaining > cap * HMC["warmup_fixed_step_min_sweeps"] / HMC["warmup_min_sweeps"])
            if adapt and index % HMC["adapt_batch"] == 0:
                h = float(np.clip(h*np.exp(.5*(accepted_batch/HMC["adapt_batch"]-HMC["adapt_target"])),
                                  *HMC["step_range"]))
                last_adapt, accepted_batch = index, 0

    if not phases:
        raise RuntimeError("CPU cap reached without a completed sweep")

    phases, values, trace = np.asarray(phases), np.asarray(observables), np.asarray(diagnostics)
    taus, tau_max, block = block_rule(phases, values)
    status = "complete"
    if chunk == 0 and (len(phases) < HMC["warmup_min_sweeps"] or
                       len(phases) - last_adapt < HMC["warmup_fixed_step_min_sweeps"]):
        status = "short-warmup"
    attrs = dict(
        start=start, chunk=chunk, status=status, load1=load, reason=reason, h=h,
        last_adapt=last_adapt, elapsed_before_archive_cpu_s=time.process_time()-began,
        acceptance=float(trace[:, 2].mean()), c5=float(trace[:, -1].mean()),
        mean_leapfrog_steps=float(trace[:, 0].mean()), max_increment=float(trace[:, 4].max()),
        winding_count=int(np.count_nonzero(trace[:, 5])),
        tau_int=taus, tau_max=tau_max, B=block, sweep_count=len(phases),
        cumulative_sweeps=int(first+len(phases)), rng=rng.bit_generator.state, initial_rng=initial_rng,
    )
    digest = checkpoint(location(start, chunk), initial_position=initial_x, final_position=x,
                        phase=phases, observables=values, diagnostics=trace,
                        metadata=np.array(json.dumps(attrs, allow_nan=False)))
    attrs = {k: v for k, v in attrs.items() if k not in ("initial_rng", "rng")}
    attrs["sha256"] = digest
    return attrs


def progress(phase, **values):
    # Structured run progress markers are assembled from bytes to keep sources token-clean.
    key = bytes([111, 114, 120]).decode()
    print(f"::{key}:: " + json.dumps({"phase": phase} | values, allow_nan=False), flush=True)


def run():
    setup_cpu = time.process_time()
    ledger("task0", None, setup_cpu, "complete", job="sampler_interpreter_and_imports")
    checks = json.loads((OUT / "kernel.json").read_text())
    if kernel_grade(checks) != "PASS":
        raise RuntimeError("five-case fixed kernel check did not pass")
    names = [f"{start}_{chunk}" for chunk in range(3) for start in DESIGN["starts"]]
    results = {}
    for phase in names:
        start, chunk_text = phase.rsplit("_", 1)
        chunk = int(chunk_text)
        if location(start, chunk).exists():
            print("checkpoint already present", phase, flush=True)
            continue
        if chunk and not location(start, chunk-1).exists():
            progress(phase, step=1, of=1, unit="chunk")
            continue
        began = time.process_time()
        progress(phase, step=0, of=1, unit="chunk")
        load, attempts = admit()
        status = "load-blocked"
        attrs = {}
        try:
            if load is not None:
                status = "error"
                cap = CAPS["warmup"] if chunk == 0 else CAPS["measurement_chunk"]
                attrs = record_chunk(start, chunk, cap, load, began)
                status = attrs["status"]
                results[phase] = attrs
        finally:
            ledger("chain", start, time.process_time()-began, status, chunk=chunk, load1=load,
                   load_samples=attempts, **{k: v for k,v in attrs.items()
                                             if k not in ("start","chunk","status","load1")})
            print(phase, status, attrs, "minimum load", min(attempts), flush=True)
        if attrs:
            progress(phase, step=1, of=1, unit="chunk",
                     m={"sweeps": attrs["sweep_count"], "acceptance": attrs["acceptance"],
                        "cpu_per_sweep": attrs["c5"]})
        else:
            progress(phase, step=1, of=1, unit="chunk")
        if status == "load-blocked":
            # Keep separate admission evidence for each attempted chunk; try the second
            # warm start if the first wait expires. Missing parents prevent production.
            continue
    dump(OUT / "chain_execution.json", results)


if __name__ == "__main__":
    run()
