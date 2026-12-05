#!/usr/bin/env python3
"""Two-start phase-quenched HMC pilot at N = 5 for the Wave 25 D1 SU(5) readiness lane.

Frozen by pilot/design_gate.json (commit bedd0ae), pilot/amendment_1.json (commit 4e9b647) and
pilot/amendment_2.json. Stages, in order: N = 5 kernel pre-flight, N = 4 regression, spread start,
near-commuting start. One process, four CPU threads, numpy and scipy only. The sampling mechanics
copy Track 24I sampler.py step for step. Host guards (MemAvailable, load1) run before each chunk.

Run from any directory: python3 -u run_pilot.py. Outputs go to pilot/runs/ beside this file unless
PILOT_OUT names another directory. Writes nothing outside that directory.
"""
import os
import sys

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "4"
sys.dont_write_bytecode = True

import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import platform  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vendor"))

from kernel.model import Model, verlet  # noqa: E402  (vendored and pinned in design_gate.json)
import pilot_stats as ps  # noqa: E402
import preflight_n5 as pre  # noqa: E402
import sidecar as sc  # noqa: E402

PILOT_N = 5
H0_PILOT = 0.048
H0_REGRESSION = 0.055
BURN = ps.BURN
ADAPT_SWEEPS = 500
ADAPT_EVERY = 50
ACCEPT_TARGET = 0.78
H_MIN = 0.012
H_MAX = 0.13
STEPS_MIN = 7
STEPS_MAX = 15
REFRESH_EVERY = 8
SEED_SPREAD = 51001
SEED_NEAR_COMMUTING = 51002
SEED_REGRESSION = 51004
REGRESSION_SWEEPS = 3000
REG_REFERENCE_PHASE = (0.5422294784068663, 0.001960769936986444)
REG_REFERENCE_SE = 0.016733222461404705
PER_START_CPU_S = 2400.0
CHUNK_CPU_S = 300.0
CHECKPOINT_CPU_S = 960.0
TAU_LATEST_CPU_S = 1200.0
LEDGER_CAP_CPU_S = 7200.0
SWEEP_MARGIN = 1.25  # amendment_5: a sweep is reserved at 1.25 x (the largest measured sweep + the largest tail)
MEM_FACTOR = 2.0
MEM_ESTIMATE_INITIAL = 1.5e9
MEM_REFRESH_FACTOR = 1.5
LOAD_LIMIT = 16.0
BACKOFF_S = 60.0
BACKOFF_RETRIES = 5
ROW_FIELDS = ("phase_re", "phase_im", "accepted", "numerical_failure", "max_increment",
              "winding", "ward_before_refresh", "S_B_stored", "R_stored")
CODE_FILES = ("run_pilot.py", "pilot_stats.py", "sidecar.py", "preflight_n5.py",
              os.path.join("vendor", "kernel", "model.py"),
              os.path.join("vendor", "kernel", "reference.py"))


# ----------------------------------------------------------------- serialisation and files

def _plain(value):
    if isinstance(value, (complex, np.complexfloating)):
        return [float(value.real), float(value.imag)]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"not serialisable: {type(value).__name__}")


def dump_strict(obj, indent=None):
    """RFC 8259 text: NaN and infinities are refused."""
    return json.dumps(obj, sort_keys=True, allow_nan=False, default=_plain, indent=indent)


def pair(value):
    return [float(value.real), float(value.imag)]


def matrix_pairs(matrix):
    return [[pair(entry) for entry in row] for row in matrix]


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_atomic(path, text):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as handle:
        handle.write(text)
    os.replace(tmp, path)


# ----------------------------------------------------------------- host readings

def peak_rss_bytes(platform_name=sys.platform):
    import resource

    raw = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return raw if platform_name == "darwin" else raw * 1024.0


def read_mem_available(path="/proc/meminfo"):
    """MemAvailable in bytes. A host without this file (macOS, for example) cannot run the memory guard."""
    try:
        handle = open(path, "r", encoding="utf-8")
    except OSError as error:
        raise RuntimeError(f"MemAvailable cannot be read from {path}: {error.strerror}") from error
    with handle:
        for line in handle:
            if line.startswith("MemAvailable:"):
                return float(line.split()[1]) * 1024.0
    raise RuntimeError("MemAvailable is not reported by " + path)


def read_load1():
    return float(os.getloadavg()[0])


# ----------------------------------------------------------------- schedule, guards, budget

def next_stop(cpu_used, budget):
    """Next checkpoint after cpu_used: every 300 CPU s, plus 960 CPU s, plus the per-start budget."""
    if budget is None:
        return (math.floor(cpu_used / CHUNK_CPU_S + 1e-12) + 1) * CHUNK_CPU_S
    points = {CHUNK_CPU_S * k for k in range(1, int(budget // CHUNK_CPU_S) + 1)}
    points.update({CHECKPOINT_CPU_S, budget})
    for point in sorted(points):
        if cpu_used + 1e-9 < point <= budget:
            return point
    return budget


class Guard:
    """Memory and load back-off: re-check every 60 s, at most five times, then stop."""

    def __init__(self, read_mem, read_load, sleep):
        self.read_mem = read_mem
        self.read_load = read_load
        self.sleep = sleep
        self.estimate = MEM_ESTIMATE_INITIAL
        self.max_peak = 0.0
        self.min_available = None
        self.last_available = None     # the MemAvailable reading that passed the gate before the current chunk (S-6)
        self.last_load = None          # the load1 reading that passed the gate before the current chunk (M-1, as S-6)
        self.max_load = None
        self.events = []

    def memory_ok(self):
        for attempt in range(BACKOFF_RETRIES + 1):
            try:
                available = float(self.read_mem())
            except (OSError, RuntimeError, ValueError, IndexError) as error:
                self.events.append({"event": "memory-unreadable", "detail": str(error), "attempt": attempt})
                return "MEMORY-UNREADABLE"
            if not math.isfinite(available):
                self.events.append({"event": "memory-unreadable", "detail": "non-finite reading", "attempt": attempt})
                return "MEMORY-UNREADABLE"
            self.min_available = available if self.min_available is None else min(self.min_available, available)
            self.last_available = available
            if available >= MEM_FACTOR * self.estimate:
                return "ok"
            self.events.append({"event": "memory-below-2x-estimate", "available": available,
                                "estimate": self.estimate, "attempt": attempt})
            if attempt == BACKOFF_RETRIES:
                return "MEMORY-BACKOFF"
            self.sleep(BACKOFF_S)
        return "MEMORY-BACKOFF"

    def load_ok(self):
        for attempt in range(BACKOFF_RETRIES + 1):
            try:
                load = float(self.read_load())
            except (OSError, ValueError) as error:
                self.events.append({"event": "load-unreadable", "detail": str(error), "attempt": attempt})
                return "LOAD-UNREADABLE"
            if not math.isfinite(load):
                self.events.append({"event": "load-unreadable", "detail": "non-finite reading", "attempt": attempt})
                return "LOAD-UNREADABLE"
            self.last_load = load
            self.max_load = load if self.max_load is None else max(self.max_load, load)
            if load <= LOAD_LIMIT:
                return "ok"
            self.events.append({"event": "load1-above-16", "load1": load, "attempt": attempt})
            if attempt == BACKOFF_RETRIES:
                return "LOAD-BACKOFF"
            self.sleep(BACKOFF_S)
        return "LOAD-BACKOFF"

    def record_peak(self, peak_bytes):
        self.max_peak = max(self.max_peak, float(peak_bytes))
        # Never below the 1.5e9 start value: a small first chunk must not lower the admission floor (#847 P2-F2).
        self.estimate = max(self.estimate, MEM_REFRESH_FACTOR * self.max_peak)


class Ledger:
    """Process CPU seconds charged across pre-flight, regression and both starts (amendment_2).

    Before a sweep starts, its cost is reserved: SWEEP_MARGIN times the sum of the largest sweep of the same N
    measured in this process and the largest chunk tail (amendment_5). A size with no measured sweep reserves
    nothing.
    """

    def __init__(self, cap):
        self.cap = cap
        self.used = 0.0
        self.sweep_max = {}
        self.tail_max = 0.0

    def add(self, cpu):
        self.used += float(cpu)

    def remaining(self):
        return self.cap - self.used

    def record_sweep(self, n, cpu):
        self.sweep_max[n] = max(self.sweep_max.get(n, 0.0), float(cpu))

    def record_tail(self, cpu):
        self.tail_max = max(self.tail_max, float(cpu))

    def reserve(self, n):
        if n not in self.sweep_max:
            return 0.0
        return SWEEP_MARGIN * (self.sweep_max[n] + self.tail_max)


class Env:
    def __init__(self, out_dir, clock=time.process_time, sleep=time.sleep, read_mem=read_mem_available,
                 read_load=read_load1, peak=peak_rss_bytes, emit=None):
        os.makedirs(out_dir, exist_ok=True)
        self.out_dir = out_dir
        self.clock = clock
        self.peak = peak
        self.emit = emit or (lambda text: print(text, flush=True))
        self.guard = Guard(read_mem, read_load, sleep)
        self.ledger = Ledger(LEDGER_CAP_CPU_S)
        self.mark = self.clock()    # the clock reading up to which process CPU has been charged
        self.manifest = {"chunks": []}
        self._models = {}

    def live_cpu(self, now=None):
        """The ledger total with the process CPU since the last charge, up to the reading now, included."""
        if now is None:
            now = self.clock()
        return self.ledger.used + (now - self.mark)

    def charge(self, now=None):
        """Charge the process CPU since the last charge, once, up to the reading now. Returns the amount charged.

        Without now the clock is read here. A caller that has just taken a reading passes it, so the charge adds
        no reading of its own (basalt #9243, M2).
        """
        if now is None:
            now = self.clock()
        cpu = now - self.mark
        self.ledger.add(cpu)
        self.mark = now
        return cpu

    def model(self, n):
        if n not in self._models:
            self._models[n] = Model(n)
        return self._models[n]

    def progress(self, record):
        self.emit("PILOT-PROGRESS " + dump_strict(record))

    def write_chunk(self, name, index, rows, side, ids, final_x, meta):
        base = f"{name}_{index:02d}.npz"
        path = os.path.join(self.out_dir, base)
        np.savez(path, rows=rows, sidecar=side, sidecar_ids=ids, final_position=final_x,
                 metadata=np.array(dump_strict(meta)))
        self.manifest["chunks"].append({"file": base, "sha256": sha256_file(path), "start": name,
                                        "chunk": index, "rows": int(len(rows)),
                                        "sidecar_rows": int(len(ids))})
        write_atomic(os.path.join(self.out_dir, "manifest.json"), dump_strict(self.manifest, indent=2) + "\n")
        return base


# ----------------------------------------------------------------- sampler (Track 24I mechanics)

def initial_positions(kind, rng, n, d):
    if kind == "spread":
        return rng.normal(0, 0.45, (10, d))
    x = rng.normal(0, 0.18, (10, d))
    x[:, -(n - 1):] += rng.normal(0, 0.85, (10, n - 1))
    return x


class Chain:
    """One serial HMC chain, following Track 24I sampler.py line for line in its mechanics."""

    def __init__(self, model, x, rng, h, sidecar):
        self.model = model
        self.x = x
        self.rng = rng
        self.h = h
        self.sidecar = sidecar
        self.state = model.evaluate(x)
        self.phase = model.phase(self.state[2])
        self.sweep = 0
        self.accepted_warm = 0

    def _refresh(self):
        """Exact radial refresh with the homogeneity shortcut used by 24I (checked in the tests)."""
        model = self.model
        t = (self.rng.gamma(18 * model.d / 4) / self.state[3]) ** 0.25
        self.x = self.x * t
        _, gradient, matrix, sb, logabs = self.state
        _, boson_gradient = model.boson(self.x / t, model.adjoint(self.x / t))
        gradient = t**3 * boson_gradient + (gradient - boson_gradient) / t
        new_logabs = logabs + 8 * model.d * np.log(t)
        self.state = (t**4 * sb - new_logabs, gradient, matrix * t, t**4 * sb, new_logabs)

    def sweep_once(self):
        model = self.model
        rng = self.rng
        p = rng.standard_normal(self.x.shape)
        step = self.h * rng.uniform(0.9, 1.1)
        length = int(rng.integers(STEPS_MIN, STEPS_MAX + 1))
        trace = []
        numerical_failure = False
        try:
            with np.errstate(over="raise", divide="raise", invalid="raise"):
                trial, q, update = verlet(model, self.x, p, self.state, step, length, trace)
                delta = update[0] - self.state[0] + (np.sum(q * q) - np.sum(p * p)) / 2
            numerical_failure = not np.isfinite(delta)
        except FloatingPointError:
            numerical_failure = True
            delta = np.inf
        accepted = bool(np.log(rng.random()) < -delta and not numerical_failure)
        max_increment = 0.0
        winding = 0.0
        phase_before = self.phase
        if accepted:
            points = [phase_before, *(model.phase(s[2]) for _, s in trace)]
            increments = np.angle(np.array(points[1:]) * np.conj(np.array(points[:-1])))
            max_increment = float(np.max(np.abs(increments)))
            winding = float(np.rint((increments.sum() - np.angle(points[-1] / phase_before)) / (2 * np.pi)))
            self.x, self.state, self.phase = trial, update, points[-1]
        ward_before = 4.0 * self.state[3]
        self.sweep += 1
        if self.sweep <= ADAPT_SWEEPS:
            self.accepted_warm += int(accepted)
            if self.sweep % ADAPT_EVERY == 0:
                rate = self.accepted_warm / ADAPT_EVERY
                self.h = float(np.clip(self.h * np.exp(0.5 * (rate - ACCEPT_TARGET)), H_MIN, H_MAX))
                self.accepted_warm = 0
        if self.sweep % REFRESH_EVERY == 0:
            self._refresh()
        radius = float(np.sqrt(np.sum(self.x * self.x)))
        row = [float(self.phase.real), float(self.phase.imag), float(accepted), float(numerical_failure),
               max_increment, winding, float(ward_before), float(self.state[3]), radius]
        side = None
        if self.sidecar and self.sweep > BURN and not numerical_failure:
            side = (self.sweep, sc.sidecar_row(self.x, model.basis, self.phase))
        return row, side


# ----------------------------------------------------------------- checkpoints and chains

def post_rows_tau(rows):
    post = rows[BURN:]
    if len(post) < 2:
        return None, post
    return ps.tau_table(ps.post_columns(post)), post


def taus_defined(taus):
    """True when every tau is a finite number. None (too few post-burn rows) is not defined either."""
    return taus is not None and all(math.isfinite(value) for value in taus.values())


def tau_record(taus):
    """The tau table for JSON: a non-finite entry is recorded as null, never as NaN."""
    if not taus:
        return {}
    return {name: (float(value) if math.isfinite(value) else None) for name, value in taus.items()}


def tau_checkpoint(rows, cpu_used, sweeps_done):
    """Checkpoint at the frozen stop point. An undefined tau is TAU-UNDEFINED, never a mixing verdict:
    it is not evidence of slow mixing, so the verdict reads it as a blocker (#847 P1-F2)."""
    taus, post = post_rows_tau(rows)
    c_meas = cpu_used / sweeps_done
    n_proj = ps.projected_post_rows(PER_START_CPU_S, c_meas)
    star = ps.tau_star(n_proj)
    if taus_defined(taus):
        tau_max = float(max(taus.values()))
        status = "BLOCKED-MIXING" if tau_max > star else "PASS"
    else:
        tau_max = None
        status = "TAU-UNDEFINED"
    return {"at_cpu_s": float(cpu_used), "sweeps": int(sweeps_done), "post_rows": int(len(post)),
            "low_rows": bool(len(post) < ps.TAU_LOW_ROWS), "c_meas_s_per_sweep": float(c_meas),
            "n_post_projection": int(n_proj), "tau_star": float(star),
            "tau": tau_record(taus), "tau_max": tau_max, "status": status}


def run_chain(spec, env):
    """Run one chain to its sweep limit or CPU budget with the frozen guards and checkpoints."""
    model = env.model(spec["n"])
    rng = np.random.default_rng(spec["seed"])
    x = initial_positions(spec["init"], rng, spec["n"], model.d)
    chain = Chain(model, x, rng, spec["h0"], spec["sidecar"])
    cpu0 = env.clock()
    budget = spec["cpu_budget"]
    limit = spec["sweep_limit"]
    status = "COMPLETE"
    rows, side_rows, side_ids = [], [], []
    checkpoint = None
    index = 0
    while True:
        # One clock reading per pass. Each exit charges the CPU up to a reading the start has already taken
        # (basalt #9243, M2), so an exit adds no reading of its own.
        now = env.clock()
        cpu_used = now - cpu0
        if env.live_cpu(now) >= env.ledger.cap:
            status = "BUDGET-STOP"
            env.charge(now)
            break
        if limit is not None and chain.sweep >= limit:
            env.charge(now)
            break
        if budget is not None and cpu_used >= budget - 1e-9:
            env.charge(now)
            break
        # Not even one sweep fits under the cap with its reserve: stop before the host gates (amendment_5, M3).
        if env.live_cpu(now) + env.ledger.reserve(spec["n"]) >= env.ledger.cap:
            status = "BUDGET-STOP"
            env.charge(now)
            break
        verdict = env.guard.memory_ok()
        if verdict != "ok":
            status = verdict
            env.charge()                       # a gate that failed has spent CPU since the last reading
            break
        verdict = env.guard.load_ok()
        if verdict != "ok":
            status = verdict
            env.charge()
            break
        # One reading after the gates, which spend CPU too (basalt #9123, R3). It gives the stop point and the
        # start of the chunk, so no second reading can cross a stop point between them (basalt #9243, M5).
        now = env.clock()
        stop = next_stop(now - cpu0, budget)
        chunk_rows, chunk_side, chunk_ids = [], [], []
        chunk_cpu0 = now
        hit_ledger_cap = False
        while True:
            used = now - cpu0
            if used >= stop:
                break
            if budget is not None and used >= budget:
                break
            if limit is not None and chain.sweep >= limit:
                break
            # Refuse the sweep when the ledger, with the uncharged CPU and the reserve for this sweep and its
            # chunk tail, would reach the cap (amendment_5; basalt #9123, R1).
            if env.live_cpu(now) + env.ledger.reserve(spec["n"]) >= env.ledger.cap:
                hit_ledger_cap = True
                break
            sweep_start = now
            row, side = chain.sweep_once()
            now = env.clock()
            env.ledger.record_sweep(spec["n"], now - sweep_start)
            chunk_rows.append(row)
            if side is not None:
                chunk_ids.append(side[0])
                chunk_side.append(side[1])
        if not chunk_rows:
            if hit_ledger_cap:
                status = "BUDGET-STOP"
                env.charge(now)
                break
            continue                            # the budget or the limit was reached: the checks at the top end the start
        chunk_cpu = now - chunk_cpu0
        env.charge()                           # the chunk's sweeps, charged once
        env.guard.record_peak(env.peak())
        rows_arr = np.array(chunk_rows, float)
        side_arr = np.array(chunk_side, complex).reshape(-1, sc.ROW_LENGTH)
        ids_arr = np.array(chunk_ids, int)
        cpu_now = env.clock() - cpu0
        meta = {"start": spec["name"], "chunk": index, "sweeps_to": chain.sweep,
                "cpu_chunk_s": chunk_cpu, "cpu_total_s": cpu_now, "h": chain.h,
                "accepted_warm": chain.accepted_warm, "rng_state": chain.rng.bit_generator.state,
                "mem_available_bytes": env.guard.last_available, "load1": env.guard.last_load,
                "ru_maxrss_bytes": env.guard.max_peak,
                "estimate_bytes": env.guard.estimate, "threads": 4, "fields": list(ROW_FIELDS),
                "spec": {key: spec[key] for key in ("n", "seed", "init", "h0", "sidecar", "cpu_budget", "sweep_limit")}}
        env.write_chunk(spec["name"], index, rows_arr, side_arr, ids_arr, chain.x, meta)
        tail = env.charge()                    # the chunk's write, charged once
        rows.append(rows_arr)
        side_rows.append(side_arr)
        side_ids.append(ids_arr)
        index += 1
        accepted = float(np.mean(rows_arr[:, 2])) if len(rows_arr) else 0.0
        failures = int(np.sum(rows_arr[:, 3]))
        env.progress({"stage": spec["name"], "sweeps": chain.sweep, "cpu_s": round(cpu_now, 2),
                      "budget_cpu_s": budget, "chunk_accept": round(accepted, 4), "chunk_failures": failures,
                      "h": round(chain.h, 6), "ledger_cpu_s": round(env.ledger.used, 2)})
        blocked = None
        if spec["tau_check"] and checkpoint is None and cpu_now >= CHECKPOINT_CPU_S:
            all_rows = np.vstack(rows)
            post_count = len(all_rows) - BURN
            if post_count >= ps.TAU_LOW_ROWS or cpu_now >= TAU_LATEST_CPU_S:
                checkpoint = tau_checkpoint(all_rows, cpu_now, chain.sweep)
                tail += env.charge()           # the checkpoint, charged once
                tau_max = checkpoint["tau_max"]
                env.progress({"stage": spec["name"], "checkpoint_cpu_s": round(cpu_now, 2),
                              "tau_max": None if tau_max is None else round(tau_max, 4),
                              "tau_star": round(checkpoint["tau_star"], 4), "status": checkpoint["status"]})
                if checkpoint["status"] in ("BLOCKED-MIXING", "TAU-UNDEFINED"):
                    blocked = checkpoint["status"]
        env.ledger.record_tail(tail)
        if blocked is not None:
            # A checkpoint verdict on this chunk keeps its status, even when the cap also falls inside it (P2-F3).
            status = blocked
            break
        if hit_ledger_cap:
            # The cap fell inside this chunk: the partial chunk is kept and the start stops as BUDGET-STOP.
            status = "BUDGET-STOP"
            break
    all_rows = np.vstack(rows) if rows else np.zeros((0, len(ROW_FIELDS)))
    all_side = np.vstack(side_rows) if side_rows else np.zeros((0, sc.ROW_LENGTH), complex)
    all_ids = np.concatenate(side_ids) if side_ids else np.zeros(0, int)
    return {"name": spec["name"], "n": spec["n"], "status": status, "rows": all_rows,
            "side_rows": all_side, "side_ids": all_ids, "cpu_s": env.clock() - cpu0,
            "sweeps": chain.sweep, "h_final": chain.h, "checkpoint": checkpoint, "chunks": index}


def start_specs():
    shared = {"n": PILOT_N, "h0": H0_PILOT, "sidecar": True, "cpu_budget": PER_START_CPU_S,
              "sweep_limit": None, "tau_check": True}
    return {
        "regression_n4": {"name": "regression_n4", "n": 4, "seed": SEED_REGRESSION, "init": "spread",
                          "h0": H0_REGRESSION, "sidecar": False, "cpu_budget": None,
                          "sweep_limit": REGRESSION_SWEEPS, "tau_check": False},
        "spread": dict(shared, name="spread", seed=SEED_SPREAD, init="spread"),
        "near_commuting": dict(shared, name="near_commuting", seed=SEED_NEAR_COMMUTING, init="near_commuting"),
    }


# ----------------------------------------------------------------- analysis

def preflight_stage(env):
    t0 = env.clock()
    protocol = pre.run_protocol(PILOT_N, np.random.default_rng(pre.SEED))
    cpu = env.clock() - t0
    passed = bool(protocol["all_pass"] and protocol["negative_control_fails_on_every_config"])
    record = {"verdict": "PREFLIGHT-PASS" if passed else "PREFLIGHT-FAIL", "N5": protocol,
              "seed": pre.SEED, "tolerance": pre.TOLERANCE, "phase_jump_limit": pre.PHASE_JUMP_LIMIT,
              "cpu_seconds": cpu}
    env.charge()                               # the protocol and anything since the last charge, once
    write_atomic(os.path.join(env.out_dir, "preflight_spark.json"), dump_strict(record, indent=2) + "\n")
    env.charge()                               # the record's write
    env.progress({"stage": "preflight", "verdict": record["verdict"], "cpu_s": round(cpu, 2)})
    return passed, record


def regression_check(result):
    post = result["rows"][BURN:]
    taus, _ = post_rows_tau(result["rows"])
    if not taus_defined(taus):
        return {"status": result["status"], "pass": False, "reason": "tau undefined: too few rows or a non-finite series"}
    size = ps.block_size(taus.values())
    used = len(post) // size * size
    estimate = ps.blocked(post[:used, 0] + 1j * post[:used, 1], post[:used, 6], size)
    if estimate is None:
        return {"status": result["status"], "pass": False, "reason": "fewer than four blocks"}
    gap = abs(complex(*estimate["phase"]) - complex(*REG_REFERENCE_PHASE))
    limit = 3.0 * math.sqrt(estimate["phase_se"] ** 2 + REG_REFERENCE_SE**2)
    complete = result["status"] == "COMPLETE" and result["sweeps"] == REGRESSION_SWEEPS
    return {"status": result["status"], "sweeps": int(result["sweeps"]), "post_rows": int(len(post)),
            "tau": taus, "tau_max": float(max(taus.values())), "B": int(size),
            "phase": estimate["phase"], "phase_se": estimate["phase_se"],
            "reference_phase": list(REG_REFERENCE_PHASE), "reference_se": REG_REFERENCE_SE,
            "gap": float(gap), "limit": float(limit), "pass": bool(complete and gap <= limit)}


def analyse_start(result):
    rows = result["rows"]
    taus, post = post_rows_tau(rows)
    if not taus_defined(taus):
        return {"status": "TAU-UNDEFINED", "chain_status": result["status"], "qualifies": False, "snr_min": None,
                "ward_pass": False, "numerical_pass": False, "mobility_pass": False,
                "n_post": int(len(post)), "tau": tau_record(taus), "B": None, "nominal": None, "double": None}
    size = ps.block_size(taus.values())
    phase = post[:, 0] + 1j * post[:, 1]
    ward = post[:, 6]
    # Contiguous blocks; a tail that does not fill a block is dropped inside ps.blocked (24I stats.blocks).
    # Nominal uses all len(post) // B blocks and double all len(post) // 2B blocks (#847 P1-F3).
    nominal = ps.blocked(phase, ward, size)
    double = ps.blocked(phase, ward, 2 * size)
    snr_nominal, snr_double = ps.snr(nominal), ps.snr(double)
    # The verdict uses the minimum of both SNRs. An undefined SNR makes the minimum undefined (#847 P1-F4).
    snr_min = min(snr_nominal, snr_double) if snr_nominal is not None and snr_double is not None else None
    z_nominal = ps.ward_z(nominal)
    failures = int(np.sum(rows[:, 3]))
    failure_rate = failures / len(rows) if len(rows) else 1.0
    accept_post = float(np.mean(post[:, 2]))
    return {
        "status": result["status"], "sweeps": int(result["sweeps"]), "cpu_s": float(result["cpu_s"]),
        "c_meas_s_per_sweep": float(result["cpu_s"] / max(1, result["sweeps"])),
        "n_post": int(len(post)), "tau": tau_record(taus), "tau_max": float(max(taus.values())), "B": int(size),
        "qualifies": bool(ps.qualifies(len(post), size)),
        "nominal": nominal, "double": double,
        "snr_nominal": snr_nominal, "snr_double": snr_double,
        "snr_min": None if snr_min is None else float(snr_min),
        "ward_z_nominal": z_nominal,
        "ward_pass": bool(z_nominal is not None and z_nominal <= ps.WARD_LIMIT_SE),
        "accept_post": accept_post, "failures": failures, "failure_rate": failure_rate,
        "numerical_pass": bool(failure_rate <= ps.FAILURE_LIMIT and accept_post >= ps.ACCEPT_LIMIT),
        "radius_post": post[:, 8], "checkpoint": result["checkpoint"], "h_final": float(result["h_final"]),
    }


def mobility(analyses):
    radii = [a["radius_post"] for a in analyses.values() if "radius_post" in a and len(a["radius_post"])]
    if not radii:
        return None
    low, high = np.quantile(np.concatenate(radii), [0.25, 0.75])
    bands = (float(low), float(high))
    for a in analyses.values():
        if "radius_post" not in a:
            continue
        halves = np.array_split(a["radius_post"], 2)
        a["crossings"] = [ps.traversals(half, bands) for half in halves]
        a["mobility_pass"] = bool(all(c >= ps.MIN_CROSSINGS for c in a["crossings"]))
    return {"low_25": bands[0], "high_75": bands[1]}


def d4c_export(result, size):
    """Per-block sums for the D4c observable. Blocks are contiguous sweep ranges (amendment 2, sidecar_d4c).

    Every block reports its count, D and, per momentum, the additive sums U_plus, U_minus and M, so that
    any reader can pool the blocks. C is formed only when |D| > 1e-12 (the 24I stability threshold). A block
    with count 0 or |D| <= 1e-12 is held and reports C as null (#847 P3-F1, P3-F4; #700, #857).
    """
    blocks = []
    for b in range((len(result["rows"]) - BURN) // size):
        lo = BURN + b * size + 1
        hi = BURN + (b + 1) * size
        mask = (result["side_ids"] >= lo) & (result["side_ids"] <= hi)
        count = int(np.sum(mask))
        agg = sc.aggregate(result["side_rows"][mask])
        if count == 0:
            status = "HOLD-EMPTY-BLOCK"
        elif not agg["C_formed"]:
            status = "HOLD-ZERO-DENOMINATOR"
        else:
            status = "OK"
        blocks.append({
            "block": b, "first_sample_index": lo, "last_sample_index": hi, "count": count, "status": status,
            "D": pair(agg["D"]),
            "momenta": [{"p": float(m["p"]), "U_plus": matrix_pairs(m["U_plus"]),
                         "U_minus": matrix_pairs(m["U_minus"]), "M": pair(m["M"]),
                         "C": None if m["C"] is None else pair(m["C"])}
                        for m in agg["per_momentum"]],
        })
    return blocks


def host_record():
    try:
        load_start = read_load1()
    except OSError:
        load_start = None
    return {"platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__, "cpu_count": os.cpu_count(),
            "load1_at_start": load_start, "threads": 4}


def code_hashes():
    out = {}
    for name in CODE_FILES:
        path = os.path.join(HERE, name)
        out[name] = sha256_file(path) if os.path.exists(path) else None
    return out


def null_nonfinite(value, path="results"):
    """A copy of value with every NaN or infinity replaced by null. Returns (copy, paths replaced)."""
    if isinstance(value, dict):
        out, found = {}, []
        for key, item in value.items():
            out[key], sub = null_nonfinite(item, f"{path}.{key}")
            found.extend(sub)
        return out, found
    if isinstance(value, (list, tuple)):
        out, found = [], []
        for index, item in enumerate(value):
            clean, sub = null_nonfinite(item, f"{path}[{index}]")
            out.append(clean)
            found.extend(sub)
        return out, found
    if isinstance(value, np.ndarray):
        return null_nonfinite(value.tolist(), path)
    if isinstance(value, (complex, np.complexfloating)):
        parts = [float(value.real), float(value.imag)]
        return (parts, []) if all(math.isfinite(part) for part in parts) else (None, [path])
    if isinstance(value, (float, np.floating)):
        return (float(value), []) if math.isfinite(float(value)) else (None, [path])
    return value, []


def finish(env, results):
    """Write results.json. A non-finite number anywhere is recorded as null and the run is INCOMPLETE,
    so that a stray NaN can never cost the record of the run (#847 P1-F2 class)."""
    clean, found = null_nonfinite(results)
    if found:
        clean["reasons"] = ["non-finite numbers recorded as null, so the run is not a verdict: "
                            + ", ".join(found[:6])] + list(clean.get("reasons") or [])
        clean["verdict"] = "INCOMPLETE"
    write_atomic(os.path.join(env.out_dir, "results.json"), dump_strict(clean, indent=2) + "\n")
    env.emit("PILOT-RESULT " + dump_strict({"verdict": clean["verdict"], "reasons": clean["reasons"]}))
    env.emit("PILOT-RESULT-JSON " + dump_strict(clean))
    return clean


def host_gate(env):
    """Memory, then load1, before the pre-flight and before each chunk (amendment 1 host guards, #847 P2-F4)."""
    verdict = env.guard.memory_ok()
    if verdict != "ok":
        return verdict
    return env.guard.load_ok()


AMENDMENTS = ("pilot/amendment_1.json (4e9b647)", "pilot/amendment_2.json", "pilot/amendment_3.json",
              "pilot/amendment_4.json", "pilot/amendment_5.json")


def main(env=None):
    env = env or Env(os.environ.get("PILOT_OUT") or os.path.join(HERE, "runs"))
    specs = start_specs()
    results = {"lane": "wave25_D_su5_readiness/pilot", "gate": "pilot/design_gate.json (bedd0ae)",
               "amendments": list(AMENDMENTS),
               "host": host_record(), "code_sha256": code_hashes(), "guards": None}
    gate = host_gate(env)
    if gate != "ok":
        results.update(verdict="INCOMPLETE", reasons=[gate + " before pre-flight"], preflight=None)
        results["guards"] = guard_summary(env)
        return finish(env, results)
    preflight_pass, pre_record = preflight_stage(env)
    results["preflight"] = {"passed": preflight_pass, "verdict": pre_record["verdict"],
                            "cpu_s": pre_record["cpu_seconds"]}
    if not preflight_pass:
        results.update(verdict="INCOMPLETE", reasons=["N = 5 pre-flight FAIL is a blocker"], regression=None,
                       starts=None, agreement=None, d4c_export=None, ledger_cpu_s=env.ledger.used)
        results["guards"] = guard_summary(env)
        return finish(env, results)
    regression = run_chain(specs["regression_n4"], env)
    regression_result = regression_check(regression)
    results["regression"] = regression_result
    if not regression_result["pass"]:
        results.update(verdict="INCOMPLETE", reasons=["N = 4 regression FAIL or stopped: blocks the SU(5) starts"],
                       starts=None, agreement=None, d4c_export=None, ledger_cpu_s=env.ledger.used)
        results["guards"] = guard_summary(env)
        return finish(env, results)
    spread = run_chain(specs["spread"], env)
    chains = {"spread": spread}
    if spread["status"] == "COMPLETE":
        chains["near_commuting"] = run_chain(specs["near_commuting"], env)
    analyses = {}
    for name in ("spread", "near_commuting"):
        if name in chains:
            analyses[name] = analyse_start(chains[name])
        else:
            analyses[name] = {"status": "NOT-RUN", "qualifies": False, "snr_min": None, "ward_pass": False,
                              "numerical_pass": False, "mobility_pass": False, "n_post": 0, "B": None,
                              "nominal": None, "double": None}
    mob = mobility(analyses)
    agree = None
    if analyses["spread"]["nominal"] and analyses["near_commuting"]["nominal"]:
        agree = ps.agreement(analyses["spread"]["nominal"], analyses["near_commuting"]["nominal"])
    verdict, reasons = ps.decide(
        preflight_pass=preflight_pass, regression_pass=bool(regression_result["pass"]),
        starts={name: {"status": a["status"], "qualifies": a["qualifies"], "snr_min": a["snr_min"],
                       "ward_pass": a["ward_pass"], "numerical_pass": a["numerical_pass"],
                       "mobility_pass": a.get("mobility_pass", False)} for name, a in analyses.items()},
        agree_pass=bool(agree and agree["pass"]))
    export = {}
    for name, chain in chains.items():
        if analyses[name]["B"] is not None:
            export[name] = d4c_export(chain, analyses[name]["B"])
    results.update(verdict=verdict, reasons=reasons, mobility_bands=mob,
                   starts={name: {k: v for k, v in a.items() if k != "radius_post"} for name, a in analyses.items()},
                   agreement=agree, d4c_export=export, ledger_cpu_s=env.ledger.used,
                   limits=LIMITS)
    results["guards"] = guard_summary(env)
    return finish(env, results)


def guard_summary(env):
    return {"min_mem_available_bytes": env.guard.min_available, "max_load1": env.guard.max_load,
            "max_peak_rss_bytes": env.guard.max_peak, "final_estimate_bytes": env.guard.estimate,
            "events": env.guard.events}


LIMITS = [
    "One N = 5 chain per start: no volume or N scaling beyond N = 5.",
    "Two starts test agreement, which is necessary for ergodicity but not sufficient.",
    "The phase is compared with the projection only, not with a physics expectation.",
    "Numerical pilot only (Erratum 62): no Link 2 physics credit.",
    "tau uses the four frozen columns phase_real, phase_imag, S_B and R (gate bedd0ae).",
    "A GO allows a scale-up design, not a GPU launch.",
]


if __name__ == "__main__":
    main()
