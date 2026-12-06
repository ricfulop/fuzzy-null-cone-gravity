"""Tests for the pilot driver (run_pilot.py). No production sampling. The only chains run here are
N = 2 mechanics checks and one fake-clock run; their outputs go to a temporary folder inside this
folder, which the module removes at teardown.

Run from this folder with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
    python3 -m pytest -p no:cacheprovider -W error -v
"""
import json
import os
import re
import shutil
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vendor"))

import run_pilot as rp  # noqa: E402
import sidecar as sc  # noqa: E402
from kernel.model import Model  # noqa: E402

TMP = os.path.join(HERE, ".test_tmp")


@pytest.fixture(scope="module", autouse=True)
def _cleanup():
    yield
    shutil.rmtree(TMP, ignore_errors=True)
    for root, dirs, files in os.walk(HERE):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for name in dirs:
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)


def fresh_dir(name):
    path = os.path.join(TMP, name)
    shutil.rmtree(path, ignore_errors=True)
    os.makedirs(path)
    return path


def quiet_env(out, clock=lambda: 0.0):
    return rp.Env(out, clock=clock, sleep=lambda seconds: None, read_mem=lambda: 1e12,
                  read_load=lambda: 1.0, peak=lambda: 1e8, emit=lambda text: None)


def read_json(name):
    with open(os.path.join(HERE, name), "r", encoding="utf-8") as handle:
        return json.load(handle)


# ----------------------------------------------------------------- schedule

def test_next_stop_schedule_includes_960_and_1200():
    assert rp.next_stop(0.0, 2400.0) == 300.0
    assert rp.next_stop(300.0, 2400.0) == 600.0
    assert rp.next_stop(900.0, 2400.0) == 960.0
    assert rp.next_stop(960.0, 2400.0) == 1200.0
    assert rp.next_stop(1200.0, 2400.0) == 1500.0
    assert rp.next_stop(2100.0, 2400.0) == 2400.0


def test_next_stop_without_budget_is_every_300_seconds():
    assert rp.next_stop(0.0, None) == 300.0
    assert rp.next_stop(300.0, None) == 600.0
    assert rp.next_stop(599.5, None) == 600.0


# ----------------------------------------------------------------- guards and ledger

def test_memory_guard_backs_off_five_times_then_stops():
    sleeps = []
    guard = rp.Guard(read_mem=lambda: 1.0e9, read_load=lambda: 1.0, sleep=sleeps.append)
    assert guard.memory_ok() == "MEMORY-BACKOFF"
    assert sleeps == [60.0] * 5


def test_memory_guard_recovers_when_memory_returns():
    values = iter([1.0e9, 1.0e9, 4.0e9])
    sleeps = []
    guard = rp.Guard(read_mem=lambda: next(values), read_load=lambda: 1.0, sleep=sleeps.append)
    assert guard.memory_ok() == "ok"
    assert sleeps == [60.0, 60.0]


def test_load_guard_backs_off_then_stops_and_recovers():
    sleeps = []
    guard = rp.Guard(read_mem=lambda: 1e12, read_load=lambda: 20.0, sleep=sleeps.append)
    assert guard.load_ok() == "LOAD-BACKOFF"
    assert len(sleeps) == 5
    values = iter([20.0, 3.0])
    later = []
    recovering = rp.Guard(read_mem=lambda: 1e12, read_load=lambda: next(values), sleep=later.append)
    assert recovering.load_ok() == "ok"
    assert later == [60.0]


def test_memory_estimate_keeps_the_start_floor_and_never_shrinks():
    guard = rp.Guard(read_mem=lambda: 1e12, read_load=lambda: 1.0, sleep=lambda seconds: None)
    assert guard.estimate == 1.5e9
    guard.record_peak(0.12e9)            # a small first chunk must not shrink the start floor (#847 P2-F2)
    assert guard.estimate == 1.5e9
    guard.record_peak(2.0e9)
    assert guard.estimate == pytest.approx(3.0e9)
    guard.record_peak(1.0e9)
    assert guard.estimate == pytest.approx(3.0e9)


def test_unreadable_host_readings_stop_the_run_without_sleeping():
    sleeps = []
    guard = rp.Guard(read_mem=lambda: rp.read_mem_available(os.path.join(HERE, "no_such_meminfo")),
                     read_load=lambda: 1.0, sleep=sleeps.append)
    assert guard.memory_ok() == "MEMORY-UNREADABLE"
    guard = rp.Guard(read_mem=lambda: 1e12, read_load=lambda: float("nan"), sleep=sleeps.append)
    assert guard.load_ok() == "LOAD-UNREADABLE"
    assert sleeps == []


def test_peak_rss_converts_to_bytes_per_platform():
    import resource

    raw = float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    assert rp.peak_rss_bytes("darwin") == pytest.approx(raw, rel=1e-3)
    assert rp.peak_rss_bytes("linux") == pytest.approx(raw * 1024.0, rel=1e-3)


def test_meminfo_parser_reads_memavailable_in_bytes():
    path = os.path.join(fresh_dir("meminfo"), "meminfo")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("MemTotal:       127000000 kB\nMemAvailable:   14680064 kB\n")
    assert rp.read_mem_available(path) == pytest.approx(14680064 * 1024.0)


def test_meminfo_parser_refuses_a_file_without_memavailable():
    path = os.path.join(fresh_dir("meminfo_missing"), "meminfo")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("MemTotal:       127000000 kB\n")
    with pytest.raises(RuntimeError):
        rp.read_mem_available(path)


def test_meminfo_parser_refuses_a_missing_file_as_a_runtime_error():
    # macOS has no /proc/meminfo: the guard must refuse, not crash with an unhandled FileNotFoundError (#847 P2-F4)
    with pytest.raises(RuntimeError):
        rp.read_mem_available(os.path.join(HERE, "no_such_meminfo"))


def test_ledger_counts_and_refuses_overrun():
    ledger = rp.Ledger(7200.0)
    ledger.add(5000.0)
    assert ledger.remaining() == pytest.approx(2200.0)
    ledger.add(2300.0)
    assert ledger.remaining() < 0


class _Ticker:
    """A process clock that moves only when a test spends CPU on it."""

    def __init__(self):
        self.t = 0.0

    def __call__(self):
        return self.t

    def spend(self, seconds):
        self.t += seconds


def _sweeps_cost(monkeypatch, ticker, cost):
    """Replace Chain.sweep_once with a sweep that spends `cost` CPU seconds on the ticker."""
    def sweep_once(self):
        ticker.spend(cost)
        self.sweep += 1
        return [0.0] * len(rp.ROW_FIELDS), None

    monkeypatch.setattr(rp.Chain, "sweep_once", sweep_once)


def _ticked_env(out, ticker, read_mem=lambda: 1e12, read_load=lambda: 1.0):
    return rp.Env(out, clock=ticker, sleep=lambda seconds: None, read_mem=read_mem, read_load=read_load,
                  peak=lambda: 1e8, emit=lambda text: None)


def _spec(name, **changes):
    spec = {"name": name, "n": 5, "seed": 3, "init": "spread", "h0": 0.08, "sidecar": False,
            "cpu_budget": None, "sweep_limit": None, "tau_check": False}
    spec.update(changes)
    return spec


def test_reserve_is_per_size_and_includes_the_largest_tail():
    ledger = rp.Ledger(10.0)
    assert ledger.reserve(5) == 0.0          # nothing measured yet: the first sweep of a size is not reserved
    ledger.record_sweep(4, 0.2)
    ledger.record_sweep(5, 0.4)
    ledger.record_sweep(5, 0.3)              # the largest measured sweep is kept
    ledger.record_tail(0.1)
    assert ledger.reserve(5) == pytest.approx(rp.SWEEP_MARGIN * (0.4 + 0.1))
    assert ledger.reserve(4) == pytest.approx(rp.SWEEP_MARGIN * (0.2 + 0.1))
    assert ledger.reserve(3) == 0.0


def test_a_sweep_whose_cost_would_cross_the_cap_is_not_started(monkeypatch):
    # basalt #9123, R1: with a cap of 1.0 and 0.60 CPU s per sweep the old check ended at 1.20
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 0.6)
    env = _ticked_env(fresh_dir("reserve_cap"), ticker)
    env.ledger = rp.Ledger(1.0)
    result = rp.run_chain(_spec("reserve_cap"), env)
    assert result["status"] == "BUDGET-STOP"
    assert result["sweeps"] == 1
    assert result["chunks"] == 1
    assert env.ledger.used <= 1.0


def test_a_start_that_cannot_finish_its_sweeps_under_the_cap_is_budget_stop(monkeypatch):
    # basalt #9123, R2c: a sweep_limit of 2 at a cap of 1.0 returned COMPLETE with 1.20 on the ledger
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 0.6)
    env = _ticked_env(fresh_dir("limit_cap"), ticker)
    env.ledger = rp.Ledger(1.0)
    result = rp.run_chain(_spec("limit_cap", sweep_limit=2), env)
    assert result["status"] == "BUDGET-STOP"
    assert env.ledger.used <= 1.0


def test_a_budget_equal_to_the_cap_does_not_overshoot_it(monkeypatch):
    # basalt #9123, R2a: a budget of 1.0 with a cap of 1.0 returned COMPLETE with 1.20 on the ledger
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 0.6)
    env = _ticked_env(fresh_dir("budget_cap"), ticker)
    env.ledger = rp.Ledger(1.0)
    result = rp.run_chain(_spec("budget_cap", cpu_budget=1.0), env)
    assert result["status"] == "BUDGET-STOP"
    assert env.ledger.used <= 1.0


def test_a_load_back_off_does_not_let_the_ledger_pass_the_cap(monkeypatch):
    # basalt #9123, R2b: a cap of 310 with 160 CPU s per sweep ended at 320 when the next load reading backed off
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 160.0)
    loads = iter([1.0])
    env = _ticked_env(fresh_dir("load_cap"), ticker, read_load=lambda: next(loads, 20.0))
    env.ledger = rp.Ledger(310.0)
    result = rp.run_chain(_spec("load_cap"), env)
    assert result["status"] == "BUDGET-STOP"
    assert env.ledger.used <= 310.0


def test_guards_that_spend_cpu_do_not_turn_a_finished_start_into_budget_stop(monkeypatch):
    # basalt #9123, R3: cpu_used was read before the gates, so a gate that spent CPU at the budget gave BUDGET-STOP
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 299.99)
    gates = {"memory": 0}

    def memory_gate():
        gates["memory"] += 1
        if gates["memory"] > 1:              # every gate reading after the first spends 0.03 CPU s
            ticker.spend(0.03)
        return 1e12

    env = _ticked_env(fresh_dir("stale_cpu"), ticker, read_mem=memory_gate)
    result = rp.run_chain(_spec("stale_cpu", cpu_budget=600.0), env)
    assert result["status"] == "COMPLETE"
    assert result["chunks"] == 1
    assert result["cpu_s"] >= 600.0


def test_every_cpu_second_of_a_chain_is_charged_exactly_once(monkeypatch):
    # basalt #9123, R4: the load gate, the chunk write and the checkpoint sat outside the ledger
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 0.5)

    def load_gate():
        ticker.spend(0.1)
        return 1.0

    env = _ticked_env(fresh_dir("charged_once"), ticker, read_load=load_gate)
    write = env.write_chunk

    def slow_write(*args, **kwargs):
        ticker.spend(0.25)
        return write(*args, **kwargs)

    env.write_chunk = slow_write
    result = rp.run_chain(_spec("charged_once", cpu_budget=3.0), env)
    assert result["status"] == "COMPLETE"
    assert env.ledger.used == pytest.approx(ticker.t)      # no flush: run_chain charges its own exit (M2)
    assert env.ledger.used == pytest.approx(0.1 + 3.0 + 0.25)


def test_the_preflight_protocol_and_its_record_are_charged(monkeypatch):
    ticker = _Ticker()

    def protocol(n, rng):
        ticker.spend(3.0)
        return {"all_pass": True, "negative_control_fails_on_every_config": True}

    real_write = rp.write_atomic

    def slow_write(path, text):
        ticker.spend(0.5)
        return real_write(path, text)

    monkeypatch.setattr(rp.pre, "run_protocol", protocol)
    monkeypatch.setattr(rp, "write_atomic", slow_write)
    env = _ticked_env(fresh_dir("preflight_charge"), ticker)
    passed, record = rp.preflight_stage(env)
    assert passed is True
    assert record["verdict"] == "PREFLIGHT-PASS"
    assert env.ledger.used == pytest.approx(3.5)


def test_an_exit_before_the_first_sweep_charges_the_cpu_already_spent():
    # basalt #9243, M2: CPU between the last charge and an early exit (the start's set-up, in the probe) was lost
    ticker = _Ticker()
    env = _ticked_env(fresh_dir("early_exit"), ticker)
    env.ledger = rp.Ledger(1.0)
    env.ledger.add(0.9)
    ticker.spend(0.25)                        # the start's own set-up, before its first reading
    result = rp.run_chain(_spec("early_exit"), env)
    assert result["status"] == "BUDGET-STOP"
    assert result["sweeps"] == 0
    assert env.ledger.used == pytest.approx(1.15)


def test_cpu_a_gate_spends_before_a_budget_stop_is_charged(monkeypatch):
    # basalt #9243, M2: a gate that spent CPU after the last chunk left the ledger 0.03 short at the budget stop
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 299.99)
    gates = {"memory": 0}

    def memory_gate():
        gates["memory"] += 1
        if gates["memory"] > 1:              # every gate reading after the first spends 0.03 CPU s
            ticker.spend(0.03)
        return 1e12

    env = _ticked_env(fresh_dir("gate_then_budget"), ticker, read_mem=memory_gate)
    result = rp.run_chain(_spec("gate_then_budget", cpu_budget=600.0), env)
    assert result["status"] == "COMPLETE"
    assert ticker.t == pytest.approx(600.01)
    assert env.ledger.used == pytest.approx(ticker.t)


def test_a_start_with_less_than_one_reserved_sweep_left_does_not_read_the_host():
    # basalt #9243, M3: 8.9 CPU s used of 10.0, with 1.25 reserved for the next N = 5 sweep. The start must end
    # BUDGET-STOP before the memory and load gates, not LOAD-BACKOFF after them.
    ticker = _Ticker()
    reads = {"memory": 0, "load": 0}

    def read_mem():
        reads["memory"] += 1
        return 1e12

    def read_load():
        reads["load"] += 1
        return 20.0

    env = _ticked_env(fresh_dir("reserve_before_gates"), ticker, read_mem=read_mem, read_load=read_load)
    env.ledger = rp.Ledger(10.0)
    env.ledger.record_sweep(5, 1.0)          # reserve(5) = 1.25 x (1.0 + 0.0)
    env.ledger.add(8.9)
    result = rp.run_chain(_spec("reserve_before_gates"), env)
    assert result["status"] == "BUDGET-STOP"
    assert result["sweeps"] == 0
    assert result["chunks"] == 0
    assert reads == {"memory": 0, "load": 0}
    assert env.ledger.used == pytest.approx(8.9)


def test_the_chunk_start_is_read_once_after_the_gates(monkeypatch):
    # basalt #9243, M5: two readings after the gates could straddle a stop point, and the start then went back
    # through the gates for a chunk that had not begun. This clock moves only once the load gate has run.
    ticker = _Ticker()
    _sweeps_cost(monkeypatch, ticker, 0.5)
    state = {"armed": False, "loads": 0}
    eps = 0.001

    def clock():
        if state["armed"]:
            ticker.spend(eps)                # each reading after the load gate moves the clock by eps
        return ticker()

    def read_load():
        state["loads"] += 1
        if not state["armed"]:
            ticker.t = 300.0 - 1.5 * eps     # the next two readings are 299.9995 and 300.0005
            state["armed"] = True
        return 1.0

    env = rp.Env(fresh_dir("read_once"), clock=clock, sleep=lambda seconds: None, read_mem=lambda: 1e12,
                 read_load=read_load, peak=lambda: 1e8, emit=lambda text: None)
    result = rp.run_chain(_spec("read_once", sweep_limit=1), env)
    assert result["status"] == "COMPLETE"
    assert result["chunks"] == 1
    assert state["loads"] == 1


# ----------------------------------------------------------------- strict JSON, chunks and manifest

def test_dump_strict_refuses_nan_and_writes_complex_pairs():
    with pytest.raises(ValueError):
        rp.dump_strict({"x": float("nan")})
    assert json.loads(rp.dump_strict({"z": 1 + 2j}))["z"] == [1.0, 2.0]


def test_run_chain_writes_chunk_files_that_verify_on_a_fake_clock():
    out = fresh_dir("fake_clock")
    ticks = {"t": 0.0}

    def clock():
        ticks["t"] += 0.05
        return ticks["t"]

    env = quiet_env(out, clock=clock)
    spec = {"name": "fake", "n": 2, "seed": 31, "init": "spread", "h0": 0.08, "sidecar": False,
            "cpu_budget": 2.0, "sweep_limit": None, "tau_check": False}
    result = rp.run_chain(spec, env)
    assert result["status"] == "COMPLETE"
    assert result["sweeps"] > 10
    assert result["cpu_s"] >= 2.0
    chunks = env.manifest["chunks"]
    assert chunks, "at least one chunk file must be written"
    with open(os.path.join(out, "manifest.json"), "r", encoding="utf-8") as handle:
        assert json.load(handle)["chunks"] == chunks
    stored = []
    for entry in chunks:
        path = os.path.join(out, entry["file"])
        assert rp.sha256_file(path) == entry["sha256"]
        with np.load(path, allow_pickle=False) as data:
            stored.append(data["rows"])
    assert np.array_equal(np.vstack(stored), result["rows"])


def test_tampering_with_a_chunk_changes_its_sha256():
    out = fresh_dir("tamper")
    env = quiet_env(out)
    rows = np.ones((4, len(rp.ROW_FIELDS)))
    base = env.write_chunk("tamper", 0, rows, np.zeros((0, sc.ROW_LENGTH), complex), np.zeros(0, int),
                           np.zeros((10, 24)), {"start": "tamper"})
    entry = env.manifest["chunks"][-1]
    path = os.path.join(out, base)
    assert entry["file"] == base
    assert rp.sha256_file(path) == entry["sha256"]
    with open(path, "ab") as handle:
        handle.write(b"\x00")
    assert rp.sha256_file(path) != entry["sha256"]


# ----------------------------------------------------------------- sampler mechanics

def test_initial_positions_follow_the_frozen_seeds():
    d = 24
    spread = rp.initial_positions("spread", np.random.default_rng(rp.SEED_SPREAD), 5, d)
    assert np.array_equal(spread, np.random.default_rng(51001).normal(0, 0.45, (10, d)))
    near = rp.initial_positions("near_commuting", np.random.default_rng(rp.SEED_NEAR_COMMUTING), 5, d)
    ref = np.random.default_rng(51002)
    expected = ref.normal(0, 0.18, (10, d))
    expected[:, -4:] += ref.normal(0, 0.85, (10, 4))
    assert np.array_equal(near, expected)


def test_refresh_shortcut_matches_a_direct_kernel_evaluation():
    model = Model(5)
    rng = np.random.default_rng(5)
    x = rng.normal(0, 0.45, (10, model.d))
    chain = rp.Chain(model, x, rng, 0.048, False)
    chain._refresh()
    direct = model.evaluate(chain.x)
    assert chain.state[3] == pytest.approx(direct[3], rel=1e-9)
    assert chain.state[4] == pytest.approx(direct[4], rel=1e-9)
    assert chain.state[0] == pytest.approx(direct[0], rel=1e-9, abs=1e-8)
    scale = np.max(np.abs(direct[1]))
    assert np.max(np.abs(chain.state[1] - direct[1])) <= 1e-7 * scale
    assert np.max(np.abs(chain.state[2] - direct[2])) <= 1e-9 * np.max(np.abs(direct[2]))


def test_refresh_gradient_formula_detects_a_wrong_scaling():
    model = Model(5)
    rng = np.random.default_rng(5)
    x = rng.normal(0, 0.45, (10, model.d))
    state = model.evaluate(x)
    _, boson_gradient = model.boson(x, model.adjoint(x))
    t = 1.3
    direct = model.evaluate(t * x)[1]
    scale = np.max(np.abs(direct))
    right = t**3 * boson_gradient + (state[1] - boson_gradient) / t
    wrong = t**2 * boson_gradient + (state[1] - boson_gradient) / t
    assert np.max(np.abs(right - direct)) <= 1e-7 * scale
    assert np.max(np.abs(wrong - direct)) > 1e-2 * scale


def test_sampler_mechanics_on_a_small_chain_are_well_formed():
    model = Model(2)
    rng = np.random.default_rng(21)
    x = rng.normal(0, 0.45, (10, model.d))
    chain = rp.Chain(model, x, rng, 0.08, False)
    rows = []
    for _ in range(30):
        row, side = chain.sweep_once()
        assert side is None
        rows.append(row)
    rows = np.array(rows)
    assert rows.shape == (30, len(rp.ROW_FIELDS))
    assert set(np.unique(rows[:, 2])) <= {0.0, 1.0}
    assert np.all(rows[:, 8] > 0)
    assert np.all(rows[:, 6] > 0)
    assert np.all(np.abs(np.hypot(rows[:, 0], rows[:, 1]) - 1.0) < 1e-9)
    assert chain.sweep == 30


# ----------------------------------------------------------------- checkpoint and regression

def _post_rows(phase_real):
    n_post = len(phase_real)
    rows = np.zeros((rp.BURN + n_post, len(rp.ROW_FIELDS)))
    rows[rp.BURN:, 0] = phase_real
    rows[:, 6] = 432.0
    rows[:, 8] = 3.0 + 0.1 * np.random.default_rng(9).standard_normal(len(rows))
    return rows


def test_tau_checkpoint_passes_iid_and_blocks_slow_mixing():
    iid = _post_rows(np.random.default_rng(4).standard_normal(1500))
    ok = rp.tau_checkpoint(iid, cpu_used=960.0, sweeps_done=2100)
    assert ok["status"] == "PASS"
    assert ok["low_rows"] is False
    assert ok["n_post_projection"] == int(np.floor(2400.0 / (960.0 / 2100.0))) - 600
    noise = np.random.default_rng(6).standard_normal(1500)
    slow = np.zeros(1500)
    for t in range(1, 1500):
        slow[t] = 0.995 * slow[t - 1] + noise[t]
    bad = rp.tau_checkpoint(_post_rows(slow), cpu_used=960.0, sweeps_done=2100)
    assert bad["status"] == "BLOCKED-MIXING"
    assert bad["tau_max"] > bad["tau_star"]


def test_tau_checkpoint_flags_fewer_than_a_thousand_rows():
    short = _post_rows(np.random.default_rng(2).standard_normal(400))
    assert rp.tau_checkpoint(short, cpu_used=1200.0, sweeps_done=1900)["low_rows"] is True


def _regression_result(shift, seed=8):
    rng = np.random.default_rng(seed)
    rows = np.zeros((rp.BURN + 2400, len(rp.ROW_FIELDS)))
    assert rows.shape[0] == rp.REGRESSION_SWEEPS
    sd = 0.0167 * np.sqrt(2400)
    rows[rp.BURN:, 0] = rp.REG_REFERENCE_PHASE[0] + shift + sd * rng.standard_normal(2400)
    rows[rp.BURN:, 1] = rp.REG_REFERENCE_PHASE[1]
    rows[:, 6] = 432.0
    rows[:, 8] = 3.0 + 0.1 * rng.standard_normal(len(rows))
    return {"name": "regression_n4", "n": 4, "status": "COMPLETE", "rows": rows,
            "side_rows": np.zeros((0, sc.ROW_LENGTH), complex), "side_ids": np.zeros(0, int),
            "cpu_s": 450.0, "sweeps": rp.REGRESSION_SWEEPS, "h_final": 0.05, "checkpoint": None,
            "chunks": 2}


def test_regression_check_passes_at_the_reference_and_fails_when_shifted():
    assert rp.regression_check(_regression_result(0.0))["pass"] is True
    shifted = rp.regression_check(_regression_result(0.5))
    assert shifted["pass"] is False
    assert shifted["gap"] > shifted["limit"]


def test_regression_fails_when_the_chain_stops_early():
    result = _regression_result(0.0)
    result["status"] = "BUDGET-STOP"
    assert rp.regression_check(result)["pass"] is False


# ----------------------------------------------------------------- sidecar block export

def test_d4c_blocks_are_additive_and_hold_on_a_zero_denominator():
    model = Model(5)
    rng = np.random.default_rng(12)
    size = 50
    rows = np.zeros((rp.BURN + 2 * size, len(rp.ROW_FIELDS)))
    ids, side = [], []
    for block in range(2):
        for k in range(4):
            sweep = rp.BURN + block * size + 1 + 5 * k
            x = rng.normal(0, 0.45, (10, model.d))
            if block == 0:
                phase = np.exp(1j * rng.uniform(-0.3, 0.3))
            else:
                phase = 1.0 + 0j if k % 2 == 0 else -1.0 + 0j
            ids.append(sweep)
            side.append(sc.sidecar_row(x, model.basis, phase))
    result = {"rows": rows, "side_ids": np.array(ids), "side_rows": np.array(side)}
    exported = rp.d4c_export(result, size)
    assert [b["count"] for b in exported] == [4, 4]
    assert exported[0]["first_sample_index"] == rp.BURN + 1
    assert exported[0]["status"] == "OK"
    assert exported[1]["status"] == "HOLD-ZERO-DENOMINATOR"
    assert exported[1]["D"] == [0.0, 0.0]
    # Additive sums are kept on hold; only the ratio is null (#847 P3-F4, #857)
    assert [m["C"] for m in exported[1]["momenta"]] == [None] * len(sc.GRID)
    assert all({"U_plus", "U_minus", "M"} <= set(m) for m in exported[1]["momenta"])
    direct = sc.aggregate(np.array(side)[:4])
    assert exported[0]["D"] == pytest.approx([float(direct["D"].real), float(direct["D"].imag)], abs=1e-14)
    for k, item in enumerate(direct["per_momentum"]):
        expected = [float(item["C"].real), float(item["C"].imag)]
        assert exported[0]["momenta"][k]["C"] == pytest.approx(expected, abs=1e-14)


def test_d4c_export_holds_an_empty_block_instead_of_dividing():
    model = Model(5)
    x = np.random.default_rng(3).normal(0, 0.45, (10, model.d))
    rows = np.zeros((rp.BURN + 50, len(rp.ROW_FIELDS)))
    filled = {"rows": rows, "side_ids": np.array([rp.BURN + 1]),
              "side_rows": np.array([sc.sidecar_row(x, model.basis, 1.0 + 0j)])}
    assert rp.d4c_export(filled, 50)[0]["status"] == "OK"
    empty = {"rows": rows, "side_ids": np.zeros(0, int), "side_rows": np.zeros((0, sc.ROW_LENGTH), complex)}
    assert rp.d4c_export(empty, 50)[0]["status"] == "HOLD-EMPTY-BLOCK"


# ----------------------------------------------------------------- pre-launch defect regressions (#847, #689, #752, #857)

def _pool_exported(blocks):
    """Pool the exported additive sums of every block, as a reader of the export would."""
    def grid(entry):
        return np.array([[complex(*e) for e in row] for row in entry], dtype=complex)

    d = sum(complex(*block["D"]) for block in blocks)
    pooled = []
    for k in range(len(sc.GRID)):
        u_plus = sum(grid(block["momenta"][k]["U_plus"]) for block in blocks)
        u_minus = sum(grid(block["momenta"][k]["U_minus"]) for block in blocks)
        m = sum(complex(*block["momenta"][k]["M"]) for block in blocks)
        pooled.append(m / d - np.trace(u_minus @ u_plus) / d**2)
    return pooled


def test_exported_sums_pool_exactly_when_a_block_is_on_hold():
    # Dropping the held block would change the pooled ratio; keeping its sums does not (#700 fixture class).
    model = Model(5)
    rng = np.random.default_rng(14)
    size = 50
    rows = np.zeros((rp.BURN + 2 * size, len(rp.ROW_FIELDS)))
    ids, side = [], []
    for block in range(2):
        for k in range(4):
            sweep = rp.BURN + block * size + 1 + 5 * k
            x = rng.normal(0, 0.45, (10, model.d))
            if block == 0:
                phase = np.exp(1j * rng.uniform(-0.3, 0.3))
            else:
                phase = 1.0 + 0j if k % 2 == 0 else -1.0 + 0j
            ids.append(sweep)
            side.append(sc.sidecar_row(x, model.basis, phase))
    result = {"rows": rows, "side_ids": np.array(ids), "side_rows": np.array(side)}
    exported = rp.d4c_export(result, size)
    assert exported[1]["status"] == "HOLD-ZERO-DENOMINATOR"
    pooled = _pool_exported(exported)
    direct = sc.aggregate(np.array(side))
    for k, item in enumerate(direct["per_momentum"]):
        assert abs(pooled[k] - item["C"]) < 1e-10, k
    assert any(abs(m["M"][0]) > 0 or abs(m["M"][1]) > 0 for m in exported[1]["momenta"])


def test_tau_checkpoint_with_no_post_rows_is_undefined_and_serialises():
    # P1-F2: tau_max was inf here and crashed the strict JSON writer
    short = np.zeros((rp.BURN + 1, len(rp.ROW_FIELDS)))
    record = rp.tau_checkpoint(short, cpu_used=1200.0, sweeps_done=1900)
    assert record["status"] == "TAU-UNDEFINED"
    assert record["tau_max"] is None
    assert json.loads(rp.dump_strict(record))["tau_max"] is None


def test_tau_checkpoint_with_a_non_finite_series_is_undefined_not_passed():
    values = np.random.default_rng(3).standard_normal(1500)
    values[700] = np.nan
    record = rp.tau_checkpoint(_post_rows(values), cpu_used=960.0, sweeps_done=2100)
    assert record["status"] == "TAU-UNDEFINED"
    assert record["tau"]["phase_real"] is None
    assert json.loads(rp.dump_strict(record))["tau_max"] is None


def test_regression_with_a_non_finite_tau_fails():
    result = _regression_result(0.0)
    result["rows"][rp.BURN + 5, 0] = float("nan")
    assert rp.regression_check(result)["pass"] is False


def _start_result(post_phase, status="COMPLETE"):
    rng = np.random.default_rng(15)
    n_post = len(post_phase)
    rows = np.zeros((rp.BURN + n_post, len(rp.ROW_FIELDS)))
    rows[rp.BURN:, 0] = np.real(post_phase)
    rows[rp.BURN:, 1] = np.imag(post_phase)
    rows[:, 2] = 1.0
    rows[:, 6] = 432.0 + 0.5 * rng.standard_normal(len(rows))
    rows[:, 8] = 3.0 + 0.1 * rng.standard_normal(len(rows))
    return {"name": "t", "n": 5, "status": status, "rows": rows,
            "side_rows": np.zeros((0, sc.ROW_LENGTH), complex), "side_ids": np.zeros(0, int),
            "cpu_s": 2400.0, "sweeps": rp.BURN + n_post, "h_final": 0.05, "checkpoint": None, "chunks": 1}


def test_nominal_blocks_use_the_whole_post_burn_sample():
    # P1-F3: the nominal estimate was truncated to 2B blocks (8 of 9 here)
    phase = 0.5 + 0.1 * np.random.default_rng(16).standard_normal(450) + 0.0j
    analysis = rp.analyse_start(_start_result(phase))
    assert analysis["B"] == 50
    assert analysis["nominal"]["count"] == 9 and analysis["nominal"]["used"] == 450
    assert analysis["double"]["count"] == 4 and analysis["double"]["used"] == 400


def test_snr_min_fails_closed_when_the_double_snr_is_undefined():
    # P1-F4: an undefined double SNR was dropped and the minimum taken over the other one
    phase = 0.5 + 0.1 * np.random.default_rng(17).standard_normal(300) + 0.0j
    analysis = rp.analyse_start(_start_result(phase))
    assert analysis["nominal"]["count"] == 6
    assert analysis["double"] is None
    assert analysis["snr_min"] is None
    assert analysis["qualifies"] is False


def test_undefined_tau_in_a_start_is_tau_undefined_not_blocked_mixing():
    analysis = rp.analyse_start(_start_result(np.array([0.5 + 0.0j])))
    assert analysis["status"] == "TAU-UNDEFINED"
    assert analysis["snr_min"] is None
    nan_phase = 0.5 + 0.1 * np.random.default_rng(18).standard_normal(900) + 0.0j
    nan_phase[400] = np.nan
    analysis = rp.analyse_start(_start_result(nan_phase))
    assert analysis["status"] == "TAU-UNDEFINED"
    assert analysis["snr_min"] is None


def test_ledger_cap_inside_a_chunk_is_budget_stop_and_is_not_double_counted():
    # P2-F3 (cap inside a chunk stops the start) and P2-F1 (progress must not count the chunk twice)
    out = fresh_dir("cap_inside_chunk")
    ticks = {"t": 0.0}

    def clock():
        ticks["t"] += 0.05
        return ticks["t"]

    lines = []
    env = rp.Env(out, clock=clock, sleep=lambda seconds: None, read_mem=lambda: 1e12,
                 read_load=lambda: 3.25, peak=lambda: 1e8, emit=lines.append)
    env.ledger = rp.Ledger(1.0)
    spec = {"name": "cap", "n": 2, "seed": 31, "init": "spread", "h0": 0.08, "sidecar": False,
            "cpu_budget": 2.0, "sweep_limit": None, "tau_check": False}
    result = rp.run_chain(spec, env)
    assert result["status"] == "BUDGET-STOP"
    assert result["chunks"] == 1
    progress = [json.loads(line[len("PILOT-PROGRESS "):]) for line in lines if line.startswith("PILOT-PROGRESS ")]
    assert progress[-1]["ledger_cpu_s"] == round(env.ledger.used, 2)
    with np.load(os.path.join(out, env.manifest["chunks"][0]["file"]), allow_pickle=False) as data:
        meta = json.loads(data["metadata"].item())
    assert meta["mem_available_bytes"] == 1e12        # S-6: MemAvailable from the gate before this chunk (amendments 1 and 2)
    assert meta["load1"] == 3.25                      # the guard's reading, not a second global read (#847 P2-F4)


def test_host_gate_checks_load_as_well_as_memory():
    load_env = rp.Env(fresh_dir("gate_load"), clock=lambda: 0.0, sleep=lambda seconds: None,
                      read_mem=lambda: 1e12, read_load=lambda: 20.0, peak=lambda: 1e8, emit=lambda text: None)
    assert rp.host_gate(load_env) == "LOAD-BACKOFF"
    mem_env = rp.Env(fresh_dir("gate_mem"), clock=lambda: 0.0, sleep=lambda seconds: None,
                     read_mem=lambda: 1.0e9, read_load=lambda: 1.0, peak=lambda: 1e8, emit=lambda text: None)
    assert rp.host_gate(mem_env) == "MEMORY-BACKOFF"
    ok_env = rp.Env(fresh_dir("gate_ok"), clock=lambda: 0.0, sleep=lambda seconds: None,
                    read_mem=lambda: 1e12, read_load=lambda: 1.0, peak=lambda: 1e8, emit=lambda text: None)
    assert rp.host_gate(ok_env) == "ok"


def test_gate_caches_the_load_it_admitted():
    # basalt #1598, minor 2: the chunk metadata re-read the host outside load_ok()'s try/except (M-1).
    guard = rp.Guard(read_mem=lambda: 1e12, read_load=lambda: 2.5, sleep=lambda seconds: None)
    assert guard.load_ok() == "ok"
    assert guard.last_load == 2.5


def test_metadata_load1_is_the_gate_reading_and_is_never_reread(tmp_path):
    # M-1: a one-shot reader answers the gate once and raises on any later call. The chunk metadata must
    # use the cached gate reading, so the run completes and records 3.25.
    answers = iter([3.25])

    def one_shot_load():
        try:
            return next(answers)
        except StopIteration:
            raise OSError("loadavg is unreadable after the gate")

    out = fresh_dir("meta_load_cached")
    ticks = {"t": 0.0}

    def clock():
        ticks["t"] += 0.05
        return ticks["t"]

    lines = []
    env = rp.Env(out, clock=clock, sleep=lambda seconds: None, read_mem=lambda: 1e12,
                 read_load=one_shot_load, peak=lambda: 1e8, emit=lines.append)
    spec = {"name": "meta_load", "n": 2, "seed": 37, "init": "spread", "h0": 0.08, "sidecar": False,
            "cpu_budget": None, "sweep_limit": 3, "tau_check": False}
    result = rp.run_chain(spec, env)
    assert result["status"] != "LOAD-UNREADABLE"
    assert result["chunks"] == 1
    with np.load(os.path.join(out, env.manifest["chunks"][0]["file"]), allow_pickle=False) as data:
        meta = json.loads(data["metadata"].item())
    assert meta["load1"] == 3.25


def test_provenance_lists_every_amendment_on_disk():
    # M-2: amendment_3.json was missing from results["amendments"].
    listed = sorted(entry.split(" ")[0] for entry in rp.AMENDMENTS)
    on_disk = sorted("pilot/" + name for name in os.listdir(HERE)
                     if name.startswith("amendment_") and name.endswith(".json"))
    assert listed == on_disk


def _wired_main(monkeypatch, out, spread_status="COMPLETE", regression_shift=0.0):
    """main() end to end with only the two compute calls stubbed: the N = 5 pre-flight and the chains."""
    env = rp.Env(out, clock=lambda: 0.0, sleep=lambda seconds: None, read_mem=lambda: 1e12,
                 read_load=lambda: 1.0, peak=lambda: 1e8, emit=lambda text: None)
    monkeypatch.setattr(rp, "preflight_stage", lambda env: (True, {
        "verdict": "PREFLIGHT-PASS", "N5": {}, "seed": 0, "tolerance": 0.0, "phase_jump_limit": 0.0,
        "cpu_seconds": 0.0}))

    def fake_chain(spec, env):
        if spec["name"] == "regression_n4":
            return _regression_result(regression_shift)
        result = _start_result(0.5 + 0.1 * np.random.default_rng(21 if spec["name"] == "spread" else 22)
                               .standard_normal(2000) + 0.0j)
        result["name"] = spec["name"]
        if spec["name"] == "spread":
            result["status"] = spread_status
        return result

    monkeypatch.setattr(rp, "run_chain", fake_chain)
    return rp.main(env)


def test_main_wiring_with_stubbed_compute_writes_the_qualifying_verdict(monkeypatch):
    out = fresh_dir("main_wiring_pass")
    final = _wired_main(monkeypatch, out)
    assert final["preflight"]["passed"] is True
    assert final["regression"]["pass"] is True
    assert final["verdict"] == "PILOT-QUALIFIES", final["reasons"]
    with open(os.path.join(out, "results.json"), "r", encoding="utf-8") as handle:
        assert json.load(handle)["verdict"] == "PILOT-QUALIFIES"


def test_main_wiring_stops_when_the_regression_fails(monkeypatch):
    out = fresh_dir("main_wiring_regression")
    final = _wired_main(monkeypatch, out, regression_shift=0.5)
    assert final["verdict"] == "INCOMPLETE"
    assert final["starts"] is None


def test_main_wiring_reports_a_blocked_start_as_blocked_mixing(monkeypatch):
    out = fresh_dir("main_wiring_blocked")
    final = _wired_main(monkeypatch, out, spread_status="BLOCKED-MIXING")
    assert final["verdict"] == "PILOT-BLOCKED-MIXING"


def test_non_finite_results_are_nulled_and_the_run_is_incomplete():
    out = fresh_dir("finish_nonfinite")
    final = rp.finish(quiet_env(out), {"verdict": "PILOT-QUALIFIES", "reasons": ["x"],
                                       "value": float("nan"), "nested": {"z": complex(1.0, float("inf"))}})
    assert final["verdict"] == "INCOMPLETE"
    assert final["value"] is None
    assert final["nested"]["z"] is None
    with open(os.path.join(out, "results.json"), "r", encoding="utf-8") as handle:
        assert json.load(handle)["verdict"] == "INCOMPLETE"


def test_finite_results_pass_through_and_complex_values_become_pairs():
    out = fresh_dir("finish_clean")
    final = rp.finish(quiet_env(out), {"verdict": "PILOT-QUALIFIES", "reasons": ["ok"], "z": complex(1.0, 2.0)})
    assert final["verdict"] == "PILOT-QUALIFIES"
    assert final["z"] == [1.0, 2.0]


# ----------------------------------------------------------------- frozen constants and portability

def test_driver_constants_match_the_frozen_records():
    gate = read_json("design_gate.json")
    a1 = read_json("amendment_1.json")
    a2 = read_json("amendment_2.json")
    conv = gate["conventions"]
    assert rp.H0_PILOT == conv["h_initial"] == 0.048
    assert rp.BURN == conv["warmup_sweeps"] == 600
    assert conv["ward_target_4SB"] == 18 * (rp.PILOT_N**2 - 1) == 432
    assert gate["starts"]["spread"]["seed"] == rp.SEED_SPREAD
    assert gate["starts"]["near_commuting"]["seed"] == rp.SEED_NEAR_COMMUTING
    assert gate["budget"]["per_start_cpu_s"] == rp.PER_START_CPU_S == 2400
    assert gate["budget"]["chunk_cpu_s"] == rp.CHUNK_CPU_S == 300
    assert gate["budget"]["ledger_cap_cpu_s"] == rp.LEDGER_CAP_CPU_S == 7200
    assert gate["checkpoint"]["at_cpu_s"] == rp.CHECKPOINT_CPU_S == 960
    estimate = re.match(r"([0-9.e+]+)", a1["memory_guard"]["estimated_peak_rss_bytes"]).group(1)
    assert float(estimate) == rp.MEM_ESTIMATE_INITIAL == 1.5e9
    assert rp.LOAD_LIMIT == 16.0
    assert sc.GRID == tuple(a1["sidecar_D4c"]["momentum_grid"])
    assert a2["regression_n4"]["seed"] == rp.SEED_REGRESSION
    assert a2["regression_n4"]["h0"] == rp.H0_REGRESSION
    assert tuple(a2["regression_n4"]["reference_phase_complex"]) == rp.REG_REFERENCE_PHASE
    assert a2["regression_n4"]["reference_phase_se"] == rp.REG_REFERENCE_SE


def test_driver_has_no_absolute_host_paths():
    with open(os.path.join(HERE, "run_pilot.py"), "r", encoding="utf-8") as handle:
        text = handle.read()
    for fragment in ("/Users/", "/opt/homebrew", "/private/tmp", "/Volumes/"):
        assert fragment not in text
