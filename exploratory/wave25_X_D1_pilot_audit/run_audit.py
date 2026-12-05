"""Execute Probes P1-P4 of the Wave 25 X-D1-Pilot pre-launch audit against pinned commit 5fc8892.

Extracts all 10 pinned files from git commit 5fc8892 into an isolated temporary directory,
verifies every SHA-256 hash fail-closed against design_gate.json, and executes independent
parity and adversarial pre-launch probes with zero SU(5) HMC sweeps and $0 remote spend.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from independent_ikkt import (
    IndependentIKKTModel,
    independent_blocked_jackknife,
    independent_d4c_row,
    independent_geyer_tau,
    su_n_orthonormal_basis,
)
from verdict import compute_verdict

AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent.parent
TRACK_24I_SU4_PATH = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
    "wave24-track24i-ikkt-unpolarized-reweighting-preflight-2026-12-04/su4.json"
)


def _extract_pinned_target(gate: dict[str, Any], tmpdir: Path) -> Path:
    commit = gate["target"]["commit"]
    pins: dict[str, str] = gate["pinned_target_sha256"]
    for rel_path, expected_sha in pins.items():
        blob = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "show", f"{commit}:{rel_path}"]
        )
        got_sha = hashlib.sha256(blob).hexdigest()
        if got_sha != expected_sha:
            raise RuntimeError(
                f"Pinned SHA-256 mismatch for {rel_path}: got {got_sha}, expected {expected_sha}"
            )
        dest = tmpdir / rel_path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(blob)
    return tmpdir / "exploratory" / "wave25_D_su5_readiness" / "pilot"


def _load_target_modules(pilot_dir: Path) -> dict[str, Any]:
    vendor_dir = str(pilot_dir / "vendor")
    pilot_str = str(pilot_dir)
    for p in (vendor_dir, pilot_str):
        if p not in sys.path:
            sys.path.insert(0, p)

    loaded: dict[str, Any] = {}
    for mod_name in ("pilot_stats", "sidecar", "preflight_n5", "run_pilot"):
        spec = importlib.util.spec_from_file_location(
            f"_target_{mod_name}", pilot_dir / f"{mod_name}.py"
        )
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[mod_name] = mod
        spec.loader.exec_module(mod)
        loaded[mod_name] = mod
    return loaded


def run_probe_p1(mods: dict[str, Any]) -> dict[str, Any]:
    """Probe P1: statistical parity + adversarial edge cases on pilot_stats & run_pilot."""
    ps = mods["pilot_stats"]
    rp = mods["run_pilot"]

    # 1. Exact parity on deterministic synthetic AR(1) series (direct O(n^2) vs FFT tau & jackknife)
    rng = np.random.default_rng(20261204)
    n_syn = 400
    ar = np.zeros(n_syn, dtype=np.float64)
    eps = rng.normal(0.0, 1.0, n_syn)
    for i in range(1, n_syn):
        ar[i] = 0.65 * ar[i - 1] + eps[i]
    tau_target = float(ps.geyer_tau(ar))
    tau_indep = independent_geyer_tau(ar)
    tau_abs_diff = abs(tau_target - tau_indep)

    phase_syn = np.exp(1j * (0.25 * ar + 0.1))
    ward_syn = 432.0 + 3.5 * ar
    blk_target = ps.blocked(phase_syn, ward_syn, 50)
    blk_indep = independent_blocked_jackknife(phase_syn, ward_syn, 50)
    blk_diffs = {
        "phase_re": abs(blk_target["phase"][0] - blk_indep["phase"][0]),
        "phase_im": abs(blk_target["phase"][1] - blk_indep["phase"][1]),
        "phase_se": abs(blk_target["phase_se"] - blk_indep["phase_se"]),
        "ward": abs(blk_target["ward"] - blk_indep["ward"]),
        "ward_se": abs(blk_target["ward_se"] - blk_indep["ward_se"]),
    }
    max_stat_parity_diff = max([tau_abs_diff, *blk_diffs.values()])

    # 2. Adversarial decide() probes: NaN snr_min, string bools, bool snr_min, empty starts
    good_start = {
        "status": "COMPLETE",
        "qualifies": True,
        "snr_min": 6.5,
        "ward_pass": True,
        "numerical_pass": True,
        "mobility_pass": True,
    }
    nan_start = dict(good_start, snr_min=float("nan"))
    nan_verdict, nan_reasons = ps.decide(
        preflight_pass=True,
        regression_pass=True,
        starts={"spread": nan_start, "near_commuting": good_start},
        agree_pass=True,
    )
    nan_bypass = nan_verdict == "PILOT-QUALIFIES"

    str_bool_verdict, _ = ps.decide(
        preflight_pass="False",
        regression_pass="False",
        starts={
            "spread": dict(good_start, ward_pass="False"),
            "near_commuting": good_start,
        },
        agree_pass="False",
    )
    str_bool_bypass = str_bool_verdict == "PILOT-QUALIFIES"

    empty_starts_exc: str | None = None
    try:
        ps.decide(preflight_pass=True, regression_pass=True, starts={}, agree_pass=True)
    except Exception as exc:  # noqa: BLE001
        empty_starts_exc = f"{type(exc).__name__}: {exc}"

    # 3. Odd nominal block-count truncation & d4c_export block mismatch in analyse_start
    # Construct 600 burn + 450 post rows (9 blocks of B=50); add high-frequency +-0.40 sweep
    # alternation so Geyer tau <= 1.0 -> B = 50, while block 9 (mean 0.85) differs from blocks 0..7 (mean 0.50).
    burn = rp.BURN
    n_post_odd = 450  # 9 * 50
    rows_odd = np.zeros((burn + n_post_odd, len(rp.ROW_FIELDS)), dtype=np.float64)
    hf_odd = np.tile([0.40, -0.40], n_post_odd // 2)
    block_means_odd = np.concatenate(
        [np.full(50, 0.48 if k % 2 == 0 else 0.52) for k in range(8)]
        + [np.full(50, 0.85)]
    )
    post_ph_re = block_means_odd + hf_odd
    rows_odd[burn:, 0] = post_ph_re
    rows_odd[burn:, 1] = 0.0
    rows_odd[burn:, 2] = 1.0
    rows_odd[burn:, 3] = 0.0
    rows_odd[burn:, 6] = 432.0
    rows_odd[burn:, 7] = 108.0
    rows_odd[burn:, 8] = np.tile([1.0, 2.0], n_post_odd // 2)
    # Build dummy sidecar rows for all 450 post sweeps
    side_rows_odd = np.zeros((n_post_odd, mods["sidecar"].ROW_LENGTH), dtype=np.complex128)
    side_rows_odd[:, 0] = post_ph_re
    side_ids_odd = np.arange(burn + 1, burn + n_post_odd + 1, dtype=int)
    fake_chain_odd = {
        "name": "spread",
        "n": 5,
        "status": "COMPLETE",
        "rows": rows_odd,
        "side_rows": side_rows_odd,
        "side_ids": side_ids_odd,
        "cpu_s": 100.0,
        "sweeps": burn + n_post_odd,
        "h_final": 0.048,
        "checkpoint": None,
        "chunks": 1,
    }
    an_odd = rp.analyse_start(fake_chain_odd)
    assert an_odd["B"] == 50 and an_odd["nominal"] is not None, f"unexpected B={an_odd['B']}"
    d4c_odd = rp.d4c_export(fake_chain_odd, an_odd["B"])
    expected_nominal_blocks = n_post_odd // an_odd["B"]
    actual_nominal_blocks = an_odd["nominal"]["count"]
    actual_d4c_blocks = len(d4c_odd)
    true_9blk_mean = float(np.mean(post_ph_re))
    reported_nom_mean = float(an_odd["nominal"]["phase"][0])
    odd_block_drop_defect = (
        actual_nominal_blocks != expected_nominal_blocks
        and actual_d4c_blocks == expected_nominal_blocks
    )

    # 4. snr_double = None silently ignored by snr_min in analyse_start!
    # Construct 8 blocks of B=50 where alternating blocks have means 0.48 and 0.52 (+-0.40 sweep alt):
    # -> every 2B block (size 100) has IDENTICAL mean 0.50 -> double.phase_se = 0 -> snr_double = None!
    # -> nominal (size 50) has nonzero SE -> snr_nominal is finite!
    n_post_alt = 400  # 8 * 50
    rows_alt = np.zeros((burn + n_post_alt, len(rp.ROW_FIELDS)), dtype=np.float64)
    sweep_alt = np.tile([0.40, -0.40], n_post_alt // 2)
    block_alt = np.concatenate([np.full(50, 0.48 if k % 2 == 0 else 0.52) for k in range(8)])
    rows_alt[burn:, 0] = block_alt + sweep_alt
    rows_alt[burn:, 1] = 0.0
    rows_alt[burn:, 2] = 1.0
    rows_alt[burn:, 6] = 432.0
    rows_alt[burn:, 7] = 108.0
    rows_alt[burn:, 8] = np.tile([1.0, 2.0], n_post_alt // 2)
    fake_chain_alt = {
        "name": "spread",
        "n": 5,
        "status": "COMPLETE",
        "rows": rows_alt,
        "side_rows": np.zeros((0, mods["sidecar"].ROW_LENGTH), dtype=np.complex128),
        "side_ids": np.zeros(0, dtype=int),
        "cpu_s": 100.0,
        "sweeps": burn + n_post_alt,
        "h_final": 0.048,
        "checkpoint": None,
        "chunks": 1,
    }
    an_alt = rp.analyse_start(fake_chain_alt)
    assert an_alt["B"] == 50, f"unexpected alt B={an_alt['B']}"
    snr_double_dropped_defect = (
        an_alt["snr_nominal"] is not None
        and an_alt["snr_double"] is None
        and an_alt["snr_min"] is not None
    )

    # 5. tau_checkpoint with post_count < 2 at cpu_now >= 1200 emits math.inf -> crashes dump_strict!
    rows_short = np.zeros((burn + 1, len(rp.ROW_FIELDS)), dtype=np.float64)
    cp_short = rp.tau_checkpoint(rows_short, cpu_used=1210.0, sweeps_done=burn + 1)
    tau_inf_crash_exc: str | None = None
    try:
        rp.dump_strict(
            {
                "stage": "spread",
                "checkpoint_cpu_s": round(1210.0, 2),
                "tau_max": round(cp_short["tau_max"], 4),
                "tau_star": round(cp_short["tau_star"], 4),
                "status": cp_short["status"],
            }
        )
    except Exception as exc:  # noqa: BLE001
        tau_inf_crash_exc = f"{type(exc).__name__}: {exc}"
    tau_inf_crash_defect = tau_inf_crash_exc is not None

    findings = []
    if nan_bypass or str_bool_bypass:
        findings.append(
            {
                "id": "P1-F1",
                "severity": "CRITICAL",
                "location": "pilot_stats.py:167-203",
                "summary": (
                    "decide() lacks finiteness and strict bool/type checks: snr_min=NaN "
                    f"returns {nan_verdict!r}, string 'False' booleans return {str_bool_verdict!r}, "
                    f"and empty starts raises {empty_starts_exc}."
                ),
            }
        )
    if tau_inf_crash_defect:
        findings.append(
            {
                "id": "P1-F2",
                "severity": "CRITICAL",
                "location": "run_pilot.py:335,424-425",
                "summary": (
                    "tau_checkpoint sets tau_max=math.inf when post_rows < 2 at TAU_LATEST_CPU_S=1200, "
                    f"which crashes env.progress()/dump_strict(allow_nan=False) unhandled: {tau_inf_crash_exc}."
                ),
            }
        )
    if odd_block_drop_defect:
        findings.append(
            {
                "id": "P1-F3",
                "severity": "MAJOR",
                "location": "run_pilot.py:493-496",
                "summary": (
                    f"analyse_start truncates nominal B-block input to 2*B ({actual_nominal_blocks} blocks, "
                    f"mean={reported_nom_mean:.6f}) instead of floor(n_post/B)={expected_nominal_blocks} "
                    f"(true 9-block mean={true_9blk_mean:.6f}), contradicting 24I stats.py, amendment_2.json, "
                    f"and d4c_export ({actual_d4c_blocks} blocks)."
                ),
            }
        )
    if snr_double_dropped_defect:
        findings.append(
            {
                "id": "P1-F4",
                "severity": "MAJOR",
                "location": "run_pilot.py:498,510",
                "summary": (
                    f"analyse_start silently ignores snr_double=None when double.phase_se < 1e-14 "
                    f"(snr_nominal={an_alt['snr_nominal']:.4f}, snr_double=None -> snr_min={an_alt['snr_min']:.4f}) "
                    "instead of failing closed to snr_min=None (INCOMPLETE)."
                ),
            }
        )

    has_blocker = any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
    return {
        "probe": "P1_stats_and_verdict",
        "grade": "BLOCKER_DEFECT" if has_blocker else "VERIFIED_PASS",
        "parity": {
            "geyer_tau_target": tau_target,
            "geyer_tau_independent": tau_indep,
            "geyer_tau_abs_diff": tau_abs_diff,
            "blocked_diffs": blk_diffs,
            "max_stat_parity_diff": max_stat_parity_diff,
        },
        "adversarial_checks": {
            "nan_snr_verdict": nan_verdict,
            "nan_snr_reasons": nan_reasons,
            "nan_snr_bypass": nan_bypass,
            "str_bool_verdict": str_bool_verdict,
            "str_bool_bypass": str_bool_bypass,
            "empty_starts_exception": empty_starts_exc,
            "odd_block_B": int(an_odd["B"]),
            "odd_block_expected_nominal_blocks": int(expected_nominal_blocks),
            "odd_block_actual_nominal_blocks": int(actual_nominal_blocks),
            "odd_block_actual_d4c_blocks": int(actual_d4c_blocks),
            "odd_block_true_9blk_mean": true_9blk_mean,
            "odd_block_reported_nom_mean": reported_nom_mean,
            "odd_block_drop_defect": odd_block_drop_defect,
            "snr_double_B": int(an_alt["B"]),
            "snr_double_nominal_val": an_alt["snr_nominal"],
            "snr_double_val": an_alt["snr_double"],
            "snr_double_min_val": an_alt["snr_min"],
            "snr_double_dropped_defect": snr_double_dropped_defect,
            "tau_inf_value_is_inf": math.isinf(cp_short["tau_max"]),
            "tau_inf_crash_exception": tau_inf_crash_exc,
            "tau_inf_crash_defect": tau_inf_crash_defect,
        },
        "findings": findings,
    }


def run_probe_p2(mods: dict[str, Any]) -> dict[str, Any]:
    """Probe P2: fault-injection audit of run_pilot.py guards, ledger, and telemetry."""
    rp = mods["run_pilot"]

    # 1. Non-monotone Guard.record_peak floor shrink
    mem_val = [1.0e9]  # 1.0 GB available (< 2 * 1.5 GB initial -> must reject!)
    sleeps: list[float] = []
    guard = rp.Guard(
        read_mem=lambda: mem_val[0],
        read_load=lambda: 1.0,
        sleep=lambda s: sleeps.append(float(s)),
    )
    before_peak_status = guard.memory_ok()
    initial_estimate = guard.estimate
    guard.record_peak(120e6)  # realistic N=4 regression RSS = 120 MB
    after_peak_estimate = guard.estimate
    after_peak_status = guard.memory_ok()
    non_monotone_guard_defect = (
        before_peak_status == "MEMORY-BACKOFF"
        and after_peak_estimate < initial_estimate
        and after_peak_status == "ok"
    )

    # 2. Fake-clock N=2 multi-chunk run to test:
    #    (a) PILOT-PROGRESS double-counting of chunk_cpu
    #    (b) Mid-chunk ledger-cap exhaustion status & guard race
    #    (c) Hardcoded read_load1() ignoring injected env.guard.read_load
    with tempfile.TemporaryDirectory() as run_tmp:
        clock_val = [0.0]

        def fake_clock() -> float:
            # Advance 60 CPU-s per call inside sweep loop so 1 chunk hits 300s fast
            clock_val[0] += 60.0
            return clock_val[0]

        emitted: list[str] = []
        injected_load = 1.25
        sentinel_global_load = 99.5
        orig_read_load1 = rp.read_load1
        rp.read_load1 = lambda: sentinel_global_load
        try:
            env = rp.Env(
                out_dir=run_tmp,
                clock=fake_clock,
                sleep=lambda _s: None,
                read_mem=lambda: 100e9,
                read_load=lambda: injected_load,
                peak=lambda: 200e6,
                emit=emitted.append,
            )
            spec_double = {
                "name": "probe_double",
                "n": 2,
                "seed": 7001,
                "init": "spread",
                "h0": 0.05,
                "sidecar": False,
                "cpu_budget": 600.0,
                "sweep_limit": 20,
                "tau_check": False,
            }
            res_double = rp.run_chain(spec_double, env)
        finally:
            rp.read_load1 = orig_read_load1
        progress_records = [
            json.loads(line[len("PILOT-PROGRESS ") :])
            for line in emitted
            if line.startswith("PILOT-PROGRESS ")
        ]
        # Read chunk 0 metadata to inspect actual chunk_cpu and load1
        npz0 = np.load(Path(run_tmp) / "probe_double_00.npz")
        meta0 = json.loads(str(npz0["metadata"]))
        actual_ledger_after_c0 = float(meta0["cpu_chunk_s"])
        reported_ledger_after_c0 = float(progress_records[0]["ledger_cpu_s"])
        double_count_delta = reported_ledger_after_c0 - actual_ledger_after_c0
        double_count_defect = abs(double_count_delta - actual_ledger_after_c0) < 1e-6 and actual_ledger_after_c0 > 0.0
        # Check whether chunk metadata used injected_load (1.25) or bypassed to global read_load1 (99.5)
        meta_load1 = float(meta0["load1"])
        injected_load_bypass_defect = abs(meta_load1 - sentinel_global_load) < 1e-9 and abs(meta_load1 - injected_load) > 1e-6

    # 3. Mid-chunk ledger-cap exhaustion race:
    #    Use a clock that advances by 35.0 s per call so chunk 0 executes >= 1 sweep,
    #    then hits ledger.cap = 120.0 mid-chunk with chunk_rows non-empty.
    with tempfile.TemporaryDirectory() as run_tmp2:
        clk2 = [0.0]

        def clock_cap() -> float:
            clk2[0] += 35.0
            return clk2[0]

        # Case A: load spikes right when ledger cap is exhausted mid-chunk -> reports LOAD-BACKOFF instead of BUDGET-STOP
        load_calls = [0]

        def spiking_load() -> float:
            load_calls[0] += 1
            return 1.0 if load_calls[0] == 1 else 25.0

        env2 = rp.Env(
            out_dir=run_tmp2,
            clock=clock_cap,
            sleep=lambda _s: None,
            read_mem=lambda: 100e9,
            read_load=spiking_load,
            peak=lambda: 200e6,
            emit=lambda _s: None,
        )
        env2.ledger = rp.Ledger(cap=120.0)
        spec_cap_a = {
            "name": "cap_race_load",
            "n": 2,
            "seed": 7002,
            "init": "spread",
            "h0": 0.05,
            "sidecar": False,
            "cpu_budget": 1000.0,
            "sweep_limit": 50,
            "tau_check": False,
        }
        res_cap_a = rp.run_chain(spec_cap_a, env2)
        assert res_cap_a["sweeps"] >= 1, "mid-chunk ledger test must execute >= 1 sweep"
        ledger_race_load_status = res_cap_a["status"]

    with tempfile.TemporaryDirectory() as run_tmp3:
        clk3 = [0.0]

        def clock_cap3() -> float:
            clk3[0] += 35.0
            return clk3[0]

        env3 = rp.Env(
            out_dir=run_tmp3,
            clock=clock_cap3,
            sleep=lambda _s: None,
            read_mem=lambda: 100e9,
            read_load=lambda: 1.0,
            peak=lambda: 200e6,
            emit=lambda _s: None,
        )
        # Case B: ledger cap (120) is hit mid-chunk while per-start budget (250) is also exceeded by next outer check
        # -> outer loop checks `cpu_used >= budget` BEFORE `ledger.remaining() <= 0`, returning COMPLETE!
        env3.ledger = rp.Ledger(cap=120.0)
        spec_cap_b = {
            "name": "cap_race_budget",
            "n": 2,
            "seed": 7003,
            "init": "spread",
            "h0": 0.05,
            "sidecar": False,
            "cpu_budget": 250.0,
            "sweep_limit": 50,
            "tau_check": False,
        }
        res_cap_b = rp.run_chain(spec_cap_b, env3)
        assert res_cap_b["sweeps"] >= 1, "mid-chunk ledger budget test must execute >= 1 sweep"
        ledger_race_budget_status = res_cap_b["status"]

    ledger_cap_race_defect = (
        ledger_race_load_status != "BUDGET-STOP" or ledger_race_budget_status != "BUDGET-STOP"
    )

    # 4. Darwin /proc/meminfo portability check (under #542 local-only rule)
    darwin_mem_exc: str | None = None
    if sys.platform == "darwin":
        try:
            rp.read_mem_available()
        except Exception as exc:  # noqa: BLE001
            darwin_mem_exc = f"{type(exc).__name__}: {exc}"

    # 5. Chain._refresh exactness vs fresh model.evaluate (N=4, checking self.x / t roundoff)
    model4 = mods["run_pilot"].Model(4)
    rng_r = np.random.default_rng(7004)
    x_init = rng_r.normal(0.0, 0.45, (10, model4.d))
    chain4 = rp.Chain(model4, x_init.copy(), np.random.default_rng(7005), 0.05, False)
    chain4._refresh()
    fresh_state = model4.evaluate(chain4.x)
    refresh_action_diff = abs(float(chain4.state[0]) - float(fresh_state[0]))
    refresh_grad_rel = float(
        np.linalg.norm(chain4.state[1] - fresh_state[1])
        / max(1.0, np.linalg.norm(fresh_state[1]))
    )
    refresh_sb_diff = abs(float(chain4.state[3]) - float(fresh_state[3]))
    refresh_logabs_diff = abs(float(chain4.state[4]) - float(fresh_state[4]))
    refresh_phase_diff = abs(model4.phase(chain4.state[2]) - chain4.phase)

    findings = []
    if double_count_defect:
        findings.append(
            {
                "id": "P2-F1",
                "severity": "MAJOR",
                "location": "run_pilot.py:396,417",
                "summary": (
                    f"PILOT-PROGRESS double-counts chunk_cpu: after env.ledger.add({actual_ledger_after_c0:.1f}), "
                    f"line 417 reports ledger_cpu_s={reported_ledger_after_c0:.1f} (+{double_count_delta:.1f} s error)."
                ),
            }
        )
    if non_monotone_guard_defect:
        findings.append(
            {
                "id": "P2-F2",
                "severity": "MAJOR",
                "location": "run_pilot.py:189-191",
                "summary": (
                    f"Guard.record_peak shrinks estimate non-monotonically from {initial_estimate:.2e} B to "
                    f"{after_peak_estimate:.2e} B after a 120 MB chunk (e.g. regression_n4), turning a 1.0 GB "
                    f"MemAvailable check from {before_peak_status!r} into {after_peak_status!r} before N=5 starts."
                ),
            }
        )
    if ledger_cap_race_defect:
        findings.append(
            {
                "id": "P2-F3",
                "severity": "MAJOR",
                "location": "run_pilot.py:357-394",
                "summary": (
                    "Mid-chunk ledger exhaustion (with >=1 sweep done) fails to set status='BUDGET-STOP' "
                    f"before the next loop iteration: load-spike race returns {ledger_race_load_status!r} and "
                    f"budget-boundary race returns {ledger_race_budget_status!r} (instead of 'BUDGET-STOP')."
                ),
            }
        )
    if injected_load_bypass_defect or darwin_mem_exc is not None:
        findings.append(
            {
                "id": "P2-F4",
                "severity": "MINOR",
                "location": "run_pilot.py:125-130,405,594",
                "summary": (
                    f"run_chain:405 calls global read_load1() ({meta_load1:.2f}) bypassing env.guard.read_load() "
                    f"({injected_load:.2f}); main() omits load_ok() before preflight; read_mem_available hardcodes "
                    f"/proc/meminfo ({darwin_mem_exc} on darwin local fallback)."
                ),
            }
        )

    has_blocker = any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
    return {
        "probe": "P2_driver_guards_and_ledger",
        "grade": "BLOCKER_DEFECT" if has_blocker else "VERIFIED_PASS",
        "guard_checks": {
            "initial_estimate_bytes": initial_estimate,
            "before_peak_status_at_1GB": before_peak_status,
            "after_120MB_peak_estimate_bytes": after_peak_estimate,
            "after_120MB_peak_status_at_1GB": after_peak_status,
            "non_monotone_guard_defect": non_monotone_guard_defect,
        },
        "telemetry_and_ledger_checks": {
            "chunk0_actual_cpu_s": actual_ledger_after_c0,
            "chunk0_reported_ledger_cpu_s": reported_ledger_after_c0,
            "double_count_delta_s": double_count_delta,
            "double_count_defect": double_count_defect,
            "injected_load": injected_load,
            "meta_recorded_load1": meta_load1,
            "injected_load_bypass_defect": injected_load_bypass_defect,
            "ledger_race_load_status": ledger_race_load_status,
            "ledger_race_budget_status": ledger_race_budget_status,
            "ledger_cap_race_defect": ledger_cap_race_defect,
            "darwin_mem_available_exception": darwin_mem_exc,
            "n2_mock_sweeps_completed": int(res_double["sweeps"]),
        },
        "refresh_parity_N4": {
            "action_abs_diff": refresh_action_diff,
            "grad_rel_diff": refresh_grad_rel,
            "sb_abs_diff": refresh_sb_diff,
            "logabs_abs_diff": refresh_logabs_diff,
            "phase_abs_diff": refresh_phase_diff,
        },
        "findings": findings,
    }


def run_probe_p3(mods: dict[str, Any]) -> dict[str, Any]:
    """Probe P3: D4c quadrupole sidecar contract audit."""
    sc = mods["sidecar"]
    rp = mods["run_pilot"]

    # 1. Exact parity at N=5 against independent_d4c_row + scale invariance + Hermiticity + tracelessness
    basis5 = su_n_orthonormal_basis(5)
    rng = np.random.default_rng(7010)
    x5 = rng.normal(0.0, 0.5, (10, basis5.shape[0]))
    w0 = np.exp(1j * 0.73)
    row_target = sc.sidecar_row(x5, basis5, w0)
    row_indep = independent_d4c_row(x5, basis5, w0)
    n5_row_max_diff = float(np.max(np.abs(row_target - row_indep)))

    # Scale invariance: Q(3.7 * X) == Q(X)
    row_scaled = sc.sidecar_row(3.7 * x5, basis5, w0)
    scale_inv_diff = float(np.max(np.abs(row_target - row_scaled)))

    # Tracelessness and symmetry check
    _, q_unpacked = sc.unpack(row_target[None, :])
    max_trace_err = float(np.max(np.abs(np.trace(q_unpacked[0], axis1=1, axis2=2))))
    max_sym_err = float(
        np.max(np.abs(q_unpacked[0] - np.transpose(q_unpacked[0], (0, 2, 1))))
    )

    # 2. Nickel two-block control C = 1/4 + exact phase-variance upper bound 2/3 (#611)
    r1, r2, _ = sc.control_rows()
    agg_ctrl = sc.aggregate(np.vstack([r1, r2]))
    ctrl_p025 = next(m for m in agg_ctrl["per_momentum"] if m["p"] == 0.25)
    ctrl_c_err = abs(ctrl_p025["C"] - 0.25)
    ctrl_d_err = abs(agg_ctrl["D"] - (1.0 + 1.0j))

    # 3. Direct sidecar.aggregate crash on exact D = 0
    zero_d_rows = np.zeros((2, sc.ROW_LENGTH), dtype=np.complex128)
    zero_d_rows[0, 0] = 1.0 + 0.0j
    zero_d_rows[1, 0] = -1.0 + 0.0j
    zero_d_rows[0, 1] = 0.5 + 0.0j
    zero_d_rows[1, 1] = 0.5 + 0.0j
    agg_zero_d_exc: str | None = None
    try:
        sc.aggregate(zero_d_rows)
    except Exception as exc:  # noqa: BLE001
        agg_zero_d_exc = f"{type(exc).__name__}: {exc}"
    agg_zero_d_crash_defect = agg_zero_d_exc is not None

    # 4. IEEE-754 cancelling phases (cube roots of unity: 1 + e^{2pi i/3} + e^{4pi i/3} = 0 exact,
    #    ~1e-16 in float64) bypassing run_pilot.d4c_export's `abs(denominator) < 1e-300` guard!
    burn = rp.BURN
    cancel_size = 3
    w_roots = np.array(
        [1.0 + 0.0j, np.exp(2j * math.pi / 3.0), np.exp(4j * math.pi / 3.0)],
        dtype=np.complex128,
    )
    cancel_d = complex(np.sum(w_roots))
    cancel_side = np.zeros((cancel_size, sc.ROW_LENGTH), dtype=np.complex128)
    cancel_side[:, 0] = w_roots
    # Populate p=0.25 (k=1) with nonzero traceless diag(0.5, -0.5, 0) on row 0
    cancel_side[0, 1 + 1 * 6 + 0] = 0.5  # (0,0)
    cancel_side[0, 1 + 1 * 6 + 3] = -0.5  # (1,1)
    fake_cancel_chain = {
        "rows": np.zeros((burn + cancel_size, len(rp.ROW_FIELDS)), dtype=np.float64),
        "side_rows": cancel_side,
        "side_ids": np.arange(burn + 1, burn + cancel_size + 1, dtype=int),
    }
    cancel_export = rp.d4c_export(fake_cancel_chain, cancel_size)
    cancel_status = cancel_export[0]["status"]
    cancel_c_abs = (
        math.hypot(*cancel_export[0]["momenta"][1]["C"])
        if cancel_status == "OK"
        else 0.0
    )
    cancel_overflow_defect = cancel_status == "OK" and cancel_c_abs > 1e10

    # 5. Nickel #700 + Basalt #689 supplemental two-block additivity fixture:
    #    Block 1 (size 2): phases (1, -1), Q(p=0.25) = (0, H) with H=diag(1/2,-1/2,0)
    #      -> D_1 = 0, U1_plus = U1_minus = -H, M_1 = -1/2
    #    Block 2 (size 2): phases (1, 1), Q(p=0.25) = (0, 0)
    #      -> D_2 = 2, U2_plus = U2_minus = 0, M_2 = 0
    #    Exact pooled: D=2, U_plus=U_minus=-H, M=-1/2, tr(U_- U_+)=1/2 -> C = -1/4 - 1/8 = -3/8.
    #    Target d4c_export drops 'momenta' on Block 1 -> pooling exported blocks gives C = 0!
    add_size = 2
    add_side = np.zeros((4, sc.ROW_LENGTH), dtype=np.complex128)
    add_side[:, 0] = [1.0, -1.0, 1.0, 1.0]
    add_side[1, 1 + 1 * 6 + 0] = 0.5   # (0,0) of H at p=0.25
    add_side[1, 1 + 1 * 6 + 3] = -0.5  # (1,1) of H at p=0.25
    fake_add_chain = {
        "rows": np.zeros((burn + 4, len(rp.ROW_FIELDS)), dtype=np.float64),
        "side_rows": add_side,
        "side_ids": np.arange(burn + 1, burn + 5, dtype=int),
    }
    add_export = rp.d4c_export(fake_add_chain, add_size)
    blk1_has_momenta = "momenta" in add_export[0]
    # Exact pooled C directly from raw 4 rows via sidecar.aggregate:
    exact_pooled_c = complex(sc.aggregate(add_side)["per_momentum"][1]["C"])
    # Pooled C using only exported blocks that carry 'momenta' (what a downstream consumer gets):
    d_pool = sum(complex(*b["D"]) for b in add_export)
    m_pool = sum(complex(*b["momenta"][1]["M"]) for b in add_export if "momenta" in b)
    up_pool = sum(
        np.array([[complex(*e) for e in row] for row in b["momenta"][1]["U_plus"]])
        for b in add_export
        if "momenta" in b
    )
    um_pool = sum(
        np.array([[complex(*e) for e in row] for row in b["momenta"][1]["U_minus"]])
        for b in add_export
        if "momenta" in b
    )
    exported_pooled_c = m_pool / d_pool - complex(np.trace(um_pool @ up_pool)) / (d_pool**2)
    zero_block_drop_sums_defect = (
        (not blk1_has_momenta)
        and abs(exact_pooled_c - (-0.375)) < 1e-14
        and abs(exported_pooled_c - 0.0) < 1e-14
    )

    # 6. Hardcoded N=5/10 divisors check at N=4 + zero-norm x crash
    basis4 = su_n_orthonormal_basis(4)
    x4 = rng.normal(0.0, 0.5, (10, basis4.shape[0]))
    row4_target = sc.sidecar_row(x4, basis4, w0)
    row4_indep = independent_d4c_row(x4, basis4, w0)
    n4_hardcode_max_diff = float(np.max(np.abs(row4_target[1:] - row4_indep[1:])))
    n4_p0_diff = float(np.max(np.abs(row4_target[1:7] - row4_indep[1:7])))
    n4_p_nonzero_diff = float(np.max(np.abs(row4_target[7:] - row4_indep[7:])))
    n4_hardcode_defect = n4_p_nonzero_diff > 1e-3

    zero_x_exc: str | None = None
    try:
        with np.errstate(divide="raise", invalid="raise"):
            sc.normalized_matrices(np.zeros_like(x5), basis5)
    except Exception as exc:  # noqa: BLE001
        zero_x_exc = f"{type(exc).__name__}: {exc}"

    findings = []
    if cancel_overflow_defect:
        findings.append(
            {
                "id": "P3-F1",
                "severity": "CRITICAL",
                "location": "run_pilot.py:549",
                "summary": (
                    f"d4c_export uses abs(denominator) < 1e-300, which misses IEEE-754 cancelling unit phases "
                    f"(cube roots of unity: |D|={abs(cancel_d):.3e}), emitting status={cancel_status!r} with "
                    f"catastrophic |C|={cancel_c_abs:.3e} instead of HOLD-ZERO-DENOMINATOR."
                ),
            }
        )
    if agg_zero_d_crash_defect:
        findings.append(
            {
                "id": "P3-F2",
                "severity": "MAJOR",
                "location": "sidecar.py:63",
                "summary": (
                    f"Direct sidecar.aggregate(rows) raises unhandled {agg_zero_d_exc} when D == 0 "
                    "(same consumer defect closed at 9f18993 per #539)."
                ),
            }
        )
    if zero_block_drop_sums_defect:
        findings.append(
            {
                "id": "P3-F4",
                "severity": "MAJOR",
                "location": "run_pilot.py:549-552",
                "summary": (
                    "HOLD-ZERO-DENOMINATOR returns early without emitting raw additive sums (U_plus, U_minus, M): "
                    "on nickel's #700 two-block fixture (Block 1 D=0, U_pm=-H, M=-1/2; Block 2 D=2, Q=0), "
                    f"exact pooled C={exact_pooled_c.real:.6f} (-3/8) silently becomes {exported_pooled_c.real:.6f} (0) "
                    "when pooling exported block records (corroborating #689 MAJOR-2 and #700)."
                ),
            }
        )
    if n4_hardcode_defect or zero_x_exc is not None:
        findings.append(
            {
                "id": "P3-F3",
                "severity": "MINOR",
                "location": "sidecar.py:22,35",
                "summary": (
                    f"sidecar.py hardcodes /5.0 and /10.0 instead of N=basis.shape[1] (exact cancellation at p=0 "
                    f"diff={n4_p0_diff:.2e}, but exp(i p X_3) wrong at p>0 for N=4 with max diff={n4_p_nonzero_diff:.4f}); "
                    f"zero-norm x raises {zero_x_exc}."
                ),
            }
        )

    has_blocker = any(f["severity"] in {"CRITICAL", "MAJOR"} for f in findings)
    return {
        "probe": "P3_d4c_sidecar_contract",
        "grade": "BLOCKER_DEFECT" if has_blocker else "VERIFIED_PASS",
        "n5_parity": {
            "row_max_abs_diff": n5_row_max_diff,
            "scale_invariance_diff": scale_inv_diff,
            "max_trace_err": max_trace_err,
            "max_sym_err": max_sym_err,
            "nickel_control_D_err": float(ctrl_d_err),
            "nickel_control_C_err": float(ctrl_c_err),
        },
        "adversarial_checks": {
            "exact_zero_D_aggregate_exception": agg_zero_d_exc,
            "exact_zero_D_crash_defect": agg_zero_d_crash_defect,
            "cancel_roots_abs_D": float(abs(cancel_d)),
            "cancel_export_status": cancel_status,
            "cancel_export_abs_C": float(cancel_c_abs),
            "cancel_overflow_defect": cancel_overflow_defect,
            "nickel_700_block1_has_momenta": blk1_has_momenta,
            "nickel_700_exact_pooled_C": [float(exact_pooled_c.real), float(exact_pooled_c.imag)],
            "nickel_700_exported_pooled_C": [float(exported_pooled_c.real), float(exported_pooled_c.imag)],
            "zero_block_drop_sums_defect": zero_block_drop_sums_defect,
            "n4_hardcoded_p0_diff": n4_p0_diff,
            "n4_hardcoded_p_nonzero_diff": n4_p_nonzero_diff,
            "n4_hardcoded_max_diff": n4_hardcode_max_diff,
            "n4_hardcode_defect": n4_hardcode_defect,
            "zero_x_exception": zero_x_exc,
        },
        "findings": findings,
    }


def run_probe_p4(mods: dict[str, Any], pilot_dir: Path) -> dict[str, Any]:
    """Probe P4: Cross-family octonion-Clifford kernel parity, radial scaling laws, and 24I anchor."""
    rp = mods["run_pilot"]
    pre = mods["preflight_n5"]
    preflight_json = json.loads((pilot_dir / "preflight_n5.json").read_text(encoding="utf-8"))

    # 1. Exact cross-family kernel comparison at N=4 and N=5 on preflight seed=52001 configs
    kernel_summary: dict[str, Any] = {}
    max_all = {"action_abs": 0.0, "logabs_abs": 0.0, "force_rel": 0.0, "phase_abs": 0.0, "hh_lu_logabs": 0.0}
    for n in (4, 5):
        target_model = rp.Model(n)
        indep_model = IndependentIKKTModel(n)
        rng = np.random.default_rng(pre.SEED)
        configs = [
            rng.normal(0.0, 0.45, (10, target_model.d)),
            rng.normal(0.0, 0.18, (10, target_model.d)),
            indep_model.anchor_x.copy(),
        ]
        configs[1][:, -(n - 1) :] += rng.normal(0.0, 0.85, (10, n - 1))
        rows = []
        for idx, x in enumerate(configs):
            t_action, t_grad, t_mat, t_sb, t_logabs = target_model.evaluate(x)
            t_phase = target_model.phase(t_mat)
            ind = indep_model.evaluate(x)
            a_err = abs(float(t_action) - ind["S_eff"])
            l_err = abs(float(t_logabs) - ind["logabs"])
            hh_err = abs(ind["logabs"] - ind["logabs_householder"])
            f_rel = float(
                np.linalg.norm(t_grad - ind["grad_eff"]) / max(1.0, np.linalg.norm(ind["grad_eff"]))
            )
            p_err = abs(complex(t_phase) - ind["phase"])
            # Also check boson action separately
            sb_err = abs(float(t_sb) - ind["S_B"])
            rows.append(
                {
                    "config_index": idx,
                    "action_abs": a_err,
                    "sb_abs": sb_err,
                    "logabs_abs": l_err,
                    "hh_vs_lu_logabs_abs": hh_err,
                    "force_rel": f_rel,
                    "phase_abs": p_err,
                }
            )
            max_all["action_abs"] = max(max_all["action_abs"], a_err)
            max_all["logabs_abs"] = max(max_all["logabs_abs"], l_err)
            max_all["force_rel"] = max(max_all["force_rel"], f_rel)
            max_all["phase_abs"] = max(max_all["phase_abs"], p_err)
            max_all["hh_lu_logabs"] = max(max_all["hh_lu_logabs"], hh_err)

        # 2. Exact radial homogeneity scaling laws on config 0 across t in (0.5, 0.75, 1.35, 2.0)
        x0 = configs[0]
        base_ind = indep_model.evaluate(x0)
        d = indep_model.d
        scaling_max = {"sb_rel": 0.0, "grad_b_rel": 0.0, "logabs_abs": 0.0, "grad_eff_rel": 0.0, "phase_abs": 0.0}
        for t_scale in (0.5, 0.75, 1.35, 2.0):
            scaled_ind = indep_model.evaluate(t_scale * x0)
            exp_sb = (t_scale**4) * base_ind["S_B"]
            exp_gb = (t_scale**3) * base_ind["grad_B"]
            exp_logabs = base_ind["logabs"] + 8.0 * d * math.log(t_scale)
            exp_geff = exp_gb + (base_ind["grad_eff"] - base_ind["grad_B"]) / t_scale
            scaling_max["sb_rel"] = max(scaling_max["sb_rel"], abs(scaled_ind["S_B"] - exp_sb) / exp_sb)
            scaling_max["grad_b_rel"] = max(
                scaling_max["grad_b_rel"],
                float(np.linalg.norm(scaled_ind["grad_B"] - exp_gb) / np.linalg.norm(exp_gb)),
            )
            scaling_max["logabs_abs"] = max(
                scaling_max["logabs_abs"], abs(scaled_ind["logabs"] - exp_logabs)
            )
            scaling_max["grad_eff_rel"] = max(
                scaling_max["grad_eff_rel"],
                float(np.linalg.norm(scaled_ind["grad_eff"] - exp_geff) / np.linalg.norm(exp_geff)),
            )
            scaling_max["phase_abs"] = max(
                scaling_max["phase_abs"], abs(scaled_ind["phase"] - base_ind["phase"])
            )

        kernel_summary[f"N{n}"] = {
            "d": d,
            "fermion_dim": 16 * d,
            "ward_target_18d": 18 * d,
            "gamma_shape_18d_over_4": 18.0 * d / 4.0,
            "config_rows": rows,
            "radial_scaling_max_errors": scaling_max,
        }

    # 3. Verify Track 24I N=4 regression anchor bit-for-bit
    su4_data = json.loads(TRACK_24I_SU4_PATH.read_text(encoding="utf-8"))
    nom_24i = su4_data["chains"]["su4_spread"]["nominal"]
    ref_re_diff = abs(rp.REG_REFERENCE_PHASE[0] - float(nom_24i["phase"][0]))
    ref_im_diff = abs(rp.REG_REFERENCE_PHASE[1] - float(nom_24i["phase"][1]))
    ref_se_diff = abs(rp.REG_REFERENCE_SE - float(nom_24i["phase_se"]))
    anchor_exact_match = (ref_re_diff == 0.0 and ref_im_diff == 0.0 and ref_se_diff == 0.0)

    # Also verify preflight_n5.json recorded verdicts & tolerances
    preflight_passed = (
        preflight_json["verdict"] == "PREFLIGHT-PASS"
        and preflight_json["N5"]["all_pass"] is True
        and preflight_json["N5"]["negative_control_fails_on_every_config"] is True
        and preflight_json["sanity_N4"]["all_pass"] is True
    )

    tol = 1e-12
    all_kernel_ok = (
        max_all["action_abs"] <= tol
        and max_all["logabs_abs"] <= tol
        and max_all["force_rel"] <= tol
        and max_all["phase_abs"] <= tol
        and max_all["hh_lu_logabs"] <= tol
        and all(
            v <= tol
            for nkey in ("N4", "N5")
            for v in kernel_summary[nkey]["radial_scaling_max_errors"].values()
        )
        and anchor_exact_match
        and preflight_passed
    )

    return {
        "probe": "P4_kernel_refresh_and_24i_anchor",
        "grade": "VERIFIED_PASS" if all_kernel_ok else "BLOCKER_DEFECT",
        "max_errors_across_N4_N5": max_all,
        "per_N": kernel_summary,
        "track_24i_anchor": {
            "target_phase": list(rp.REG_REFERENCE_PHASE),
            "track_24i_phase": [float(nom_24i["phase"][0]), float(nom_24i["phase"][1])],
            "target_se": float(rp.REG_REFERENCE_SE),
            "track_24i_se": float(nom_24i["phase_se"]),
            "exact_bit_match": anchor_exact_match,
        },
        "preflight_n5_json_pass": preflight_passed,
        "findings": [],
    }


def main() -> None:
    gate = json.loads((AUDIT_DIR / "design_gate.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="xd1_pilot_audit_") as tmp:
        pilot_dir = _extract_pinned_target(gate, Path(tmp))
        mods = _load_target_modules(pilot_dir)
        p1 = run_probe_p1(mods)
        p2 = run_probe_p2(mods)
        p3 = run_probe_p3(mods)
        p4 = run_probe_p4(mods, pilot_dir)

    probe_grades = {
        "P1_stats_and_verdict": p1["grade"],
        "P2_driver_guards_and_ledger": p2["grade"],
        "P3_d4c_sidecar_contract": p3["grade"],
        "P4_kernel_refresh_and_24i_anchor": p4["grade"],
        "P5_lean4_formalization": "OPEN",
    }
    verdict_obj = compute_verdict(probe_grades)

    all_findings = p1["findings"] + p2["findings"] + p3["findings"] + p4["findings"]
    severity_counts = {
        sev: sum(1 for f in all_findings if f["severity"] == sev)
        for sev in ("CRITICAL", "MAJOR", "MINOR")
    }

    payload = {
        "audit_id": gate["audit_id"],
        "target_commit": gate["target"]["commit"],
        "pinned_sha256_verified_count": len(gate["pinned_target_sha256"]),
        "verdict_provisional_before_P5": verdict_obj,
        "severity_counts": severity_counts,
        "findings": all_findings,
        "probes": {
            "P1_stats_and_verdict": p1,
            "P2_driver_guards_and_ledger": p2,
            "P3_d4c_sidecar_contract": p3,
            "P4_kernel_refresh_and_24i_anchor": p4,
        },
    }
    out_path = AUDIT_DIR / "results_p1_p4.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(
        {
            "overall_verdict": verdict_obj["overall_verdict"],
            "probe_grades": verdict_obj["probe_grades"],
            "severity_counts": severity_counts,
            "p4_max_errors": p4["max_errors_across_N4_N5"],
            "p4_anchor_exact": p4["track_24i_anchor"]["exact_bit_match"],
        },
        indent=2,
        allow_nan=False,
    ))


if __name__ == "__main__":
    main()
