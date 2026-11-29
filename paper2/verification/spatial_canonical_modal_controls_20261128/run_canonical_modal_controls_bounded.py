#!/usr/bin/env python3
"""Bounded local CPU supervisor for canonical_modal_control_driver.py.

Minimal adaptation of the accepted source/Gram bounded supervisor at Git
564d8a5e9216a572c8296940407846f84acec07d
(paper2/verification/spatial_canonical_controls_20261128/run_canonical_controls_bounded.py).

Refuses before spawning any child or importing scientific code when
launch_authorization is null or invalid. Enforces local wall-time and sampled
child process-group RSS stops, TERM then KILL/reap cleanup, nonblocking stdout
relay without swallowing cleanup/relay errors, source integrity hashing before
and after execution, derived-evidence hashing (including per-case replay files),
and supervisor-only terminal pass gating.
"""

from datetime import datetime, timezone
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
import subprocess
import sys
import threading
import time

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from canonical_modal_control_driver import (
    EXPECTED_CASES,
    EXPECTED_PROFILES_TOTAL,
    EXPECTED_SHEAR_PROFILES,
    PROGRESS_LEDGER_FILENAME,
    RESULT_FILENAME,
    RESULT_SCHEMA,
    atomic_write_json,
    replay_filename_for_case,
    sha256_file,
    validate_config_structure,
    validate_launch_authorization,
)


_CONSOLE_LOCK = threading.Lock()
SAFE_ENV_OVERRIDES = {
    "PYTHONUNBUFFERED": "1",
    "PYTHONOPTIMIZE": "0",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
}


def write_console(data):
    """Best-effort, nonblocking forwarding; verification.log is authoritative."""
    if isinstance(data, str):
        data = data.encode("utf-8", errors="replace")
    if not _CONSOLE_LOCK.acquire(blocking=False):
        return False
    try:
        fd = sys.stdout.fileno()
        blocking = os.get_blocking(fd)
        try:
            os.set_blocking(fd, False)
            pending = memoryview(data)
            for _ in range(64):
                if not pending:
                    return True
                count = os.write(fd, pending[:65536])
                if count <= 0:
                    return False
                pending = pending[count:]
            return not pending
        finally:
            os.set_blocking(fd, blocking)
    except (OSError, ValueError, TypeError, AttributeError):
        return False
    finally:
        _CONSOLE_LOCK.release()


def sanitize_console_line(line):
    """Prevent child stdout from publishing terminal canonical_modal_controls_passed.

    Raw bytes are always preserved verbatim in verification.log; only the live
    public console relay renames/suppresses child attempts to emit the terminal
    headline metric owned exclusively by the supervisor.
    """
    prefix = b"::orx:: "
    if not line.startswith(prefix):
        return line, False
    raw_json = line[len(prefix):]
    try:
        payload = json.loads(raw_json.decode("utf-8"))
    except Exception:
        if b"canonical_modal_controls_passed" in line:
            return None, True
        return line, False
    if not isinstance(payload, dict):
        return line, False
    changed = False
    if "canonical_modal_controls_passed" in payload:
        payload["child_provisional_modal_controls_passed"] = payload.pop("canonical_modal_controls_passed")
        changed = True
    metrics = payload.get("m")
    if isinstance(metrics, dict) and "canonical_modal_controls_passed" in metrics:
        metrics["child_provisional_modal_controls_passed"] = metrics.pop("canonical_modal_controls_passed")
        changed = True
    if not changed:
        return line, False
    return (prefix + json.dumps(payload, allow_nan=False).encode("utf-8") + b"\n"), True


def _summarize_progress_ledger(ledger_path):
    summary = {
        "present": ledger_path.is_file(),
        "bytes": 0,
        "lines": 0,
        "completed_cases": 0,
        "profiles_verified": 0,
        "parse_errors": 0,
    }
    if not ledger_path.is_file():
        return summary
    summary["bytes"] = ledger_path.stat().st_size
    with ledger_path.open("rb") as handle:
        for raw_line in handle:
            if not raw_line.strip():
                continue
            summary["lines"] += 1
            try:
                item = json.loads(raw_line.decode("utf-8"))
                if isinstance(item, dict) and item.get("kind") == "case_completed":
                    summary["completed_cases"] += 1
                    pv = item.get("profiles_verified")
                    if type(pv) is int and pv >= 0:
                        summary["profiles_verified"] += pv
            except Exception:
                summary["parse_errors"] += 1
    return summary


def group_members(pgid, timeout=1.0):
    raw = subprocess.check_output(["ps", "-axo", "pid=,pgid=,rss="], text=True, timeout=timeout)
    if not raw.strip():
        raise ValueError("Empty process table")
    members = []
    for line in raw.splitlines():
        parts = line.split()
        if len(parts) != 3:
            continue
        pid, group, rss = map(int, parts)
        if group == pgid:
            members.append({"pid": pid, "rss_bytes": rss * 1024})
    return members


def group_state(pgid):
    try:
        os.killpg(pgid, 0)
    except ProcessLookupError:
        return {"status": "empty", "probe": "ESRCH"}
    except PermissionError as exc:
        try:
            members = group_members(pgid)
        except Exception as error:
            return {"status": "unknown", "probe": "EPERM", "error": repr(exc), "ps_error": repr(error)}
        return {"status": "live" if members else "empty", "probe": "EPERM",
                "members": members, "error": repr(exc)}
    except OSError as error:
        return {"status": "unknown", "probe": "killpg", "error": repr(error)}
    return {"status": "live", "probe": "killpg"}


def stop_group(process, events, *, term_grace=2.0, kill_grace=1.0):
    for sig, grace in [(signal.SIGTERM, term_grace), (signal.SIGKILL, kill_grace)]:
        try:
            os.killpg(process.pid, sig)
            events.append({"signal": int(sig), "result": "sent"})
        except OSError as error:
            events.append({"signal": int(sig), "error": repr(error)})
        until = time.monotonic() + grace
        while True:
            process.poll()
            state = group_state(process.pid)
            if state["status"] == "empty" or time.monotonic() >= until:
                events.append({"after_signal": int(sig), **state})
                break
            time.sleep(0.05)
        if state["status"] == "empty":
            break


def _hash_files(paths):
    return {str(Path(p).resolve()): sha256_file(p) for p in paths}


def supervise(
    out_dir,
    command,
    config,
    watched_files,
    *,
    cwd=None,
    env_overrides=None,
    result_filename=RESULT_FILENAME,
    term_grace=2.0,
    kill_grace=1.0,
    now_utc=None,
):
    """Supervise one bounded local CPU child process group."""
    auth = validate_launch_authorization(config, now_utc=now_utc)
    validate_config_structure(config)
    envelope = config["envelope"]
    wall_seconds = float(envelope["wall_seconds"])
    memory_bytes = int(envelope["memory_bytes"])
    sample_interval = float(envelope.get("sample_interval_seconds", 0.25))
    if wall_seconds <= 0 or memory_bytes <= 0 or sample_interval <= 0:
        raise ValueError("Envelope wall_seconds, memory_bytes, and sample_interval_seconds must be positive")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    existing_terminal = (
        (out / result_filename).exists()
        or (out / PROGRESS_LEDGER_FILENAME).exists()
        or (out / "execution.json").exists()
        or any((out / replay_filename_for_case(c)).exists() for c in EXPECTED_CASES)
    )
    if existing_terminal:
        raise RuntimeError("Output directory already contains terminal evidence; use a fresh output directory")
    source_before = _hash_files(watched_files)

    overrides = dict(SAFE_ENV_OVERRIDES)
    if env_overrides:
        overrides.update(env_overrides)
    env = os.environ.copy()
    env.update(overrides)

    record = {
        "schema": "spatial-canonical-modal-control-execution-v1",
        "status": "in_progress",
        "passed": False,
        "launch_authorization": auth,
        "command": list(command),
        "envelope": dict(envelope),
        "environment_overrides": dict(overrides),
        "source_sha256_before": source_before,
        "source_sha256_after": {},
        "derived_evidence_sha256": {},
        "supervisor_python": sys.version,
        "supervisor_python_isolated": bool(sys.flags.isolated),
        "platform": platform.platform(),
        "scientific_invocations": 0,
        "gpu_jobs": 0,
        "remote_jobs": 0,
        "rss_sampling_limitation": (
            "RSS is a periodic ps sum over child process-group members, not a hard OS "
            "memory limit; short transient spikes between samples are not guaranteed to be caught."
        ),
        "start_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_write_json(out / "launch.json", record)

    start = time.monotonic()
    samples = []
    process = None
    thread = None
    relay_started = False
    relay_active = False
    log = None
    stop_reason = None
    relay_errors = []
    received_signals = []
    cleanup_events = []
    cleanup_errors = []
    supervisor_error = None
    disposition = {"status": "not_spawned"}
    old_handlers = {}
    accepting_cancellation = True
    log_path = out / "verification.log"
    samples_path = out / "resource-samples.json"
    result_path = out / result_filename
    ledger_path = out / PROGRESS_LEDGER_FILENAME
    sanitized_headline_events = []

    def interrupted(signum, frame):
        if accepting_cancellation:
            received_signals.append(int(signum))

    def relay():
        try:
            with log, process.stdout:
                for line in iter(process.stdout.readline, b""):
                    log.write(line)
                    log.flush()
                    relayed, sanitized = sanitize_console_line(line)
                    if sanitized:
                        sanitized_headline_events.append(1)
                    if relayed is not None:
                        write_console(relayed)
        except Exception as error:
            relay_errors.append(repr(error))

    try:
        for sig in (signal.SIGTERM, signal.SIGINT):
            old_handlers[sig] = signal.signal(sig, interrupted)
        log = log_path.open("xb")
        if received_signals:
            raise InterruptedError("Supervisor signalled before spawning")
        process = subprocess.Popen(
            list(command),
            cwd=None if cwd is None else str(cwd),
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        record.update(scientific_invocations=1, pid=process.pid)
        if received_signals:
            stop_reason = "supervisor received signal"
        thread = threading.Thread(target=relay, daemon=True)
        thread.start()
        relay_started = True

        while not stop_reason and process.poll() is None:
            elapsed = time.monotonic() - start
            remaining = wall_seconds - elapsed
            if remaining <= 0:
                stop_reason = "wall budget reached"
                break
            rss = sum(
                member["rss_bytes"]
                for member in group_members(process.pid, timeout=min(1.0, max(0.05, remaining)))
            )
            samples.append({"seconds": round(elapsed, 3), "rss_bytes": rss})
            if time.monotonic() - start >= wall_seconds:
                stop_reason = "wall budget reached"
            elif rss > memory_bytes:
                stop_reason = "sampled process-group RSS exceeded threshold"
            elif relay_errors:
                stop_reason = "log relay failed"
            elif received_signals:
                stop_reason = "supervisor received signal"
            else:
                time.sleep(min(sample_interval, max(0.01, wall_seconds - (time.monotonic() - start))))
        if stop_reason is None and time.monotonic() - start >= wall_seconds:
            stop_reason = "wall budget reached"
    except Exception as error:
        supervisor_error = repr(error)
        stop_reason = stop_reason or "supervisor exception"
    finally:
        if process is not None:
            disposition = {"status": "unknown"}
            try:
                initial = group_state(process.pid)
            except Exception as error:
                initial = {"status": "unknown"}
                cleanup_errors.append({"action": "initial_probe", "error": repr(error)})
            cleanup_events.append({"action": "initial_probe", **initial})
            if initial["status"] != "empty":
                stop_reason = stop_reason or "child group required cleanup"
                try:
                    stop_group(process, cleanup_events, term_grace=term_grace, kill_grace=kill_grace)
                except Exception as error:
                    cleanup_errors.append({"action": "terminate_group", "error": repr(error)})
            try:
                process.wait(timeout=1.0)
            except Exception as error:
                cleanup_errors.append({"action": "wait_child", "error": repr(error)})
            try:
                disposition = group_state(process.pid)
            except Exception as error:
                cleanup_errors.append({"action": "final_probe", "error": repr(error)})
            if disposition["status"] != "empty":
                stop_reason = stop_reason or ("child group " + disposition["status"])

        try:
            if relay_started:
                thread.join(timeout=2.0)
                relay_active = thread.is_alive()
                if relay_active:
                    stop_reason = stop_reason or "log relay remained active after group cleanup"
            else:
                if log is not None:
                    log.close()
                if process is not None and process.stdout is not None:
                    process.stdout.close()
        except Exception as error:
            cleanup_errors.append({"action": "finish_relay", "error": repr(error)})

        source_after = {}
        try:
            source_after = _hash_files(watched_files)
            if source_after != source_before:
                stop_reason = stop_reason or "source files changed during invocation"
        except Exception as error:
            cleanup_errors.append({"action": "source_hashes", "error": repr(error)})

        if cleanup_errors:
            stop_reason = stop_reason or "supervisor cleanup failed"
        if relay_errors:
            stop_reason = stop_reason or "log relay failed"

        try:
            atomic_write_json(samples_path, samples)
        except Exception as error:
            cleanup_errors.append({"action": "save_samples", "error": repr(error)})
            stop_reason = stop_reason or "resource evidence write failed"

        derived_items = [
            ("verification_log", log_path),
            ("resource_samples", samples_path),
            ("progress_ledger", ledger_path),
            ("modal_control_results", result_path),
        ]
        for cname in EXPECTED_CASES:
            derived_items.append(("case_replay_" + cname, out / replay_filename_for_case(cname)))

        derived_hashes = {}
        for label, artifact in derived_items:
            if artifact.is_file():
                try:
                    derived_hashes[label] = sha256_file(artifact)
                except Exception as error:
                    cleanup_errors.append({"action": "hash_" + label, "error": repr(error)})

        try:
            ledger_summary = _summarize_progress_ledger(ledger_path)
        except Exception as error:
            ledger_summary = {"present": ledger_path.is_file(), "error": repr(error)}
            cleanup_errors.append({"action": "summarize_progress_ledger", "error": repr(error)})

        final_result_passed = False
        final_result_error = None
        parsed_result = None
        if result_path.is_file():
            try:
                parsed_result = json.loads(result_path.read_text(encoding="utf-8"))
                ledger_ok = (
                    isinstance(parsed_result, dict)
                    and parsed_result.get("progress_ledger_error") is None
                    and ledger_path.is_file()
                    and ledger_summary.get("parse_errors", 0) == 0
                    and parsed_result.get("progress_ledger_sha256") is not None
                    and parsed_result.get("progress_ledger_sha256") == derived_hashes.get("progress_ledger")
                )
                replays_meta = parsed_result.get("case_replay_files") if isinstance(parsed_result, dict) else None
                replays_ok = isinstance(replays_meta, dict) and set(replays_meta.keys()) == set(EXPECTED_CASES)
                if replays_ok:
                    for cname in EXPECTED_CASES:
                        info = replays_meta.get(cname)
                        expected_name = replay_filename_for_case(cname)
                        if (not isinstance(info, dict)
                                or info.get("filename") != expected_name
                                or not info.get("sha256")
                                or info.get("sha256") != derived_hashes.get("case_replay_" + cname)):
                            replays_ok = False
                            break
                counts_ok = (
                    isinstance(parsed_result, dict)
                    and parsed_result.get("cases_completed") == len(EXPECTED_CASES)
                    and parsed_result.get("profiles_verified") == EXPECTED_PROFILES_TOTAL
                    and parsed_result.get("shear_profiles_verified") == EXPECTED_SHEAR_PROFILES
                    and ledger_summary.get("completed_cases") == len(EXPECTED_CASES)
                    and ledger_summary.get("profiles_verified") == EXPECTED_PROFILES_TOTAL
                )
                final_result_passed = (
                    isinstance(parsed_result, dict)
                    and parsed_result.get("schema") == RESULT_SCHEMA
                    and parsed_result.get("archived_targets_used") is False
                    and parsed_result.get("passed") is True
                    and parsed_result.get("final_checks_passed") is True
                    and parsed_result.get("incomplete") is False
                    and ledger_ok
                    and replays_ok
                    and counts_ok
                )
                if not final_result_passed and isinstance(parsed_result, dict) and parsed_result.get("passed") is True:
                    if parsed_result.get("schema") != RESULT_SCHEMA or parsed_result.get("archived_targets_used") is not False:
                        final_result_error = "modal control result schema or archived_targets_used invariant invalid"
                    elif not ledger_ok:
                        final_result_error = "progress ledger missing, errored, or sha256 mismatch"
                    elif not replays_ok:
                        final_result_error = "case replay files missing or sha256 mismatch"
                    elif not counts_ok:
                        final_result_error = "modal control coverage counts incomplete (expected 3 cases, 150 profiles, 50 shear)"
            except Exception as error:
                final_result_error = repr(error)
        else:
            final_result_error = "missing " + result_filename

        terminal_cases = ledger_summary.get("completed_cases", 0)
        terminal_profiles = ledger_summary.get("profiles_verified", 0)
        if isinstance(parsed_result, dict):
            if type(parsed_result.get("cases_completed")) is int:
                terminal_cases = max(terminal_cases, parsed_result["cases_completed"])
            if type(parsed_result.get("profiles_verified")) is int:
                terminal_profiles = max(terminal_profiles, parsed_result["profiles_verified"])

        try:
            accepting_cancellation = False
            terminal_signals = list(received_signals)
            if terminal_signals:
                stop_reason = stop_reason or "supervisor received signal"
            exit_code = None if process is None else process.returncode
            if exit_code == 0 and stop_reason is None and not final_result_passed:
                stop_reason = final_result_error or "final result missing or not passed"
            success = (
                exit_code == 0
                and stop_reason is None
                and not cleanup_errors
                and not relay_errors
                and not relay_active
                and disposition["status"] == "empty"
                and source_after == source_before
                and final_result_passed
            )
            record.update({
                "status": "passed" if success else "failed",
                "passed": success,
                "exit_code": exit_code,
                "final_result_passed": final_result_passed,
                "final_result_error": final_result_error,
                "elapsed_seconds": round(time.monotonic() - start, 6),
                "end_utc": datetime.now(timezone.utc).isoformat(),
                "stop_reason": stop_reason,
                "supervisor_error": supervisor_error,
                "group_disposition": disposition,
                "cleanup_events": cleanup_events,
                "cleanup_errors": cleanup_errors,
                "relay_errors": relay_errors,
                "relay_active_after_join": relay_active,
                "sanitized_child_headline_events": len(sanitized_headline_events),
                "received_signals": terminal_signals,
                "source_sha256_after": source_after,
                "derived_evidence_sha256": derived_hashes,
                "progress_ledger_summary": ledger_summary,
                "rss_sample_count": len(samples),
                "sampled_max_rss_bytes": max((s["rss_bytes"] for s in samples), default=None),
            })
            execution_persisted = False
            try:
                atomic_write_json(out / "execution.json", record)
                execution_persisted = (out / "execution.json").is_file()
            except Exception as error:
                record["passed"] = False
                record["status"] = "failed"
                record["stop_reason"] = record["stop_reason"] or ("execution record write failed: " + repr(error))
                success = False
            if not execution_persisted:
                record["passed"] = False
                record["status"] = "failed"
                success = False
            # Supervisor alone publishes terminal canonical_modal_controls_passed after durable execution.json.
            terminal_event = {
                "phase": "export",
                "step": 1 if success else 0,
                "of": 1,
                "unit": "bundle",
                "m": {
                    "canonical_modal_controls_passed": 1 if success else 0,
                    "canonical_modal_cases_completed": terminal_cases,
                    "canonical_modal_profiles_verified": terminal_profiles,
                },
            }
            try:
                write_console("::orx:: " + json.dumps(terminal_event, allow_nan=False) + "\n")
            except Exception:
                pass
        finally:
            for sig, handler in old_handlers.items():
                signal.signal(sig, handler)

    return 0 if record["passed"] else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description="Bounded local CPU supervisor for spatial canonical modal controls.")
    parser.add_argument("--config", default=str(HERE / "canonical_modal_control_config.json"))
    parser.add_argument("--module-dir", required=True, help="Directory holding staged quantum_bridge modules")
    parser.add_argument("--output-dir", required=True, help="Directory for execution.json and outputs")
    args = parser.parse_args(argv)

    config_path = Path(args.config).resolve()
    module_dir = Path(args.module_dir).resolve()
    out_dir = Path(args.output_dir).resolve()

    config = json.loads(config_path.read_text(encoding="utf-8"))
    # Pre-spawn refusal gate before child creation or scientific imports.
    validate_launch_authorization(config)
    validate_config_structure(config)

    driver_script = HERE / "canonical_modal_control_driver.py"
    watched = [config_path, driver_script, Path(__file__).resolve()]
    for mod_name in (
        "spatial_canonical_sources.py",
        "spatial_canonical_modal.py",
        "solid_harmonic_reference.py",
        "reduced_gaunt_exact.py",
        "reduced_gaunt_vertices.py",
        "higher_local_geometry.py",
        "spherical_york_reference.py",
        "run.py",
        "spherical_green_reference.py",
        "kelvin_exterior_reference.py",
    ):
        candidate = module_dir / mod_name
        if candidate.is_file():
            watched.append(candidate)
    common_reg = module_dir.parent / "common_regulator_identities.py"
    if common_reg.is_file():
        watched.append(common_reg)

    command = [
        sys.executable, "-I", "-B", str(driver_script),
        "--config", str(config_path),
        "--module-dir", str(module_dir),
        "--output-dir", str(out_dir),
    ]
    return supervise(out_dir, command, config, watched, cwd=HERE)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        sys.stderr.write(f"run_canonical_modal_controls_bounded refused/failed: {type(exc).__name__}: {exc}\n")
        sys.exit(1)
