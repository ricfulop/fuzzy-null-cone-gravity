#!/usr/bin/env python3
"""Thin bounded driver for exact spatial canonical source/Gram controls.

Refuses before any scientific import when launch_authorization is absent or
invalid. Constructs the ten raw basis tensors and both declared directions
from public primitives (five_polarizations, tensor_from_labels, local_geometry
with local_R_order=0, density_order=0, york_order=1), independently of the
held-out comparison fixture, then invokes run_spatial_canonical_controls once.

Passing this driver establishes exact source/Gram controls only. York pairings,
physical Ec, u4, independent H6, and amplitudes remain unavailable.
"""

from collections.abc import Mapping
from datetime import datetime, timezone
from fractions import Fraction as F
import argparse
import hashlib
import importlib
import json
import os
from pathlib import Path
import platform
import sys
import time
import traceback


EXPECTED_DIRECTIONS = ("pure_momentum_axis", "monopole_mixed")
EXPECTED_GROUPS = (
    "two_direction_raw_gram_span",
    "parity_preserving_nonorthogonal_shear",
    "strict_inputs_geometry_and_resource_guards",
    "immutability_preservation_and_failure_provenance",
)
PLAN_PHASES = {
    "setup": (1, "checks"),
    "input_construction": (2, "directions"),
    "controls": (4, "groups"),
    "export": (1, "bundle"),
}
UNAVAILABLE_OUTPUTS = (
    "g_York", "g_total", "kappa", "Ec", "gram_square_energy",
    "u4", "independent_H6", "four_graviton_amplitude",
)
PROGRESS_LEDGER_FILENAME = "canonical-control-progress.jsonl"


class ProgressLedgerLimitError(RuntimeError):
    """Append-only progress ledger exceeded the configured evidence byte cap."""
    bounded_resource_failure = True


class _ProgressLedger:
    """Bounded, flushed append-only JSONL progress ledger with sticky error latch."""

    def __init__(self, path, max_bytes, start_monotonic):
        if type(max_bytes) is not int or max_bytes < 1:
            raise ValueError("Progress ledger max_bytes must be a positive integer")
        self.path = Path(path)
        self.max_bytes = max_bytes
        self.start = start_monotonic
        self.bytes_written = 0
        self.events_written = 0
        self.error = None
        self.handle = self.path.open("xb")

    def append(self, kind, payload):
        if self.error is not None:
            raise RuntimeError("Progress ledger previously failed: " + self.error)
        try:
            record = {
                "seq": self.events_written + 1,
                "elapsed_seconds": round(time.monotonic() - self.start, 6),
                "kind": kind,
                **payload,
            }
            encoded = (json.dumps(record, ensure_ascii=True, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")
        except Exception as exc:
            self.error = repr(exc)
            raise
        if self.bytes_written + len(encoded) > self.max_bytes:
            self.error = f"progress ledger byte cap exceeded: {self.bytes_written + len(encoded)} > {self.max_bytes}"
            raise ProgressLedgerLimitError(self.error)
        try:
            self.handle.write(encoded)
            self.handle.flush()
        except Exception as exc:
            self.error = repr(exc)
            raise
        self.bytes_written += len(encoded)
        self.events_written += 1

    def close(self):
        if self.handle is not None and not self.handle.closed:
            try:
                self.handle.flush()
                self.handle.close()
            except Exception as exc:
                self.error = self.error or repr(exc)
                raise


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    data = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    with tmp.open("w", encoding="utf-8") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp, path)
    return sha256_file(path)


def emit_progress(**fields):
    print("::orx:: " + json.dumps(fields, allow_nan=False), flush=True)


def validate_launch_authorization(config, *, now_utc=None):
    """Refuse launch unless config carries explicit non-null authorization."""
    if not isinstance(config, Mapping):
        raise RuntimeError("Driver config must be a JSON object")
    if config.get("schema") != "spatial-canonical-control-driver-config-v1":
        raise RuntimeError("Unsupported driver config schema")
    auth = config.get("launch_authorization")
    if auth is None:
        raise RuntimeError("Refusing launch: launch_authorization is null")
    if not isinstance(auth, Mapping) or auth.get("approved") is not True:
        raise RuntimeError("Refusing launch: launch_authorization must set approved=true")
    for key in ("authorized_by", "authorization_ref", "authorized_utc"):
        val = auth.get(key)
        if not isinstance(val, str) or not val.strip():
            raise RuntimeError("Refusing launch: launch_authorization." + key + " is required")
    datetime.fromisoformat(auth["authorized_utc"].replace("Z", "+00:00"))
    expires = auth.get("expires_utc")
    if expires is not None:
        if not isinstance(expires, str) or not expires.strip():
            raise RuntimeError("Refusing launch: invalid expires_utc")
        exp_dt = datetime.fromisoformat(expires.replace("Z", "+00:00"))
        now = datetime.now(timezone.utc) if now_utc is None else now_utc
        if now >= exp_dt:
            raise RuntimeError("Refusing launch: launch_authorization has expired")
    if sys.flags.optimize or os.environ.get("PYTHONOPTIMIZE") not in (None, "", "0"):
        raise RuntimeError("Refusing launch: optimized Python disables scientific assertions")
    return dict(auth)


def validate_config_structure(config):
    if list(config.get("directions", [])) != list(EXPECTED_DIRECTIONS):
        raise ValueError("Config directions must be ['pure_momentum_axis', 'monopole_mixed']")
    geom = config.get("geometry_request")
    if geom != {"local_R_order": 0, "density_order": 0, "york_order": 1}:
        raise ValueError("geometry_request must be {local_R_order:0, density_order:0, york_order:1}")
    env = config.get("envelope", {})
    if env.get("target") != "local_cpu" or env.get("gpu_jobs") != 0 or env.get("remote_jobs") != 0:
        raise ValueError("Envelope must be local_cpu with zero GPU/remote jobs")
    for key in ("shared_budget", "compiler_caps", "control_caps"):
        if not isinstance(config.get(key), Mapping):
            raise ValueError("Config missing mapping: " + key)


def _import_scientific_modules(module_dir):
    """Late import executed ONLY after authorization and config checks pass."""
    if module_dir is not None:
        resolved = str(Path(module_dir).resolve())
        if resolved not in sys.path:
            sys.path.insert(0, resolved)
    mods = {}
    for name in (
        "reduced_gaunt_exact",
        "reduced_gaunt_vertices",
        "higher_local_geometry",
        "spherical_york_reference",
        "spatial_canonical_sources",
        "spatial_canonical_controls",
    ):
        mods[name] = importlib.import_module(name)
    return mods


def _verify_and_record_pins(config, mods, fixture_path):
    pins = config.get("source_pins", {})
    verify = bool(config.get("verify_source_pins", True))
    fixture_sha = sha256_file(fixture_path)
    expected_fixture = pins.get("fixture_sha256")
    if verify and expected_fixture and fixture_sha != expected_fixture:
        raise RuntimeError("Held-out fixture SHA256 mismatch: got " + fixture_sha)

    imported_pins = {}
    for name, mod in mods.items():
        mod_file = getattr(mod, "__file__", None)
        if mod_file and Path(mod_file).is_file():
            digest = sha256_file(mod_file)
            imported_pins[name] = {"path": str(Path(mod_file).resolve()), "sha256": digest}
        else:
            imported_pins[name] = {"path": None, "sha256": None}
    frozen_map = pins.get("frozen_modules_sha256", {})
    for rel_path in frozen_map:
        mod_name = Path(rel_path).stem
        if mod_name not in imported_pins and mod_name in sys.modules:
            mod_file = getattr(sys.modules[mod_name], "__file__", None)
            if mod_file and Path(mod_file).is_file():
                imported_pins[mod_name] = {"path": str(Path(mod_file).resolve()), "sha256": sha256_file(mod_file)}

    if verify:
        expected_ctrl = pins.get("repaired_controls_sha256")
        if expected_ctrl and imported_pins["spatial_canonical_controls"]["sha256"] != expected_ctrl:
            raise RuntimeError("Repaired spatial_canonical_controls.py SHA256 mismatch")
        for rel_path, expected_sha in frozen_map.items():
            mod_name = Path(rel_path).stem
            if mod_name not in imported_pins or imported_pins[mod_name]["sha256"] != expected_sha:
                raise RuntimeError("Frozen source SHA256 mismatch or missing transitive module: " + mod_name)
    return fixture_sha, imported_pins


def _build_inputs(mods, progress_cb, on_direction_done=None):
    """Construct ten raw basis tensors and both directions independently of fixture."""
    five_polarizations = mods["reduced_gaunt_exact"].five_polarizations
    tensor_from_labels = mods["reduced_gaunt_vertices"].tensor_from_labels
    local_geometry = mods["higher_local_geometry"].local_geometry

    zero = [[F(0)] * 3 for _ in range(3)]
    labels = five_polarizations()
    if len(labels) != 5:
        raise ValueError("five_polarizations must return exactly five polarization matrices")
    basis = ([tensor_from_labels(a, zero) for a in labels]
             + [tensor_from_labels(zero, a) for a in labels])
    if len(basis) != 10:
        raise ValueError("Basis construction must yield ten tensors (E0..E4, B0..B4)")

    axis = [[F(-1, 2), F(0), F(0)], [F(0), F(-1, 2), F(0)], [F(0), F(0), F(1)]]
    xz = [[F(0), F(0), F(1)], [F(0), F(0), F(0)], [F(1), F(0), F(0)]]
    direction_tensors = (
        ("pure_momentum_axis", [[{} for _ in range(3)] for _ in range(3)], tensor_from_labels(axis, zero)),
        ("monopole_mixed", tensor_from_labels(axis, zero), tensor_from_labels(zero, xz)),
    )
    local_by_direction = {}
    for index, (name, q_tensor, s_tensor) in enumerate(direction_tensors, start=1):
        geometry = local_geometry(
            q_tensor, s_tensor,
            local_R_order=0, density_order=0, york_order=1,
            progress=lambda ev, d=name: progress_cb("geometry", d, ev),
        )
        local_by_direction[name] = {"q": q_tensor, "s": s_tensor, "geometry": geometry}
        if on_direction_done is not None:
            on_direction_done(index, name)
        emit_progress(
            phase="input_construction", step=index, of=2, unit="directions",
            m={"canonical_control_directions_built": index},
        )
    return basis, local_by_direction


def _verify_final_control_result(result, config):
    if not isinstance(result, Mapping) or result.get("passed") is not True:
        raise AssertionError("Control suite did not return passed=True")
    records = result.get("records")
    if not isinstance(records, Mapping) or records.get("passed") is not True:
        raise AssertionError("Control records did not report passed=True")
    if tuple(records.get("control_groups", ())) != EXPECTED_GROUPS:
        raise AssertionError("Control groups do not match required four groups")
    groups = records.get("groups", [])
    if len(groups) != 4 or any(not g.get("passed") for g in groups):
        raise AssertionError("Not all four required control groups passed")
    rows = records.get("rows", [])
    if not rows or any(not r.get("passed") for r in rows):
        raise AssertionError("One or more control detail rows failed or missing")
    work = records.get("work", {})
    if work.get("preparations_completed") != 4:
        raise AssertionError("Expected exactly four completed preparations")
    if work.get("fixture_used_as_preparation_input") is not False:
        raise AssertionError("Fixture isolation invariant violated")
    for zero_key in ("green_solves", "field_evaluations", "numerical_quadratures", "geometry_rebuilds"):
        if work.get(zero_key) != 0:
            raise AssertionError("Unexpected non-zero work counter: " + zero_key)
    catalogues = result.get("catalogues")
    if not isinstance(catalogues, Mapping) or set(catalogues) != set(EXPECTED_DIRECTIONS):
        raise AssertionError("Returned catalogues do not contain both declared directions")
    return True


def run_driver(config_path, fixture_path, output_dir, *, module_dir=None, module_loader=None):
    """Execute one bounded canonical-control run after authorization verification."""
    start = time.monotonic()
    config_path = Path(config_path)
    fixture_path = Path(fixture_path)
    output_dir = Path(output_dir)

    config_sha = sha256_file(config_path)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    auth = validate_launch_authorization(config)
    validate_config_structure(config)

    output_dir.mkdir(parents=True, exist_ok=True)
    result_path = output_dir / "canonical-control-results.json"
    ledger_path = output_dir / PROGRESS_LEDGER_FILENAME
    max_ledger_bytes = config["control_caps"].get("max_evidence_bytes")
    if type(max_ledger_bytes) is not int or max_ledger_bytes < 1:
        raise ValueError("control_caps.max_evidence_bytes must be a positive integer")

    emit_progress(phase="setup", step=0, of=1, unit="checks")
    phase = "setup"
    phase_steps = {"setup": 0, "input_construction": 0, "controls": 0, "export": 0}
    phase_timings = {}
    partial_groups = []
    control_exception_event = None
    geometry_events = []
    ledger = None

    envelope = {
        "schema": "spatial-canonical-control-driver-result-v1",
        "passed": False,
        "final_checks_passed": False,
        "incomplete": True,
        "status": "in_progress",
        "scope": "exact spatial canonical source/Gram controls only; York pairings, Ec, u4, independent H6, and amplitudes remain unavailable",
        "full_functional_validation": False,
        "physical_error_certified": False,
        "unavailable_outputs": list(UNAVAILABLE_OUTPUTS),
        "cap_adequacy_measured": False,
        "unmetered_helper_work_covered_by_external_envelope_only": True,
        "launch_authorization": auth,
        "config_path": str(config_path.resolve()),
        "config_sha256": config_sha,
        "fixture_path": str(fixture_path.resolve()),
        "fixture_sha256": None,
        "imported_source_pins": {},
        "baseline_commit": config.get("source_pins", {}).get("baseline_commit"),
        "python_version": sys.version,
        "platform": platform.platform(),
        "start_utc": datetime.now(timezone.utc).isoformat(),
        "end_utc": None,
        "elapsed_seconds": 0.0,
        "failed_phase": None,
        "phase_timings_seconds": phase_timings,
        "geometry_progress_events": geometry_events,
        "progress_ledger": PROGRESS_LEDGER_FILENAME,
        "progress_ledger_max_bytes": max_ledger_bytes,
        "progress_ledger_bytes": 0,
        "progress_ledger_events": 0,
        "progress_ledger_sha256": None,
        "progress_ledger_error": None,
        "control_records": None,
        "partial_groups_completed": partial_groups,
        "control_exception_event": None,
        "error": None,
    }

    try:
        # Persist explicitly incomplete initial state and open flushed append-only ledger.
        atomic_write_json(result_path, envelope)
        ledger = _ProgressLedger(ledger_path, max_ledger_bytes, start)
        ledger.append("driver_started", {"config_sha256": config_sha, "phase": "setup"})

        t0 = time.monotonic()
        loader = _import_scientific_modules if module_loader is None else module_loader
        mods = loader(module_dir)
        fixture_sha, imported_pins = _verify_and_record_pins(config, mods, fixture_path)
        fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
        envelope["fixture_sha256"] = fixture_sha
        envelope["imported_source_pins"] = imported_pins
        phase_timings["setup"] = round(time.monotonic() - t0, 6)
        phase_steps["setup"] = 1
        ledger.append("setup_completed", {
            "fixture_sha256": fixture_sha,
            "imported_modules": sorted(imported_pins),
            "elapsed_setup_seconds": phase_timings["setup"],
        })
        atomic_write_json(result_path, envelope)
        emit_progress(phase="setup", step=1, of=1, unit="checks")

        phase = "input_construction"
        t1 = time.monotonic()

        def on_geometry_progress(stage, direction, ev):
            entry = {"direction": direction, "stage": stage, "event": ev}
            geometry_events.append(entry)
            ledger.append("geometry_progress", entry)

        def on_direction_done(index, direction_name):
            phase_steps["input_construction"] = index
            ledger.append("direction_prepared", {"index": index, "direction": direction_name})

        basis, local_by_direction = _build_inputs(mods, on_geometry_progress, on_direction_done)
        phase_timings["input_construction"] = round(time.monotonic() - t1, 6)

        phase = "controls"
        t2 = time.monotonic()
        budget = mods["spherical_york_reference"].WorkBudget(**config["shared_budget"])

        def on_control_progress(event):
            nonlocal control_exception_event
            stage = event.get("stage")
            if stage == "spatial_canonical_control_level_completed":
                ledger.append("control_level_completed", {
                    "control_group": event.get("control_group"),
                    "level_result": event.get("level_result"),
                })
            elif stage == "spatial_canonical_control_compiler_event":
                ledger.append("control_compiler_event", {
                    "control_group": event.get("control_group"),
                    "attempt": event.get("attempt"),
                    "expected_rejection": event.get("expected_rejection"),
                    "expected_rejection_name": event.get("expected_rejection_name"),
                    "compiler_event": event.get("compiler_event"),
                    "shared_budget": budget.snapshot(),
                })
            elif stage == "spatial_canonical_control_group_completed":
                grp = event.get("control_result", {})
                partial_groups.append({
                    "name": grp.get("name"),
                    "passed": grp.get("passed"),
                    "row_count": len(grp.get("rows", [])),
                })
                done = len(partial_groups)
                phase_steps["controls"] = done
                # Omit duplicated rows already written incrementally via control_level_completed.
                ledger.append("control_group_completed", {
                    "control_group": event.get("control_group"),
                    "name": grp.get("name"),
                    "passed": grp.get("passed"),
                    "acceptance_required": grp.get("acceptance_required"),
                    "row_count": len(grp.get("rows", [])),
                    "attempt_count": len(grp.get("preparation_attempts", [])),
                    "preparation_attempts": grp.get("preparation_attempts", []),
                    "work": grp.get("work"),
                    "shared_budget": budget.snapshot(),
                })
                emit_progress(
                    phase="controls", step=done, of=4, unit="groups",
                    m={"canonical_control_groups_completed": done},
                )
            elif stage == "spatial_canonical_control_exception":
                control_exception_event = event
                exr = event.get("exception_result", {})
                ledger.append("control_exception", {
                    "exception": exr.get("exception"),
                    "message": exr.get("message"),
                    "phase": exr.get("phase"),
                    "group": exr.get("group"),
                    "bounded_resource_failure": exr.get("bounded_resource_failure"),
                    "completed_groups": [
                        g.get("name") for g in exr.get("completed_groups", []) if isinstance(g, Mapping)
                    ],
                    "completed_row_count": len(exr.get("completed_rows", [])),
                    "attempt_count": len(exr.get("attempts", [])),
                    "work": exr.get("work"),
                    "shared_budget": budget.snapshot(),
                })
            else:
                ledger.append("control_event", {"stage": stage, "event": event})

        control_result = mods["spatial_canonical_controls"].run_spatial_canonical_controls(
            local_by_direction,
            basis,
            fixture,
            budget=budget,
            caps=config["compiler_caps"],
            control_caps=config["control_caps"],
            progress=on_control_progress,
        )
        phase_timings["controls"] = round(time.monotonic() - t2, 6)
        if ledger.error is not None:
            raise RuntimeError("Progress ledger failed during controls: " + ledger.error)

        phase = "export"
        t3 = time.monotonic()
        _verify_final_control_result(control_result, config)
        ledger.append("controls_completed", {
            "groups_completed": len(EXPECTED_GROUPS),
            "work": control_result["records"].get("work"),
            "shared_budget": budget.snapshot(),
        })
        ledger.close()
        if ledger.error is not None:
            raise RuntimeError("Progress ledger close failed: " + ledger.error)
        ledger_sha = sha256_file(ledger_path)

        envelope["control_records"] = control_result["records"]
        envelope["progress_ledger_bytes"] = ledger.bytes_written
        envelope["progress_ledger_events"] = ledger.events_written
        envelope["progress_ledger_sha256"] = ledger_sha
        envelope["progress_ledger_error"] = None
        envelope["final_checks_passed"] = True
        envelope["incomplete"] = False
        envelope["passed"] = True
        envelope["status"] = "passed"
        envelope["end_utc"] = datetime.now(timezone.utc).isoformat()
        envelope["elapsed_seconds"] = round(time.monotonic() - start, 6)
        phase_timings["export"] = round(time.monotonic() - t3, 6)

        written_sha = atomic_write_json(result_path, envelope)
        verified = json.loads(result_path.read_text(encoding="utf-8"))
        if (verified.get("passed") is not True
                or verified.get("final_checks_passed") is not True
                or verified.get("incomplete") is not False
                or verified.get("progress_ledger_sha256") != ledger_sha):
            raise RuntimeError("Durable result verification failed")

        phase_steps["export"] = 1
        # Provisional child completion only; supervisor owns terminal canonical_controls_passed.
        emit_progress(
            phase="export", step=1, of=1, unit="bundle",
            m={
                "canonical_control_child_completed": 1,
                "canonical_control_groups_completed": len(EXPECTED_GROUPS),
            },
        )
        return {
            "passed": True,
            "result_path": str(result_path),
            "result_sha256": written_sha,
            "ledger_path": str(ledger_path),
            "ledger_sha256": ledger_sha,
        }
    except Exception as exc:
        ledger_close_err = None
        if ledger is not None:
            try:
                ledger.close()
            except Exception as close_exc:
                ledger_close_err = repr(close_exc)
        envelope["passed"] = False
        envelope["final_checks_passed"] = False
        envelope["incomplete"] = True
        envelope["status"] = "failed"
        envelope["failed_phase"] = phase
        envelope["end_utc"] = datetime.now(timezone.utc).isoformat()
        envelope["elapsed_seconds"] = round(time.monotonic() - start, 6)
        envelope["control_exception_event"] = control_exception_event
        if ledger is not None:
            envelope["progress_ledger_bytes"] = ledger.bytes_written
            envelope["progress_ledger_events"] = ledger.events_written
            envelope["progress_ledger_error"] = ledger.error or ledger_close_err
        if ledger_path.is_file():
            try:
                envelope["progress_ledger_sha256"] = sha256_file(ledger_path)
            except Exception:
                pass
        envelope["error"] = {
            "exception": type(exc).__name__,
            "message": str(exc),
            "bounded_resource_failure": bool(getattr(exc, "bounded_resource_failure", False)),
            "traceback": traceback.format_exc(),
        }
        try:
            atomic_write_json(result_path, envelope)
        except Exception:
            pass
        phase_of, phase_unit = PLAN_PHASES.get(phase, (1, "checks"))
        emit_progress(
            phase=phase, step=phase_steps.get(phase, 0), of=phase_of, unit=phase_unit,
            m={
                "canonical_control_child_completed": 0,
                "canonical_control_groups_completed": len(partial_groups),
            },
        )
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description="Bounded spatial canonical controls driver.")
    parser.add_argument("--config", required=True, help="Path to canonical_control_config.json")
    parser.add_argument("--fixture", required=True, help="Path to held-out spatial_canonical_reference.json")
    parser.add_argument("--output-dir", required=True, help="Output directory for atomic results")
    parser.add_argument("--module-dir", default=None, help="Directory holding staged quantum_bridge modules")
    args = parser.parse_args(argv)
    try:
        run_driver(args.config, args.fixture, args.output_dir, module_dir=args.module_dir)
    except Exception as exc:
        sys.stderr.write(f"canonical_control_driver failed: {type(exc).__name__}: {exc}\n")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
