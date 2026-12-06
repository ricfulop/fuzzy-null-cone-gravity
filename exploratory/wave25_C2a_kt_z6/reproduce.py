#!/usr/bin/env python3
"""Reproduce the frozen, bounded F1 Table V SU(5) chiral-index audit."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import resource
import socket
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
PLAN_PATH = HERE / "g0_run_plan.json"
SOURCE_PATH = HERE / "source_table_f1.json"
RESULTS_PATH = HERE / "results.json"
HANDOFF_PATH = HERE / "handoff.json"
EXPECTED_SOURCE_SHA256 = "d16d6dd9daef822bf11cef510989a1c2852b57a4f7fdd5caa07a6cf80b8d42fa"
EXPECTED_PLAN_SHA256 = "f38509f56a193983e9753b184adecc760e5592b057842a99982156f1e055bdd4"
MIB = 1024 * 1024


class AuditError(ValueError):
    """Raised when a frozen input, expectation, or handoff is inconsistent."""


class PreflightBlocked(RuntimeError):
    """Raised when a run must back off before touching the audit inputs."""


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise AuditError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def load_json(path: Path) -> dict[str, Any]:
    try:
        obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_object)
    except (OSError, json.JSONDecodeError) as exc:
        raise AuditError(f"cannot read strict JSON input {path.name}: {exc}") from exc
    if not isinstance(obj, dict):
        raise AuditError(f"{path.name} must contain a JSON object")
    return obj


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, sort_keys=True, separators=(",", ":")).encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def summarize_source(source: dict[str, Any]) -> dict[str, Any]:
    if source.get("schema_version") != "1.0":
        raise AuditError("unsupported source table schema")
    model = source.get("model")
    if not isinstance(model, dict) or model.get("name") != "F1":
        raise AuditError("source record is not the frozen F1 model")
    src = source.get("source")
    if not isinstance(src, dict) or (src.get("arxiv_id"), src.get("table"), src.get("human_page")) != (
        "hep-th/9701057v3", "V", 25
    ):
        raise AuditError("source identity must be hep-th/9701057v3 Table V, p. 25")
    if src.get("pdf_sha256") != "668a9918a5b45d7324425f256e97e362cdbbefaffeb34fb31e350bde6e39c28c":
        raise AuditError("source PDF hash differs from the pinned PDF")
    radii = model.get("u1_normalization_radii")
    if not isinstance(radii, list) or len(radii) != 4:
        raise AuditError("F1 must record four U(1) normalization radii")

    rows = source.get("rows")
    if not isinstance(rows, list) or len(rows) != 8:
        raise AuditError("the frozen SU(5)-charged table slice must contain 8 rows")
    counts = {"5": 0, "bar5": 0, "10": 0, "bar10": 0}
    seen_adjoint = 0
    integral_coordinates = 0
    for row_index, row in enumerate(rows):
        if not isinstance(row, dict):
            raise AuditError(f"row {row_index} must be an object")
        if row.get("sector") not in {"U", "T3", "T6"}:
            raise AuditError(f"row {row_index} has an unknown sector")
        rep = row.get("su5_rep")
        conjugate = row.get("conjugate")
        multiplicity = row.get("multiplicity")
        charges = row.get("u1_charges")
        if not isinstance(conjugate, bool):
            raise AuditError(f"row {row_index} conjugate flag must be boolean")
        if not _is_int(multiplicity) or multiplicity <= 0:
            raise AuditError(f"row {row_index} multiplicity must be a positive integer")
        if not isinstance(charges, list) or len(charges) != 4 or not all(_is_int(q) for q in charges):
            raise AuditError(f"row {row_index} must have four integral U(1) coordinates")
        integral_coordinates += len(charges)
        if rep == "24":
            if conjugate or multiplicity != 1 or charges != [0, 0, 0, 0] or row["sector"] != "U":
                raise AuditError("the adjoint 24 control row must be one neutral untwisted state")
            seen_adjoint += 1
            continue
        if rep not in {"5", "10"}:
            raise AuditError(f"row {row_index} has an unsupported SU(5) representation")
        key = f"bar{rep}" if conjugate else rep
        counts[key] += multiplicity
    if seen_adjoint != 1:
        raise AuditError("the neutral adjoint 24 control row must appear exactly once")

    net_10 = counts["10"] - counts["bar10"]
    net_5 = counts["5"] - counts["bar5"]
    anomaly = net_10 + net_5  # A(10)=A(5)=+1; conjugates contribute the opposite.
    return {
        "rows_checked": len(rows),
        "su5_charged_rows": len(rows) - seen_adjoint,
        "left_10": counts["10"],
        "left_bar10": counts["bar10"],
        "left_5": counts["5"],
        "left_bar5": counts["bar5"],
        "net_10_families": net_10,
        "net_bar5_families": -net_5,
        "vectorlike_10_pairs": min(counts["10"], counts["bar10"]),
        "vectorlike_5_pairs": min(counts["5"], counts["bar5"]),
        "su5_cubic_anomaly_coefficient": anomaly,
        "u1_charge_coordinates_per_row": 4,
        "integral_u1_coordinates_checked": integral_coordinates,
        "all_charge_coordinates_integral": True,
    }


def validate_frozen_inputs(gate: dict[str, Any], plan: dict[str, Any], source_bytes: bytes) -> None:
    if gate.get("design_gate_revision") != 4:
        raise AuditError("design gate revision 4 is required")
    if plan.get("frozen_gate_revision") != 4 or plan.get("experiment") != "wave25-C2a-G0-F1-table-v-chiral-index":
        raise AuditError("run plan does not match the frozen G0 experiment")
    if sha256_bytes(source_bytes) != EXPECTED_SOURCE_SHA256:
        raise AuditError("source table bytes differ from the pre-registered SHA-256")
    if sha256_file(PLAN_PATH) != EXPECTED_PLAN_SHA256:
        raise AuditError("run plan bytes differ from the pre-registered SHA-256")
    frozen = gate.get("g0_table_v_partial_audit")
    if not isinstance(frozen, dict) or frozen.get("status") != "FROZEN_BEFORE_RUN":
        raise AuditError("the bounded G0 subgate is not frozen")
    hashes = frozen.get("frozen_input_sha256")
    if hashes != {
        "source_table_f1.json": EXPECTED_SOURCE_SHA256,
        "g0_run_plan.json": EXPECTED_PLAN_SHA256,
    }:
        raise AuditError("gate input hashes differ from the frozen run plan")
    if plan.get("input_sha256") != {"source_table_f1.json": EXPECTED_SOURCE_SHA256}:
        raise AuditError("run-plan source hash differs from the frozen input")
    expected = frozen.get("frozen_expected")
    plan_expected = plan.get("frozen_expected")
    if not isinstance(expected, dict) or not isinstance(plan_expected, dict):
        raise AuditError("both gate and plan must freeze expected metrics")
    for name, value in expected.items():
        if plan_expected.get(name) != value:
            raise AuditError(f"gate and run plan disagree on {name}")


def validate_summary(summary: dict[str, Any], expected: dict[str, Any]) -> None:
    for name, value in expected.items():
        if summary.get(name) != value:
            raise AuditError(f"frozen metric mismatch for {name}: {summary.get(name)!r} != {value!r}")


def _payload_digest(payload: dict[str, Any]) -> str:
    return sha256_bytes(canonical_json_bytes(payload))


def validate_handoff(handoff: dict[str, Any], expected_summary: dict[str, Any]) -> None:
    payload = handoff.get("payload")
    if not isinstance(payload, dict):
        raise AuditError("handoff payload is missing")
    if handoff.get("payload_sha256") != _payload_digest(payload):
        raise AuditError("handoff payload hash mismatch")
    if payload.get("schema_version") != "1.0" or payload.get("scope") != "G0_TABLE_V_SU5_CHIRAL_INDEX_PARTIAL":
        raise AuditError("handoff schema or scope mismatch")
    if payload.get("verdict") != "PARTIAL_G0_PASS":
        raise AuditError("handoff verdict must remain explicitly partial")
    if payload.get("summary") != expected_summary:
        raise AuditError("handoff summary mismatch")
    if payload.get("broader_g0_status") != "OPEN":
        raise AuditError("broader G0 must remain OPEN")
    runtime_guard = payload.get("runtime_guard")
    if not isinstance(runtime_guard, dict):
        raise AuditError("handoff must carry the in-process runtime guard record")
    if runtime_guard.get("backend") != "local" or runtime_guard.get("platform") != "Darwin arm64":
        raise AuditError("handoff runtime guard must record the approved local platform")
    threads = runtime_guard.get("threads")
    max_threads = runtime_guard.get("max_threads_per_run")
    if not _is_int(threads) or not _is_int(max_threads) or threads < 1 or max_threads != 2 or threads > max_threads:
        raise AuditError("handoff runtime guard must record the frozen two-thread cap")
    for field, floor in (("cpu_idle_pct", 15.0), ("memory_free_pct", 25.0)):
        value = runtime_guard.get(field)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value < floor or value > 100.0:
            raise AuditError(f"handoff runtime guard violates the {field} floor")
    if runtime_guard.get("cpu_idle_min_pct") != 15.0 or runtime_guard.get("memory_free_min_pct") != 25.0:
        raise AuditError("handoff runtime guard thresholds differ from the frozen local gate")
    if not _is_int(payload.get("peak_rss_bytes")) or payload["peak_rss_bytes"] <= 0:
        raise AuditError("handoff must carry a positive measured peak RSS")
    if not isinstance(payload.get("elapsed_seconds"), (int, float)) or payload["elapsed_seconds"] < 0:
        raise AuditError("handoff elapsed time must be nonnegative")


def make_handoff(summary: dict[str, Any], gate_hash: str, plan_hash: str, source_hash: str,
                 runtime_guard: dict[str, Any], peak_rss_bytes: int, elapsed_seconds: float) -> dict[str, Any]:
    payload = {
        "schema_version": "1.0",
        "scope": "G0_TABLE_V_SU5_CHIRAL_INDEX_PARTIAL",
        "verdict": "PARTIAL_G0_PASS",
        "broader_g0_status": "OPEN",
        "gate_sha256": gate_hash,
        "run_plan_sha256": plan_hash,
        "source_table_sha256": source_hash,
        "source_pdf_sha256": "668a9918a5b45d7324425f256e97e362cdbbefaffeb34fb31e350bde6e39c28c",
        "summary": summary,
        "runtime_guard": runtime_guard,
        "peak_rss_bytes": peak_rss_bytes,
        "elapsed_seconds": elapsed_seconds,
        "limits": [
            "Only the SU(5)-charged F1 Table V entries and neutral adjoint control were reconstructed.",
            "No complete-spectrum, U(1) mass-map, coupling, matter-parity, stabilization, or overall C1/C2 verdict is claimed."
        ]
    }
    return {"payload": payload, "payload_sha256": _payload_digest(payload)}


def _run_telemetry_command(command: list[str]) -> str:
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=True, timeout=10)
    except (OSError, subprocess.SubprocessError) as exc:
        raise PreflightBlocked(f"telemetry command failed ({' '.join(command)}): {exc}") from exc
    return result.stdout + "\n" + result.stderr


def parse_cpu_idle_pct(output: str) -> float:
    for line in output.splitlines():
        if line.strip().startswith("CPU usage:"):
            match = re.search(r"([0-9]+(?:\.[0-9]+)?)%\s*idle\b", line)
            if match is None:
                break
            value = float(match.group(1))
            if 0.0 <= value <= 100.0:
                return value
            break
    raise PreflightBlocked("top output has no valid CPU idle percentage")


def parse_memory_free_pct(output: str) -> float:
    for line in output.splitlines():
        match = re.search(r"System-wide memory free percentage:\s*([0-9]+(?:\.[0-9]+)?)%", line)
        if match is not None:
            value = float(match.group(1))
            if 0.0 <= value <= 100.0:
                return value
            break
    raise PreflightBlocked("memory_pressure output has no valid system-wide free percentage")


def _peak_rss_bytes() -> int:
    if platform.system() == "Linux":
        try:
            for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) * 1024
        except (OSError, ValueError, IndexError):
            pass
        return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
    if platform.system() == "Darwin":
        # macOS reports ru_maxrss in bytes; Linux reports KiB.
        return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    raise PreflightBlocked(f"peak RSS units are not defined for {platform.system()}")


def runtime_preflight(plan: dict[str, Any]) -> dict[str, Any]:
    run = plan.get("run")
    if not isinstance(run, dict):
        raise PreflightBlocked("run guard contract is missing")
    system = platform.system()
    machine = platform.machine().lower()
    hostname = socket.gethostname()
    if run.get("backend") != "local":
        raise PreflightBlocked("revision-4 preflight requires an explicit local backend")
    if system != "Darwin" or machine not in {"arm64", "aarch64"}:
        raise PreflightBlocked(f"wrong local runner platform: {hostname} {system}/{machine}")
    threads = run.get("threads")
    max_threads = run.get("max_threads_per_run")
    if not _is_int(threads) or not _is_int(max_threads) or threads < 1 or max_threads != 2 or threads > max_threads:
        raise PreflightBlocked("thread policy must be a positive integer capped at two per run")
    cpu_floor = run.get("cpu_idle_min_pct")
    memory_floor = run.get("memory_free_min_pct")
    if (
        isinstance(cpu_floor, bool) or not isinstance(cpu_floor, (int, float)) or cpu_floor != 15.0
        or isinstance(memory_floor, bool) or not isinstance(memory_floor, (int, float)) or memory_floor != 25.0
    ):
        raise PreflightBlocked("local telemetry thresholds differ from the frozen 15% CPU / 25% memory gate")
    cpu_command = run.get("cpu_telemetry_command")
    memory_command = run.get("memory_telemetry_command")
    if cpu_command != ["top", "-l", "1", "-n", "0"] or memory_command != ["memory_pressure"]:
        raise PreflightBlocked("local telemetry commands differ from the frozen gate")
    cpu_idle_pct = parse_cpu_idle_pct(_run_telemetry_command(cpu_command))
    if cpu_idle_pct < float(cpu_floor):
        raise PreflightBlocked(f"CPU idle {cpu_idle_pct:.2f}% is below {cpu_floor:.2f}% guard")
    memory_free_pct = parse_memory_free_pct(_run_telemetry_command(memory_command))
    if memory_free_pct < float(memory_floor):
        raise PreflightBlocked(f"system-wide free memory {memory_free_pct:.2f}% is below {memory_floor:.2f}% guard")
    return {
        "hostname": hostname,
        "platform": f"{system} {machine}",
        "backend": "local",
        "threads": threads,
        "max_threads_per_run": max_threads,
        "cpu_idle_pct": cpu_idle_pct,
        "cpu_idle_min_pct": float(cpu_floor),
        "memory_free_pct": memory_free_pct,
        "memory_free_min_pct": float(memory_floor),
        "estimated_peak_rss_mib": int(run["estimated_peak_rss_mib"]),
    }


def _orx_report(phase: str, step: int, of: int, unit: str, measures: dict[str, Any] | None = None) -> None:
    item: dict[str, Any] = {"phase": phase, "step": step, "of": of, "unit": unit}
    if measures:
        item["m"] = measures
    print("::orx:: " + json.dumps(item, allow_nan=False, separators=(",", ":")), flush=True)


def run_audit() -> dict[str, Any]:
    started = time.monotonic()
    plan = load_json(PLAN_PATH)
    gate = load_json(GATE_PATH)
    source_bytes = SOURCE_PATH.read_bytes()
    validate_frozen_inputs(gate, plan, source_bytes)
    preflight = runtime_preflight(plan)
    _orx_report("guard", 1, 1, "preflight_checks", {
        "cpu_idle_pct": preflight["cpu_idle_pct"],
        "memory_free_pct": preflight["memory_free_pct"],
        "peak_rss_mib": 0.0,
    })
    source = json.loads(source_bytes.decode("utf-8"), object_pairs_hook=_unique_object)
    if not isinstance(source, dict):
        raise AuditError("source table must be a JSON object")

    rows = source["rows"]
    for index, _ in enumerate(rows, start=1):
        _orx_report("audit", index, len(rows), "source_rows", {
            "rows_checked": index
        })
    summary = summarize_source(source)
    expected = gate["g0_table_v_partial_audit"]["frozen_expected"]
    validate_summary(summary, expected)
    # Keep the source-row progress reports as stage counts; the final exact values are emitted below.
    summary["elapsed_seconds"] = round(time.monotonic() - started, 6)
    summary["runtime_guard"] = preflight
    summary["peak_rss_bytes"] = _peak_rss_bytes()
    summary["peak_rss_mib"] = round(summary["peak_rss_bytes"] / MIB, 3)
    summary["source_table_sha256"] = sha256_bytes(source_bytes)
    summary["design_gate_sha256"] = sha256_file(GATE_PATH)
    summary["run_plan_sha256"] = sha256_file(PLAN_PATH)
    core_summary = {key: value for key, value in summary.items() if key not in {
        "elapsed_seconds", "runtime_guard", "peak_rss_bytes", "peak_rss_mib",
        "source_table_sha256", "design_gate_sha256", "run_plan_sha256"
    }}
    handoff = make_handoff(
        core_summary,
        summary["design_gate_sha256"], summary["run_plan_sha256"], summary["source_table_sha256"],
        preflight, summary["peak_rss_bytes"], summary["elapsed_seconds"]
    )
    RESULTS_PATH.write_text(json.dumps(summary, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    HANDOFF_PATH.write_text(json.dumps(handoff, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    validate_handoff(handoff, core_summary)
    _orx_report("export", 1, 1, "handoff", {
        "partial_g0_pass": 1,
        "cpu_idle_pct": preflight["cpu_idle_pct"],
        "memory_free_pct": preflight["memory_free_pct"],
        "net_10_families": summary["net_10_families"],
        "net_bar5_families": summary["net_bar5_families"],
        "vectorlike_5_pairs": summary["vectorlike_5_pairs"],
        "anomaly": summary["su5_cubic_anomaly_coefficient"],
        "peak_rss_mib": summary["peak_rss_mib"],
    })
    print(json.dumps({"verdict": "PARTIAL_G0_PASS", "summary": summary, "handoff_sha256": handoff["payload_sha256"]},
                     sort_keys=True, allow_nan=False), flush=True)
    return summary


def main() -> int:
    try:
        run_audit()
    except PreflightBlocked as exc:
        print(json.dumps({"verdict": "ABORTED_GUARD", "reason": str(exc)}, sort_keys=True, allow_nan=False), file=sys.stderr)
        return 2
    except AuditError as exc:
        print(json.dumps({"verdict": "SCOPED_FAIL", "reason": str(exc)}, sort_keys=True, allow_nan=False), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
