#!/usr/bin/env python3
"""Reproduce the frozen, bounded F1 Table V SU(5) chiral-index audit."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import resource
import socket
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
EXPECTED_PLAN_SHA256 = "a55064d4941c4ee6ab876eaf1807b9d2a0fb1209248ec89eaa36e5a8bc29815e"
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
    if gate.get("design_gate_revision") != 3:
        raise AuditError("design gate revision 3 is required")
    if plan.get("frozen_gate_revision") != 3 or plan.get("experiment") != "wave25-C2a-G0-F1-table-v-chiral-index":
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
    if not isinstance(payload.get("runtime_guard"), dict):
        raise AuditError("handoff must carry the in-process runtime guard record")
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


def _read_mem_available_bytes() -> int:
    try:
        for line in Path("/proc/meminfo").read_text(encoding="ascii").splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError) as exc:
        raise PreflightBlocked(f"cannot read in-process MemAvailable: {exc}") from exc
    raise PreflightBlocked("MemAvailable is absent from /proc/meminfo")


def _read_loadavg_1m() -> float:
    try:
        return float(Path("/proc/loadavg").read_text(encoding="ascii").split()[0])
    except (OSError, ValueError, IndexError) as exc:
        raise PreflightBlocked(f"cannot read load average: {exc}") from exc


def _peak_rss_bytes() -> int:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)


def runtime_preflight(plan: dict[str, Any]) -> dict[str, Any]:
    run = plan.get("run")
    if not isinstance(run, dict):
        raise PreflightBlocked("run guard contract is missing")
    system = platform.system()
    machine = platform.machine().lower()
    hostname = socket.gethostname()
    if system != "Linux" or machine not in {"aarch64", "arm64"} or hostname != run.get("expected_host_identity"):
        raise PreflightBlocked(f"wrong runner identity/platform: {hostname} {system}/{machine}")
    load_1m = _read_loadavg_1m()
    if load_1m > float(run["loadavg_1m_max"]):
        raise PreflightBlocked(f"load average {load_1m:.2f} exceeds {run['loadavg_1m_max']}")
    mem_available = _read_mem_available_bytes()
    estimated_peak = int(run["estimated_peak_rss_mib"]) * MIB
    minimum_available = int(run["minimum_mem_available_multiple"]) * estimated_peak
    if mem_available < minimum_available:
        raise PreflightBlocked(
            f"MemAvailable {mem_available / MIB:.1f} MiB is below {minimum_available / MIB:.1f} MiB guard"
        )
    return {
        "hostname": hostname,
        "platform": f"{system} {machine}",
        "threads": 1,
        "loadavg_1m": load_1m,
        "loadavg_1m_max": float(run["loadavg_1m_max"]),
        "mem_available_mib_start": round(mem_available / MIB, 3),
        "minimum_mem_available_mib": round(minimum_available / MIB, 3),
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
    preflight = runtime_preflight(plan)
    _orx_report("guard", 1, 1, "preflight_checks", {
        "loadavg_1m": preflight["loadavg_1m"],
        "mem_available_mib": preflight["mem_available_mib_start"],
        "peak_rss_mib": 0.0,
    })
    gate = load_json(GATE_PATH)
    source_bytes = SOURCE_PATH.read_bytes()
    validate_frozen_inputs(gate, plan, source_bytes)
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
