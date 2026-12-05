import copy
import json
from pathlib import Path

import pytest
import reproduce as reproduce_module

from reproduce import (
    AuditError,
    PreflightBlocked,
    canonical_json_bytes,
    load_json,
    make_handoff,
    parse_cpu_idle_pct,
    parse_memory_free_pct,
    runtime_preflight,
    sha256_bytes,
    sha256_file,
    summarize_source,
    validate_frozen_inputs,
    validate_handoff,
    validate_summary,
)


HERE = Path(__file__).resolve().parent
GATE = load_json(HERE / "design_gate.json")
PLAN = load_json(HERE / "g0_run_plan.json")
SOURCE_PATH = HERE / "source_table_f1.json"
SOURCE_BYTES = SOURCE_PATH.read_bytes()
SOURCE = json.loads(SOURCE_BYTES)
EXPECTED = GATE["g0_table_v_partial_audit"]["frozen_expected"]


def core_summary(source=SOURCE):
    return summarize_source(source)


def sample_handoff(summary=None):
    summary = core_summary() if summary is None else summary
    return make_handoff(
        summary,
        "a" * 64,
        "b" * 64,
        sha256_file(SOURCE_PATH),
        {
            "hostname": "test-local-mac",
            "platform": "Darwin arm64",
            "backend": "local",
            "threads": 1,
            "max_threads_per_run": 2,
            "cpu_idle_pct": 27.58,
            "cpu_idle_min_pct": 15.0,
            "memory_free_pct": 66.0,
            "memory_free_min_pct": 25.0,
            "estimated_peak_rss_mib": 64,
        },
        24 * 1024 * 1024,
        0.01,
    )


def test_frozen_primary_inputs_and_hashes_replay():
    validate_frozen_inputs(GATE, PLAN, SOURCE_BYTES)


def _patch_local_telemetry(monkeypatch, cpu_idle: float = 40.0, memory_free: float = 66.0) -> None:
    monkeypatch.setattr(reproduce_module.platform, "system", lambda: "Darwin")
    monkeypatch.setattr(reproduce_module.platform, "machine", lambda: "arm64")
    monkeypatch.setattr(reproduce_module.socket, "gethostname", lambda: "test-local-mac")

    def fake_command(command):
        if command == ["top", "-l", "1", "-n", "0"]:
            return f"CPU usage: 40% user, 20% sys, {cpu_idle}% idle\n"
        if command == ["memory_pressure"]:
            return f"System-wide memory free percentage: {memory_free}%\n"
        raise AssertionError(f"unexpected telemetry command: {command}")

    monkeypatch.setattr(reproduce_module, "_run_telemetry_command", fake_command)


def test_local_telemetry_parsers_accept_macos_formats_and_threshold_contacts():
    assert parse_cpu_idle_pct("CPU usage: 39.28% user, 33.13% sys, 27.58% idle") == 27.58
    assert parse_memory_free_pct("System-wide memory free percentage: 66%") == 66.0


@pytest.mark.parametrize(
    "parser,output",
    [
        (parse_cpu_idle_pct, "CPU usage: 90% user, 20% sys, 101% idle"),
        (parse_cpu_idle_pct, "CPU usage: user, system, idle"),
        (parse_memory_free_pct, "System-wide memory free percentage: -2%"),
        (parse_memory_free_pct, "memory pressure unknown"),
    ],
)
def test_local_telemetry_parsers_fail_closed(parser, output):
    with pytest.raises(PreflightBlocked):
        parser(output)


def test_local_runtime_preflight_accepts_exact_headroom_floors(monkeypatch):
    _patch_local_telemetry(monkeypatch, cpu_idle=15.0, memory_free=25.0)
    guard = runtime_preflight(copy.deepcopy(PLAN))
    assert guard["cpu_idle_pct"] == 15.0
    assert guard["memory_free_pct"] == 25.0
    assert guard["threads"] == 1
    assert guard["max_threads_per_run"] == 2


def test_local_runtime_preflight_backs_off_below_cpu_floor(monkeypatch):
    _patch_local_telemetry(monkeypatch, cpu_idle=14.99, memory_free=66.0)
    with pytest.raises(PreflightBlocked, match="CPU idle"):
        runtime_preflight(copy.deepcopy(PLAN))


def test_local_runtime_preflight_backs_off_below_memory_floor(monkeypatch):
    _patch_local_telemetry(monkeypatch, cpu_idle=60.0, memory_free=24.99)
    with pytest.raises(PreflightBlocked, match="free memory"):
        runtime_preflight(copy.deepcopy(PLAN))


def test_local_runtime_preflight_rejects_non_macos(monkeypatch):
    _patch_local_telemetry(monkeypatch)
    monkeypatch.setattr(reproduce_module.platform, "system", lambda: "Linux")
    with pytest.raises(PreflightBlocked, match="wrong local runner platform"):
        runtime_preflight(copy.deepcopy(PLAN))


@pytest.mark.parametrize(
    "field,value,message",
    [
        ("backend", "ssh", "explicit local backend"),
        ("threads", 3, "thread policy"),
        ("max_threads_per_run", 3, "thread policy"),
        ("cpu_idle_min_pct", 14.0, "thresholds"),
        ("memory_free_min_pct", 20.0, "thresholds"),
        ("cpu_telemetry_command", ["uptime"], "telemetry commands"),
    ],
)
def test_local_runtime_preflight_rejects_guard_mutations(monkeypatch, field, value, message):
    _patch_local_telemetry(monkeypatch)
    plan = copy.deepcopy(PLAN)
    plan["run"][field] = value
    with pytest.raises(PreflightBlocked, match=message):
        runtime_preflight(plan)


def test_table_v_reproduces_three_families_anomaly_cancellation_and_pairs():
    summary = core_summary()
    validate_summary(summary, EXPECTED)
    assert summary["left_10"] - summary["left_bar10"] == 3
    assert summary["left_bar5"] - summary["left_5"] == 3
    assert summary["vectorlike_5_pairs"] == 9
    assert summary["su5_cubic_anomaly_coefficient"] == 0


def test_all_frozen_rows_have_integral_four_coordinate_charge_vectors():
    assert len(SOURCE["rows"]) == 8
    assert core_summary()["integral_u1_coordinates_checked"] == 32
    assert core_summary()["u1_charge_coordinates_per_row"] == 4


def test_mutation_flipping_bar10_conjugation_breaks_frozen_index():
    mutant = copy.deepcopy(SOURCE)
    row = next(row for row in mutant["rows"] if row["su5_rep"] == "10" and row["conjugate"])
    row["conjugate"] = False
    with pytest.raises(AuditError, match="left_10"):
        validate_summary(core_summary(mutant), EXPECTED)


def test_mutation_dropping_a_bar5_multiplicity_breaks_frozen_index():
    mutant = copy.deepcopy(SOURCE)
    row = next(row for row in mutant["rows"] if row["su5_rep"] == "5" and row["conjugate"])
    row["multiplicity"] -= 1
    with pytest.raises(AuditError, match="left_bar5"):
        validate_summary(core_summary(mutant), EXPECTED)


def test_mutation_with_nonintegral_charge_is_rejected():
    mutant = copy.deepcopy(SOURCE)
    mutant["rows"][1]["u1_charges"][0] = 1.5
    with pytest.raises(AuditError, match="four integral"):
        core_summary(mutant)


def test_mutation_with_wrong_charge_dimension_is_rejected():
    mutant = copy.deepcopy(SOURCE)
    mutant["rows"][1]["u1_charges"].pop()
    with pytest.raises(AuditError, match="four integral"):
        core_summary(mutant)


def test_source_byte_tamper_is_caught_by_frozen_sha256():
    with pytest.raises(AuditError, match="pre-registered SHA-256"):
        validate_frozen_inputs(GATE, PLAN, SOURCE_BYTES + b" ")


def test_handoff_round_trip_and_payload_tamper_detection():
    summary = core_summary()
    handoff = sample_handoff(summary)
    validate_handoff(handoff, summary)
    tampered = copy.deepcopy(handoff)
    tampered["payload"]["summary"]["net_10_families"] = 4
    with pytest.raises(AuditError, match="payload hash mismatch"):
        validate_handoff(tampered, summary)


def test_handoff_runtime_guard_tamper_detection():
    summary = core_summary()
    handoff = sample_handoff(summary)
    handoff["payload"]["runtime_guard"]["memory_free_pct"] = 1.0
    with pytest.raises(AuditError, match="payload hash mismatch"):
        validate_handoff(handoff, summary)


@pytest.mark.parametrize(
    "field,value",
    [("cpu_idle_pct", 14.9), ("memory_free_pct", 24.9)],
)
def test_handoff_rejects_failed_headroom_even_with_recomputed_digest(field, value):
    summary = core_summary()
    handoff = sample_handoff(summary)
    handoff["payload"]["runtime_guard"][field] = value
    handoff["payload_sha256"] = sha256_bytes(canonical_json_bytes(handoff["payload"]))
    with pytest.raises(AuditError, match=f"{field} floor"):
        validate_handoff(handoff, summary)


def test_peak_rss_uses_macos_byte_units(monkeypatch):
    monkeypatch.setattr(reproduce_module.platform, "system", lambda: "Darwin")
    usage = type("Usage", (), {"ru_maxrss": 123456})()
    monkeypatch.setattr(reproduce_module.resource, "getrusage", lambda _who: usage)
    assert reproduce_module._peak_rss_bytes() == 123456


def test_handoff_cannot_be_promoted_to_full_link_verdict():
    summary = core_summary()
    handoff = sample_handoff(summary)
    handoff["payload"]["verdict"] = "C1_AND_C2_PATH_GO"
    handoff["payload_sha256"] = sha256_bytes(canonical_json_bytes(handoff["payload"]))
    with pytest.raises(AuditError, match="verdict must remain explicitly partial"):
        validate_handoff(handoff, summary)


def test_run_audit_writes_valid_json_and_reports_all_frozen_stages(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(reproduce_module, "RESULTS_PATH", tmp_path / "results.json")
    monkeypatch.setattr(reproduce_module, "HANDOFF_PATH", tmp_path / "handoff.json")
    monkeypatch.setattr(reproduce_module, "runtime_preflight", lambda _plan: {
        "hostname": "test-local-mac",
        "platform": "Darwin arm64",
        "backend": "local",
        "threads": 1,
        "max_threads_per_run": 2,
        "cpu_idle_pct": 27.58,
        "cpu_idle_min_pct": 15.0,
        "memory_free_pct": 66.0,
        "memory_free_min_pct": 25.0,
        "estimated_peak_rss_mib": 64,
    })
    summary = reproduce_module.run_audit()
    results = json.loads((tmp_path / "results.json").read_text(encoding="utf-8"))
    handoff = json.loads((tmp_path / "handoff.json").read_text(encoding="utf-8"))
    validate_handoff(handoff, {key: value for key, value in summary.items() if key not in {
        "elapsed_seconds", "runtime_guard", "peak_rss_bytes", "peak_rss_mib",
        "source_table_sha256", "design_gate_sha256", "run_plan_sha256"
    }})
    assert results["net_10_families"] == 3
    assert results["net_bar5_families"] == 3
    emitted = capsys.readouterr().out
    assert '"phase":"guard"' in emitted
    assert '"phase":"audit"' in emitted
    assert '"phase":"export"' in emitted


def test_duplicate_json_key_is_rejected(tmp_path):
    path = tmp_path / "duplicate.json"
    path.write_text('{"a": 1, "a": 2}', encoding="utf-8")
    with pytest.raises(AuditError, match="duplicate JSON key"):
        load_json(path)


def test_json_output_rejects_non_rfc8259_nan():
    with pytest.raises(ValueError):
        canonical_json_bytes({"not_json": float("nan")})

