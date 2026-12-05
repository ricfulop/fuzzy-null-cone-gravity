import copy
import json
from pathlib import Path

import pytest
import reproduce as reproduce_module

from reproduce import (
    AuditError,
    canonical_json_bytes,
    load_json,
    make_handoff,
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
            "hostname": "spark-0808",
            "platform": "Linux aarch64",
            "threads": 1,
            "loadavg_1m": 1.0,
            "loadavg_1m_max": 24.0,
            "mem_available_mib_start": 14336.0,
            "minimum_mem_available_mib": 128.0,
            "estimated_peak_rss_mib": 64,
        },
        24 * 1024 * 1024,
        0.01,
    )


def test_frozen_primary_inputs_and_hashes_replay():
    validate_frozen_inputs(GATE, PLAN, SOURCE_BYTES)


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
    handoff["payload"]["runtime_guard"]["mem_available_mib_start"] = 1.0
    with pytest.raises(AuditError, match="payload hash mismatch"):
        validate_handoff(handoff, summary)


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
        "hostname": "spark-0808",
        "platform": "Linux aarch64",
        "threads": 1,
        "loadavg_1m": 1.0,
        "loadavg_1m_max": 24.0,
        "mem_available_mib_start": 14336.0,
        "minimum_mem_available_mib": 128.0,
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

