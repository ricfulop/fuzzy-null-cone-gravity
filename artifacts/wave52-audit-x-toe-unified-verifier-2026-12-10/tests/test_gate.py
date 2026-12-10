"""Frozen Task-0 tests for the Wave 52 Track 3 audit gate and reducer."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("w52_xtoe_audit_gate", HERE / "verdict.py")
AUDIT = module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


def full_record():
    return {
        "completed": dict.fromkeys(AUDIT.GATE["required_probes"], True),
        "repair_sets": {
            name: {
                "physical_counterfactual_complete": True,
                "reducer_sha256": AUDIT.TARGET_REDUCER_SHA256,
                "verdict": AUDIT.TARGET_PASS,
                "physical_failure": False,
            }
            for name in AUDIT.GATE["repair_sets"]
        },
        "physical_refutations": [],
        "amendments": [],
    }


@pytest.mark.parametrize(
    "amendments, expected",
    [
        ([], "VERIFIED"),
        (["G01:card_quarantine_unvalidated_by_reducer"], "AMENDED"),
    ],
)
def test_complete_closure_verified_vs_amended(amendments, expected):
    result = AUDIT.reduce(full_record() | {"amendments": amendments})
    assert result["verdict"] == expected
    assert result["pending"] == []
    assert result["physical_refutations"] == []


def test_physical_refutation_requires_f0_and_complete_counterfactual():
    record = full_record()
    record["repair_sets"]["F2"]["verdict"] = AUDIT.TARGET_REJECT
    record["repair_sets"]["F2"]["physical_failure"] = True
    out = AUDIT.reduce(record)
    assert out["verdict"] == "REFUTED"
    assert out["reducer_physical_failures"] == ["F2"]

    record["repair_sets"]["F2"]["physical_counterfactual_complete"] = False
    out = AUDIT.reduce(record)
    assert out["verdict"] is None
    assert "F2" in out["pending"]

    record["repair_sets"]["F2"]["physical_counterfactual_complete"] = True
    record["repair_sets"]["F0"]["verdict"] = AUDIT.TARGET_REJECT
    out = AUDIT.reduce(record)
    assert out["verdict"] is None
    assert "F0" in out["pending"]


def test_schema_or_digest_rejection_is_unresolved_not_refuted():
    record = full_record()
    record["repair_sets"]["F1"]["verdict"] = AUDIT.TARGET_REJECT
    record["repair_sets"]["F1"]["physical_failure"] = False
    out = AUDIT.reduce(record)
    assert out["verdict"] is None
    assert "F1" in out["pending"]
    assert out["physical_refutations"] == []


def test_direct_physical_refutation_list_overrides_amendments():
    record = full_record()
    record["physical_refutations"] = ["probe_b:klt_indefinite_block"]
    record["amendments"] = ["G01:card_quarantine_unvalidated_by_reducer"]
    out = AUDIT.reduce(record)
    assert out["verdict"] == "REFUTED"
    assert "probe_b:klt_indefinite_block" in out["physical_refutations"]


def test_reducer_sha_mismatch_fails_closed():
    record = full_record()
    record["repair_sets"]["F3"]["reducer_sha256"] = "0" * 64
    out = AUDIT.reduce(record)
    assert out["verdict"] is None
    assert "F3" in out["pending"]


def test_missing_probe_or_empty_record_fails_closed():
    assert AUDIT.reduce({})["verdict"] is None
    record = full_record()
    record["completed"]["probe_c_gigalean_9_pins"] = False
    out = AUDIT.reduce(record)
    assert out["verdict"] is None
    assert "probe_c_gigalean_9_pins" in out["pending"]


def test_frozen_gate_cardinalities():
    assert len(AUDIT.GATE["required_probes"]) == 16
    assert set(AUDIT.GATE["level4_tampers"]) == {f"G{i:02}" for i in range(1, 11)}
    assert set(AUDIT.GATE["repair_sets"]) == {"F0", "F1", "F2", "F3", "F123"}
    assert len(AUDIT.GATE["forbidden_ancestors"]) == 4
    assert len(AUDIT.GATE["forbidden_byte_sequences"]) == 4


@pytest.mark.parametrize(
    "payload",
    [b"NaN", b"Infinity", b"-Infinity", b"1e400", b'{"a":1,"a":2}'],
)
def test_strict_json_parser(payload):
    with pytest.raises(ValueError):
        AUDIT.parse(payload)


def test_hygiene_passes_on_lane_and_rejects_banned_bytes(tmp_path):
    AUDIT.hygiene(HERE)
    for idx, codes in enumerate(AUDIT.GATE["forbidden_byte_sequences"]):
        bad_dir = tmp_path / f"bad_{idx}"
        bad_dir.mkdir()
        (bad_dir / "leak.txt").write_bytes(b"prefix_" + bytes(codes) + b"_suffix")
        with pytest.raises(ValueError, match="forbidden content"):
            AUDIT.hygiene(bad_dir)
