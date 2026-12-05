"""Synthetic reachability and scope controls for the frozen gate rules."""
from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from pathlib import Path

import pytest

import verdict as V
import verdict_guarded as G


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def frozen_gate():
    raw = GATE_PATH.read_bytes()
    gate = json.loads(raw.decode("utf-8"))
    return raw, gate, hashlib.sha256(raw).hexdigest()


GATE_RAW, GATE, GATE_SHA256 = frozen_gate()


def handoff_with(status="PASS"):
    raw, gate, digest = frozen_gate()
    return raw, gate, digest, {
        "schema_version": gate["schema_version"],
        "gate_id": gate["gate_id"],
        "gate_sha256": digest,
        "control_classification": "SYNTHETIC_REACHABILITY_ONLY",
        "checks": [
            {"check": check, "status": status, "certified": status != "OPEN"}
            for check in gate["pre_registered_checks"]
        ],
        "z2_gauge_status": gate["decision_policy"]["z2_gauge_status"],
        "explicit_open_scope": gate["explicit_open_scope"],
    }


def physical_handoff():
    return {
        "schema_version": GATE["schema_version"],
        "gate_id": GATE["gate_id"],
        "gate_sha256": GATE_SHA256,
        "control_classification": "PHYSICAL_GEOMETRY",
        "tracked_run": False,
        "launch_json": False,
        "z2_gauge_status": GATE["decision_policy"]["z2_gauge_status"],
        "explicit_open_scope": GATE["explicit_open_scope"],
        "evidence_sha256": {
            check: "a" * 64 for check in GATE["pre_registered_checks"]
        },
    }


def dump(value):
    return json.dumps(value, allow_nan=False, separators=(",", ":")).encode("utf-8")


def evaluate(raw, handoff):
    return V.evaluate(raw, dump(handoff))


def decision_status(result):
    assert result["status"] == "SYNTHETIC_CONTROL_ONLY"
    return result["decision_path"]["status"]


def test_frozen_gate_digest_and_identity():
    _, gate, digest = frozen_gate()
    assert gate["gate_id"] == V.FROZEN_GATE_ID
    assert digest == V.FROZEN_GATE_SHA256


def test_synthetic_fixture_reaches_scoped_pass_path_without_physical_pass():
    raw, gate, _, handoff = handoff_with("PASS")
    result = evaluate(raw, handoff)
    assert result["status"] == "SYNTHETIC_CONTROL_ONLY"
    assert result["label"] == "SYNTHETIC_CONTROL_ONLY"
    assert result["decision_path"]["status"] == "PASS"
    assert result["decision_path"]["label"] == "GEOMETRIC_BISECTION_CANDIDATE"
    assert result["decision_path"]["z2_gauge_status"] == "OPEN_UNTIL_NO_GLOBAL_SECTION_OR_INDEX_TWO_IS_PROVED"

    handoff["control_classification"] = "PHYSICAL_GEOMETRY"
    result = evaluate(raw, handoff)
    assert result["status"] == "HOLD"
    assert "decision_path" not in result


def test_missing_or_open_check_reaches_hold():
    raw, gate, _, handoff = handoff_with("PASS")
    handoff["checks"].pop()
    assert decision_status(evaluate(raw, handoff)) == "HOLD"

    raw, gate, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "OPEN"
    handoff["checks"][0]["certified"] = False
    assert decision_status(evaluate(raw, handoff)) == "HOLD"


def test_certified_failed_check_reaches_fail():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "FAIL"
    result = evaluate(raw, handoff)
    assert decision_status(result) == "FAIL"
    assert result["decision_path"]["label"] == "STOP"


def test_uncertified_positive_or_negative_stays_open():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["certified"] = False
    assert decision_status(evaluate(raw, handoff)) == "HOLD"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "FAIL"
    handoff["checks"][0]["certified"] = False
    assert decision_status(evaluate(raw, handoff)) == "HOLD"


def test_provenance_and_scope_cannot_be_laundered():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["gate_sha256"] = "0" * 64
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["z2_gauge_status"] = "CERTIFIED_Z2"
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["explicit_open_scope"] = []
    assert decision_status(evaluate(raw, handoff)) == "FAIL"


def test_duplicate_unknown_and_invalid_check_rows_fail_closed():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"].append(dict(handoff["checks"][0]))
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["check"] = "unregistered claim"
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = True
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["extra"] = "unregistered"
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0].pop("certified")
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["certified"] = 1
    assert decision_status(evaluate(raw, handoff)) == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "OPEN"
    handoff["checks"][0]["certified"] = True
    assert decision_status(evaluate(raw, handoff)) == "FAIL"


def test_guarded_physical_entrypoint_requires_evidence_verifiers(monkeypatch):
    handoff = physical_handoff()
    result = G.evaluate_physical(GATE_RAW, dump(handoff))
    assert result["status"] == "HOLD"

    handoff["checks"] = [{"check": name, "status": "PASS", "certified": True}
                          for name in GATE["pre_registered_checks"]]
    assert G.evaluate_physical(GATE_RAW, dump(handoff))["status"] == "FAIL"

    handoff.pop("checks")
    monkeypatch.setattr(G, "EVIDENCE_VERIFIERS", {
        name: lambda _: True for name in GATE["pre_registered_checks"]
    })
    assert G.evaluate_physical(GATE_RAW, dump(handoff))["status"] == "HOLD"


def test_guarded_physical_checks_invalid_present_fields_before_hold():
    invalid_fields = {
        "gate_sha256": "0" * 64,
        "tracked_run": True,
        "launch_json": True,
        "z2_gauge_status": "CERTIFIED_Z2",
        "explicit_open_scope": [],
    }
    for key, value in invalid_fields.items():
        handoff = physical_handoff()
        handoff.pop("evidence_sha256")
        handoff[key] = value
        assert G.evaluate_physical(GATE_RAW, dump(handoff))["status"] == "FAIL"

    handoff = physical_handoff()
    missing = next(iter(handoff["evidence_sha256"]))
    handoff["evidence_sha256"].pop(missing)
    handoff["evidence_sha256"] = {
        name: "BAD_SHA" for name in handoff["evidence_sha256"]
    }
    assert G.evaluate_physical(GATE_RAW, dump(handoff))["status"] == "FAIL"

    handoff = physical_handoff()
    handoff.pop("evidence_sha256")
    handoff["control_classification"] = "BOGUS"
    assert G.evaluate_physical(GATE_RAW, dump(handoff))["status"] == "FAIL"

    physical_raw = dump(physical_handoff())
    assert V.evaluate(b"corrupt_gate", physical_raw)["status"] == "FAIL"


def test_gate_parser_rejects_duplicate_keys_and_nonfinite_values():
    with pytest.raises(ValueError):
        V.load_gate_bytes(b'{"gate_id":"one","gate_id":"two"}')
    with pytest.raises(ValueError):
        V.load_gate_bytes(b'{"value":NaN}')
    with pytest.raises(ValueError):
        V.load_handoff_bytes(b'{"value":1,"value":2}')
    with pytest.raises(ValueError):
        V.load_handoff_bytes(b'{"value":Infinity}')
    assert V.load_handoff_bytes(b'{"value":1e400}') == {"value": Decimal("1e400")}
    assert V.load_handoff_bytes(b'{"value":1e-400}') == {"value": Decimal("1e-400")}


def test_nonobject_handoff_fails_closed():
    raw, _, _, _ = handoff_with("PASS")
    assert V.evaluate(raw, b"[]")["status"] == "FAIL"
