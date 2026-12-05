"""Task-0 reachability and scope tests for the frozen gate decision rules."""
from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from pathlib import Path

import pytest

import verdict as V


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def frozen_gate():
    raw = GATE_PATH.read_bytes()
    gate = json.loads(raw.decode("utf-8"))
    return raw, gate, hashlib.sha256(raw).hexdigest()


def handoff_with(status="PASS"):
    raw, gate, digest = frozen_gate()
    return raw, gate, digest, {
        "schema_version": gate["schema_version"],
        "gate_id": gate["gate_id"],
        "gate_sha256": digest,
        "checks": [
            {"check": check, "status": status, "certified": status != "OPEN"}
            for check in gate["pre_registered_checks"]
        ],
        "z2_gauge_status": gate["decision_policy"]["z2_gauge_status"],
        "explicit_open_scope": gate["explicit_open_scope"],
    }


def evaluate(raw, handoff):
    handoff_raw = json.dumps(handoff, allow_nan=False, separators=(",", ":")).encode("utf-8")
    return V.evaluate(raw, handoff_raw)


def test_frozen_gate_digest_and_identity():
    _, gate, digest = frozen_gate()
    assert gate["gate_id"] == V.FROZEN_GATE_ID
    assert digest == V.FROZEN_GATE_SHA256


def test_all_registered_checks_reach_scoped_pass():
    raw, gate, _, handoff = handoff_with("PASS")
    result = evaluate(raw, handoff)
    assert result["status"] == "PASS"
    assert result["label"] == "GEOMETRIC_BISECTION_CANDIDATE"
    assert result["z2_gauge_status"] == "OPEN_UNTIL_NO_GLOBAL_SECTION_OR_INDEX_TWO_IS_PROVED"


def test_missing_or_open_check_reaches_hold():
    raw, gate, _, handoff = handoff_with("PASS")
    handoff["checks"].pop()
    assert evaluate(raw, handoff)["status"] == "HOLD"

    raw, gate, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "OPEN"
    assert evaluate(raw, handoff)["status"] == "HOLD"


def test_certified_failed_check_reaches_fail():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "FAIL"
    result = evaluate(raw, handoff)
    assert result["status"] == "FAIL"
    assert result["label"] == "STOP"


def test_uncertified_positive_or_negative_stays_open():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["certified"] = False
    assert evaluate(raw, handoff)["status"] == "HOLD"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = "FAIL"
    handoff["checks"][0]["certified"] = False
    assert evaluate(raw, handoff)["status"] == "HOLD"


def test_provenance_and_scope_cannot_be_laundered():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["gate_sha256"] = "0" * 64
    assert evaluate(raw, handoff)["status"] == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["z2_gauge_status"] = "CERTIFIED_Z2"
    assert evaluate(raw, handoff)["status"] == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["explicit_open_scope"] = []
    assert evaluate(raw, handoff)["status"] == "FAIL"


def test_duplicate_unknown_and_invalid_check_rows_fail_closed():
    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"].append(dict(handoff["checks"][0]))
    assert evaluate(raw, handoff)["status"] == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["check"] = "unregistered claim"
    assert evaluate(raw, handoff)["status"] == "FAIL"

    raw, _, _, handoff = handoff_with("PASS")
    handoff["checks"][0]["status"] = True
    assert evaluate(raw, handoff)["status"] == "FAIL"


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


def test_nonobject_handoff_fails_closed():
    raw, _, _, _ = handoff_with("PASS")
    assert V.evaluate(raw, b"[]")["status"] == "FAIL"
