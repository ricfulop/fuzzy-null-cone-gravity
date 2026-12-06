"""Synthetic decision-path controls for the genus-one Z2 preflight.

This reducer accepts caller-supplied statuses only to exercise the frozen
decision paths. Its top-level result is always SYNTHETIC_CONTROL_ONLY; it must
not be used as evidence of geometry. Physical evaluations go through
``verdict_guarded.evaluate_physical``, which remains HOLD until pinned witness
payloads have independent in-code verifiers.
"""
from __future__ import annotations

from collections.abc import Mapping
from decimal import Decimal
import hashlib
import json


FROZEN_GATE_ID = "W25-GENUS1-Z2-NONTORIC-PREFLIGHT"
FROZEN_GATE_SHA256 = "90f502c34c53f2203e28797c5767b556f2c31c83d1553a3f047bed8358e6b11d"
VALID_CHECK_STATUSES = frozenset({"PASS", "FAIL", "OPEN"})


def _load_object_bytes(raw: bytes, label: str) -> dict:
    """Parse one JSON object, rejecting duplicate keys and non-finite numbers."""
    if not isinstance(raw, bytes):
        raise TypeError(f"{label} input must be raw bytes")

    def unique_object(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key: {key}")
            obj[key] = value
        return obj

    def reject_constant(token):
        raise ValueError(f"non-finite JSON constant: {token}")

    data = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=unique_object,
        parse_constant=reject_constant,
        parse_float=Decimal,
    )
    if not isinstance(data, dict):
        raise ValueError(f"{label} JSON root must be an object")
    return data


def load_gate_bytes(raw: bytes) -> tuple[dict, str]:
    """Parse the frozen gate and return its digest over the original bytes."""
    data = _load_object_bytes(raw, "gate")
    return data, hashlib.sha256(raw).hexdigest()


def load_handoff_bytes(raw: bytes) -> dict:
    """Parse handoff JSON strictly before any gate decision is made."""
    return _load_object_bytes(raw, "handoff")


def evaluate(gate_raw: bytes, handoff_raw: bytes) -> dict:
    """Exercise the decision path using an explicitly synthetic fixture.

    Caller-supplied rows are never returned as a physical PASS. Inputs without
    the synthetic marker are held for the separate guarded physical entrypoint.
    """
    try:
        gate, gate_digest = load_gate_bytes(gate_raw)
    except (TypeError, UnicodeDecodeError, ValueError):
        return _result("FAIL", "gate is not strict valid JSON")

    if (gate_digest != FROZEN_GATE_SHA256
            or gate.get("gate_id") != FROZEN_GATE_ID
            or not isinstance(gate.get("pre_registered_checks"), list)
            or not isinstance(gate.get("explicit_open_scope"), list)
            or not isinstance(gate.get("decision_policy"), Mapping)):
        return _result("FAIL", "frozen gate identity or digest mismatch")

    try:
        handoff = load_handoff_bytes(handoff_raw)
    except (TypeError, UnicodeDecodeError, ValueError):
        return _result("FAIL", "handoff is not strict valid JSON")

    if handoff.get("control_classification") != "SYNTHETIC_REACHABILITY_ONLY":
        return _result("HOLD", "the baseline reducer accepts synthetic fixtures only")

    decision_path = _evaluate_decision_path(gate_raw, handoff_raw)
    return {
        "status": "SYNTHETIC_CONTROL_ONLY",
        "label": "SYNTHETIC_CONTROL_ONLY",
        "decision_path": decision_path,
    }


def _evaluate_decision_path(gate_raw: bytes, handoff_raw: bytes) -> dict:
    """Return the internal PASS/HOLD/FAIL path for a marked test fixture.

    Missing registered results remain HOLD. A certified failed check is FAIL.
    This internal result is only nested under the public synthetic-only result.
    Provenance or scope violations fail closed.
    """
    try:
        gate, gate_sha256 = load_gate_bytes(gate_raw)
        handoff = load_handoff_bytes(handoff_raw)
    except (TypeError, UnicodeDecodeError, ValueError):
        return _result("FAIL", "gate or handoff is not strict valid JSON")

    if (gate.get("gate_id") != FROZEN_GATE_ID
            or gate_sha256 != FROZEN_GATE_SHA256
            or not isinstance(gate.get("pre_registered_checks"), list)
            or not isinstance(gate.get("explicit_open_scope"), list)
            or not isinstance(gate.get("decision_policy"), Mapping)):
        return _result("FAIL", "frozen gate identity or digest mismatch")

    if (handoff.get("schema_version") != gate.get("schema_version")
            or handoff.get("gate_id") != FROZEN_GATE_ID
            or handoff.get("gate_sha256") != FROZEN_GATE_SHA256):
        return _result("FAIL", "handoff is not bound to the frozen gate")

    policy = gate["decision_policy"]
    if handoff.get("z2_gauge_status") != policy.get("z2_gauge_status"):
        return _result("FAIL", "handoff overstates or changes the frozen Z2 gauge scope")
    if handoff.get("explicit_open_scope") != gate["explicit_open_scope"]:
        return _result("FAIL", "handoff changed the frozen open scope")

    expected = gate["pre_registered_checks"]
    if not all(isinstance(x, str) and x for x in expected) or len(set(expected)) != len(expected):
        return _result("FAIL", "frozen gate check list is malformed")

    rows = handoff.get("checks")
    if rows is None:
        return _result("HOLD", "check results are not present")
    if not isinstance(rows, list):
        return _result("FAIL", "check results must be a list")

    statuses = {}
    for row in rows:
        if not isinstance(row, Mapping):
            return _result("FAIL", "check result row is malformed")
        if set(row) != {"check", "status", "certified"}:
            return _result("FAIL", "check result row has missing or unknown fields")
        name, status = row.get("check"), row.get("status")
        if not isinstance(name, str) or name not in expected:
            return _result("FAIL", "unknown or non-registered check")
        if name in statuses:
            return _result("FAIL", "duplicate check result")
        if not isinstance(status, str) or status not in VALID_CHECK_STATUSES:
            return _result("FAIL", "invalid check status")
        certified = row["certified"]
        if type(certified) is not bool:
            return _result("FAIL", "certified flag must be a native boolean")
        if status == "OPEN" and certified:
            return _result("FAIL", "an OPEN check cannot be marked certified")
        # Numerical or otherwise uncertified positives/negatives are unresolved,
        # never decisive gate outcomes.
        statuses[name] = status if status == "OPEN" or certified else "OPEN"

    failed = [name for name, status in statuses.items() if status == "FAIL"]
    if failed:
        return _result("FAIL", "one or more registered checks failed", failed=failed)

    unresolved = [name for name in expected if statuses.get(name, "OPEN") == "OPEN"]
    if unresolved:
        return _result("HOLD", "registered checks remain open or missing", open_checks=unresolved)

    return {
        "status": "PASS",
        "label": policy["pass_label"],
        "z2_gauge_status": policy["z2_gauge_status"],
        "open_scope": list(gate["explicit_open_scope"]),
        "reasons": [],
    }


def _result(status: str, reason: str, **extra) -> dict:
    return {
        "status": status,
        "label": {"HOLD": "HOLD", "FAIL": "STOP"}[status],
        "reasons": [reason],
        **extra,
    }
