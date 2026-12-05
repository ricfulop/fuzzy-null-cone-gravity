"""Physical-result boundary for the genus-one preflight.

The D01 reducer is retained for synthetic reachability tests only. This guarded
entry point intentionally returns HOLD until a later amendment supplies and
pins independent verifiers for all seven registered geometric checks.
"""
from __future__ import annotations

from collections.abc import Mapping
import re

import verdict as base


FROZEN_GATE_SHA256 = base.FROZEN_GATE_SHA256
PHYSICAL_HANDOFF_KEYS = frozenset({
    "schema_version",
    "gate_id",
    "gate_sha256",
    "control_classification",
    "tracked_run",
    "launch_json",
    "z2_gauge_status",
    "explicit_open_scope",
    "evidence_sha256",
})

# Empty by design at Task-0. A later additive amendment must bind each digest to
# a verifier that reconstructs its check from the pinned exact witness payload.
EVIDENCE_VERIFIERS = {}
_SHA256_RE = re.compile(r"[0-9a-f]{64}\Z")


def evaluate_physical(gate_raw: bytes, handoff_raw: bytes) -> dict:
    """Fail closed on scope/provenance issues; do not accept caller verdicts."""
    try:
        gate, gate_digest = base.load_gate_bytes(gate_raw)
        handoff = base.load_handoff_bytes(handoff_raw)
    except (TypeError, UnicodeDecodeError, ValueError):
        return _result("FAIL", "gate or handoff is not strict valid JSON")

    if gate_digest != FROZEN_GATE_SHA256 or gate.get("gate_id") != base.FROZEN_GATE_ID:
        return _result("FAIL", "frozen gate identity or digest mismatch")
    if not isinstance(handoff, Mapping):
        return _result("FAIL", "handoff root must be an object")

    extra = set(handoff) - PHYSICAL_HANDOFF_KEYS
    if extra:
        return _result("FAIL", "unregistered handoff fields", fields=sorted(extra))

    required = PHYSICAL_HANDOFF_KEYS
    missing = required - set(handoff)
    if missing:
        return _result("HOLD", "physical evidence envelope is incomplete", missing=sorted(missing))

    if (handoff["schema_version"] != gate.get("schema_version")
            or handoff["gate_id"] != base.FROZEN_GATE_ID
            or handoff["gate_sha256"] != FROZEN_GATE_SHA256):
        return _result("FAIL", "handoff is not bound to the frozen gate")

    if handoff["control_classification"] != "PHYSICAL_GEOMETRY":
        return _result("HOLD", "synthetic or unclassified input cannot establish physical geometry")

    for key in ("tracked_run", "launch_json"):
        value = handoff[key]
        if type(value) is not bool:
            return _result("FAIL", f"{key} must be a native boolean")
        if value:
            return _result("FAIL", f"{key}=true is outside the frozen execution scope")

    policy = gate.get("decision_policy", {})
    if handoff["z2_gauge_status"] != policy.get("z2_gauge_status"):
        return _result("FAIL", "handoff overstates or changes the frozen Z2 gauge scope")
    if handoff["explicit_open_scope"] != gate.get("explicit_open_scope"):
        return _result("FAIL", "handoff changed the frozen open scope")

    expected = gate.get("pre_registered_checks", [])
    digests = handoff["evidence_sha256"]
    if not isinstance(digests, Mapping):
        return _result("FAIL", "evidence_sha256 must be an object")
    unknown = set(digests) - set(expected)
    if unknown:
        return _result("FAIL", "evidence digest for an unregistered check", checks=sorted(unknown))
    missing_digests = set(expected) - set(digests)
    if missing_digests:
        return _result("HOLD", "evidence digests are missing", checks=sorted(missing_digests))
    if any(not isinstance(value, str) or _SHA256_RE.fullmatch(value) is None
           for value in digests.values()):
        return _result("FAIL", "evidence digest is not lowercase SHA-256")

    if set(EVIDENCE_VERIFIERS) != set(expected):
        return _result("HOLD", "independent exact-witness verifiers are not pinned yet")

    # This remains unreachable in Task-0. An additive amendment must implement
    # the verifier protocol above before any physical status can be returned.
    return _result("HOLD", "physical check derivation is not implemented")


def _result(status: str, reason: str, **extra) -> dict:
    return {
        "status": status,
        "label": {"HOLD": "HOLD", "FAIL": "STOP"}[status],
        "reasons": [reason],
        **extra,
    }
