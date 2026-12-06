"""Fail-closed verdict for a concrete microscopic closure audit."""

from pathlib import Path
import json

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
SURVIVOR = "SURVIVOR_COMPACT_B3_EQ_2_G2"
OBSTRUCTION = "SCOPED_OBSTRUCTION_B3_EQ_2_G2"
HOLD = "HOLD_EXACT_OPEN_GAP"


def classify(evidence):
    """Read adjudicated evidence flags, never infer them from numerical proxies."""
    if evidence.get("fabricated_proxy_spectrum_used") is not False:
        return {"verdict": HOLD, "link4": "OPEN", "reason": "proxy_attestation_failed"}
    flags = [evidence.get(key) for key in DESIGN["closures"]]
    if any(type(flag) is not bool for flag in flags):
        return {"verdict": HOLD, "link4": "OPEN", "reason": "invalid_closure_flags"}
    excluded = evidence.get("obstruction_proved") is True and (
        evidence.get("obstruction_scope") == DESIGN["obstruction_scope_required"]
    )
    if excluded and all(flags):
        return {"verdict": HOLD, "link4": "OPEN", "reason": "conflicting_evidence"}
    if excluded:
        return {"verdict": OBSTRUCTION, "link4": "EXCLUDED", "reason": "target_obstructed"}
    if all(flags):
        return {"verdict": SURVIVOR, "link4": "CLOSED", "reason": "target_verified"}
    return {"verdict": HOLD, "link4": "OPEN", "reason": "required_evidence_missing"}
