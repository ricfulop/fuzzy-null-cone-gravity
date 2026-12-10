"""Frozen decision rule for the independent Wave 53 audit."""
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_bytes())
HARD_GATES = ("custody", "freeze", "target_identity", "local_only", "evidence_integrity")
PROBES = ("regression", "level6", "live_pins", "lean_and_counterfactuals", "figures")


def decide(*, integrity, probes, findings):
    if any(integrity.get(key) is not True for key in HARD_GATES):
        return "INVALID"
    if any(
        finding.get("invariant") in GATE["invariants"]
        and finding.get("reproduced") is True
        and finding.get("control_passed") is True
        and finding.get("boundary")
        for finding in findings
    ):
        return "REFUTED"
    if any(probes.get(key) is not True for key in PROBES) or findings:
        return "AMENDED"
    return "CONFIRMED"
