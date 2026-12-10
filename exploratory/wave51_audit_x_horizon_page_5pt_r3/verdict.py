"""Frozen reducer for completeness and interpretation of the independent audit."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
VERIFIED, AMENDED, REFUTED, INVALID = DESIGN["labels"]
SOURCE = DESIGN["source_label"]
SOURCE_LABELS = frozenset((SOURCE, "PARTIAL_HORIZON_5PT_R3", "OBSTRUCTED_HORIZON_5PT_R3"))


def evaluate(evidence):
    """Classify only complete audits with an unchanged-reducer baseline replay."""
    try:
        checks = evidence["coverage"]
        if set(checks) != set(DESIGN["coverage"]) or any(v is not True for v in checks.values()):
            return INVALID
        repairs = evidence["repairs"]
        if set(repairs) != set(DESIGN["counterfactuals"]) or repairs["F0"] != SOURCE:
            return INVALID
        if any(label not in SOURCE_LABELS for label in repairs.values()):
            return INVALID
        findings = evidence["registered_failures"]
        if type(findings) is not list or any(f not in ("F1", "F2", "F3", "F123") for f in findings):
            return INVALID
        if any(repairs[f] == SOURCE for f in findings):
            return INVALID
        if type(evidence["amendments"]) is not list:
            return INVALID
        if any(type(item) is not str or not item.strip() for item in evidence["amendments"]):
            return INVALID
        if findings:
            return REFUTED
        if evidence["amendments"] or any(label != SOURCE for label in repairs.values()):
            return AMENDED
        return VERIFIED
    except (KeyError, TypeError, AttributeError):
        return INVALID
