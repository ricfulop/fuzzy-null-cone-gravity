"""Frozen binary verdict for the independent W43-XINV1 audit."""
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
ESSENTIAL = (
    "custody_integrity",
    "mechanism_1a_exact",
    "mechanism_1a_spectrum",
    "mechanism_1b_spectrum",
    "mechanism_1b_unitary",
)


def decide(evidence):
    required = set(GATE["rules"])
    if set(evidence) != required or any(type(v) is not bool for v in evidence.values()):
        raise ValueError("Provide every frozen criterion as a literal boolean.")
    if not all(evidence[k] for k in ESSENTIAL):
        return "REFUTED"
    return "VERIFIED_PASS" if all(evidence.values()) else "AMENDED"
