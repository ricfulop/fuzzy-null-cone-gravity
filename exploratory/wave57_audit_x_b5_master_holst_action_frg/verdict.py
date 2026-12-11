"""Frozen decision rule for the independent audit."""
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
INVALID = "INVALID_FAIL_CLOSED"
COUNTS = {
    "tamper_fixtures": DESIGN["minimum_fixtures"],
    "new_theorems": DESIGN["minimum_new_theorems"],
}
FLAGS = {
    "custody", "replays_complete", "m1_complete", "m2_complete",
    "m3_complete", "lean_complete", "pins_complete", "figures_complete",
    "counterfactuals_complete",
}
FINDINGS = {"sign_derivation_valid", "decisive_other_contradiction", "material_amendments"}
TEXT = {"baseline_verdict", "physical_sign_verdict"}
TARGET = {
    "MASTER_HOLST_R3_R4_BRIDGE_VERIFIED", "MASTER_HOLST_PARTIALLY_BRIDGED",
    "MASTER_HOLST_OBSTRUCTED", "INVALID_FAIL_CLOSED",
}


def classify(evidence):
    expected = FLAGS | FINDINGS | TEXT | COUNTS.keys() | {"paid_usd"}
    if type(evidence) is not dict or evidence.keys() != expected:
        return INVALID
    if any(type(evidence[key]) is not bool for key in FLAGS | FINDINGS):
        return INVALID
    if not all(evidence[key] for key in FLAGS):
        return INVALID
    if any(type(evidence[key]) is not int or evidence[key] < v for key, v in COUNTS.items()):
        return INVALID
    if type(evidence["paid_usd"]) is not int or evidence["paid_usd"] != DESIGN["max_paid_usd"]:
        return INVALID
    if any(type(evidence[key]) is not str or evidence[key] not in TARGET for key in TEXT):
        return INVALID
    if evidence["baseline_verdict"] != "MASTER_HOLST_PARTIALLY_BRIDGED":
        return INVALID
    if evidence["physical_sign_verdict"] == INVALID:
        return INVALID
    sign_flips = (
        evidence["sign_derivation_valid"]
        and evidence["physical_sign_verdict"] == "MASTER_HOLST_OBSTRUCTED"
    )
    if sign_flips or evidence["decisive_other_contradiction"]:
        return "REFUTED"
    if evidence["material_amendments"] or not evidence["sign_derivation_valid"]:
        return "AMENDED"
    return "VERIFIED"
