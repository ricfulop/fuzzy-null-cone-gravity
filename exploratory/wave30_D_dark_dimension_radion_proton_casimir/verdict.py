"""Fail-closed classification of the frozen N4 evidence ledger."""

import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def classify(checks, *, fabricated_proxy_spectrum_used):
    if fabricated_proxy_spectrum_used is not False:
        raise ValueError("A fabricated or uncertified proxy spectrum is inadmissible.")
    if set(checks) != set(GATE["required_checks"]):
        raise ValueError("Evidence must cover the frozen check keys exactly.")
    if any(status not in GATE["check_statuses"] for status in checks.values()):
        raise ValueError("Unrecognized evidence status.")
    if "EXCLUDED" in checks.values():
        return {"verdict": GATE["obstruction"], "link4": "EXCLUDED"}
    if all(status == "PASS" for status in checks.values()):
        return {"verdict": GATE["survivor"], "link4": "PASS"}
    return {"verdict": GATE["hold"], "link4": "OPEN"}
