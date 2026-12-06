"""Frozen decision rule for evidence on individual compactifications."""

import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def grade(rows):
    """Grade a finite audit. An obstruction applies only to the supplied rows."""
    ids = set()
    outcomes = {}
    for row in rows:
        name = row["id"]
        if not isinstance(name, str) or not name.strip() or name in ids:
            raise ValueError("Candidate identifiers must be present and unique")
        ids.add(name)
        if not isinstance(row["scope"], str) or not row["scope"].strip():
            raise ValueError(f"{name}: missing scope")
        gates = row["gates"]
        if set(gates) != set(DESIGN["required"][row["lane"]]):
            raise ValueError(f"{name}: incomplete or unknown gate set")
        states = set()
        for gate in gates.values():
            state = gate["state"]
            evidence = gate["evidence"]
            if state not in DESIGN["states"] or not isinstance(evidence, str) or not evidence.strip():
                raise ValueError(f"{name}: invalid evidence")
            states.add(state)
        if states == {"PASS"}:
            outcomes[name] = "PASS"
        elif "FAIL" in states:
            outcomes[name] = "FAIL"
        else:
            outcomes[name] = "OPEN"

    passed = [name for name, state in outcomes.items() if state == "PASS"]
    if passed:
        verdict = "UNIFIED_PASS"
    elif outcomes and set(outcomes.values()) == {"FAIL"}:
        verdict = "SCOPED_OBSTRUCTION"
    else:
        verdict = "HOLD"
    return {
        "verdict": verdict,
        "candidate_outcomes": outcomes,
        "link4_day0": "ELIGIBLE" if passed else "WITHHELD",
        "eligible_candidate_ids": passed,
        "fabricated_proxy_spectrum_used": DESIGN["fabricated_proxy_spectrum_used"],
    }
