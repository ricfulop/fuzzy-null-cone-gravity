"""Frozen decision rule for concrete same-model evidence."""

import json
from pathlib import Path


DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
GATES = tuple(DESIGN["gates"])
STATUSES = frozenset(DESIGN["statuses"])
SURVIVOR = "SURVIVOR_STRONG_FTHEORY_DIRECT_SM"
SCOPED = "SCOPED_OBSTRUCTION_STRONG_FTHEORY"
HOLD = "HOLD_EXACT_OPEN_GAP"


def classify(rows, scope):
    """Return the track verdict and per-row Link 4 statuses."""
    if not isinstance(scope, list) or not scope or len(set(scope)) != len(scope):
        raise ValueError("A declared nonempty scope with unique row IDs is required")
    links = {}
    for row in rows:
        row_id = row["id"]
        if not isinstance(row_id, str) or not row_id.strip() or row_id in links:
            raise ValueError("Row IDs must be nonempty and unique")
        if row["fabricated_proxy_spectrum_used"] is not False:
            raise ValueError("Fabricated proxy spectrum violates the gate")
        if type(row["concrete_model"]) is not bool:
            raise ValueError("The concrete-model declaration must be boolean")
        checks = row["gates"]
        if set(checks) != set(GATES):
            raise ValueError("The complete gate set is required")
        statuses = []
        for check in checks.values():
            status = check["status"]
            evidence = check["evidence"]
            if status not in STATUSES:
                raise ValueError("Unknown gate status")
            if not isinstance(evidence, str) or not evidence.strip():
                raise ValueError("Evidence or an explicit gap is required")
            statuses.append(status)
        if row["concrete_model"] and all(status == "PASS" for status in statuses):
            links[row_id] = "PASS"
        elif "EXCLUDED" in statuses:
            links[row_id] = "EXCLUDED"
        else:
            links[row_id] = "OPEN"
    if not set(scope) <= links.keys():
        raise ValueError("Every declared scope row must be represented")
    if "PASS" in links.values():
        return SURVIVOR, links
    if all(links[row_id] == "EXCLUDED" for row_id in scope):
        return SCOPED, links
    return HOLD, links
