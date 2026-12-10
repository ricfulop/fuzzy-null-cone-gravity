"""Apply the frozen Wave 51 decision rule to an auditable evidence record."""
import json
import sys
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
INVALID = "INVALID_AUDIT_FAIL_CLOSED"


def reduce(record):
    if not isinstance(record, dict) or set(record) != {"checks", "claims"}:
        return INVALID
    checks, claims = record["checks"], record["claims"]
    if not isinstance(checks, dict) or set(checks) != set(GATE["mandatory_checks"]):
        return INVALID
    if not isinstance(claims, dict) or set(claims) != set(GATE["physics_claims"]):
        return INVALID
    for check in checks.values():
        if not isinstance(check, dict) or set(check) != {"passed", "evidence"}:
            return INVALID
        if check["passed"] is not True or not valid_evidence(check["evidence"]):
            return INVALID
    for claim in claims.values():
        if not isinstance(claim, dict) or set(claim) != {"assessment", "evidence"}:
            return INVALID
        if claim["assessment"] not in GATE["claim_assessments"] or not valid_evidence(claim["evidence"]):
            return INVALID
    assessments = {claim["assessment"] for claim in claims.values()}
    if "contradicted" in assessments:
        return "REFUTED"
    if assessments == {"supported"}:
        return "VERIFIED"
    return "AMENDED"


def valid_evidence(value):
    return isinstance(value, str) and bool(value.strip())


if __name__ == "__main__":
    try:
        data = json.load(sys.stdin)
    except (ValueError, OSError):
        data = None
    print(reduce(data))
