"""Frozen, fail-closed routing of construction-bound audit grades."""

import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
REQUIREMENTS = GATE["requirements"]


def _has_text(value):
    return isinstance(value, str) and bool(value.strip())


def _valid_rows(rows):
    if not isinstance(rows, list):
        return False
    ids = set()
    for row in rows:
        if not isinstance(row, dict) or set(row) != {"id", "lane", "scope", "checks"}:
            return False
        if not _has_text(row["id"]) or row["id"] in ids or not _has_text(row["scope"]):
            return False
        lane = row["lane"]
        checks = row["checks"]
        if not isinstance(lane, str) or lane not in REQUIREMENTS:
            return False
        if not isinstance(checks, dict) or set(checks) != set(REQUIREMENTS[lane]):
            return False
        for item in checks.values():
            if not isinstance(item, dict) or set(item) != {"grade", "evidence"}:
                return False
            if item["grade"] not in GATE["grades"] or not _has_text(item["evidence"]):
                return False
        ids.add(row["id"])
    return True


def evaluate(payload):
    if not isinstance(payload, dict) or set(payload) != {"rows", "fabricated_proxy_spectrum_used"}:
        return "GATE_ERROR"
    rows = payload["rows"]
    if payload["fabricated_proxy_spectrum_used"] is not False or not _valid_rows(rows):
        return "GATE_ERROR"

    graded = [(row["lane"], {item["grade"] for item in row["checks"].values()}) for row in rows]
    if any(grades == {"PASS"} for _, grades in graded):
        return "LINK3_FULL_PASS"
    if {lane for lane, _ in graded} == set(REQUIREMENTS) and all(
        "FAIL" in grades for _, grades in graded
    ):
        return "SCOPED_OBSTRUCTION"
    if any("PASS" in grades and "FAIL" not in grades for _, grades in graded):
        return "PARTIAL_HOLD"
    return "INSUFFICIENT_EVIDENCE"
