"""Grade-driven verdict reducer for Wave 25 Lane B5 (Erratum 51 compliant)."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
VALID_GATE_GRADES = ("PASS", "FAIL", "OPEN")
VALID_OVERALL = (
    "EXCHANGE_PFV_CHIRAL_HIT",
    "H3_MINUS_SURVIVOR_ONLY",
    "OBSTRUCTED_BOTH_MECHANISMS",
    "INCOMPLETE",
)


def _reject_nan(val: str):
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {val}")


def load_gate(path: Path | None = None) -> dict:
    p = path or (HERE / "design_gate.json")
    return json.loads(p.read_text(encoding="utf-8"), parse_constant=_reject_nan)


def compute_verdict(
    stage_grades: dict[str, str],
    mechanism_flags: dict[str, bool],
    expected_stages: list[str] | tuple[str, ...],
) -> dict:
    missing = [k for k in expected_stages if k not in stage_grades]
    extra = [k for k in stage_grades if k not in expected_stages]
    if extra:
        raise ValueError(f"Unexpected stage grades: {extra}")
    bad = {k: v for k, v in stage_grades.items() if v not in VALID_GATE_GRADES}
    if bad:
        raise ValueError(f"Invalid stage grades: {bad}")

    for req_flag in ("exchange_hit_found", "h3_minus_lcs_hit_found"):
        if req_flag not in mechanism_flags or not isinstance(mechanism_flags[req_flag], bool):
            raise ValueError(f"Missing/non-bool mechanism flag: {req_flag}")

    counts = {g: 0 for g in VALID_GATE_GRADES}
    for k in expected_stages:
        counts[stage_grades.get(k, "OPEN")] += 1

    if missing or counts["OPEN"] > 0 or stage_grades.get("B5_4_lean") == "FAIL":
        overall = "INCOMPLETE"
    elif mechanism_flags["exchange_hit_found"] and all(
        stage_grades[k] == "PASS" for k in expected_stages
    ):
        overall = "EXCHANGE_PFV_CHIRAL_HIT"
    elif mechanism_flags["h3_minus_lcs_hit_found"] and stage_grades["B5_4_lean"] == "PASS":
        overall = "H3_MINUS_SURVIVOR_ONLY"
    else:
        overall = "OBSTRUCTED_BOTH_MECHANISMS"

    assert overall in VALID_OVERALL
    return {
        "overall_verdict": overall,
        "stage_grades": {k: stage_grades.get(k, "OPEN") for k in expected_stages},
        "mechanism_flags": dict(mechanism_flags),
        "counts": counts,
    }
