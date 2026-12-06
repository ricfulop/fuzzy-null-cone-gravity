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


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected: {k!r}")
        out[k] = v
    return out


def load_gate(path: Path | None = None) -> dict:
    p = path or (HERE / "design_gate.json")
    return json.loads(
        p.read_text(encoding="utf-8"),
        parse_constant=_reject_nan,
        object_pairs_hook=_no_dup_pairs,
    )


def grade_b5_stage3(
    targeted_p2_attempts: list[dict],
    quiver_evaluations: list[dict],
    h11_plus: int,
) -> str:
    """Grade B5_3 dynamically without hard-coding PASS (addresses #1595).

    Returns:
    - "PASS" iff (a) at least one targeted exchanged-P2 FRST has a certified
      pi-invariant Kähler contraction with full neutral condenser rank (>= h11_+ - 1)
      and O-plane disjointness, AND every within-L_true quiver regime is decisively
      resolved (no OPEN flavor-D7 or unverified odd-M quantization inside L_true),
      OR (b) all within-L_true quiver regimes are strictly obstructed (passes_tadpole=False)
      with no unclosed OPEN/conditional branch.
    - "OPEN" otherwise (e.g., if targeted P2 FRSTs fail to converge, OR if any
      within-L_true quiver regime remains OPEN/conditional).
    """
    if not targeted_p2_attempts:
        return "OPEN"

    has_certified_p2 = any(
        bool(t.get("frst_found"))
        and bool(t.get("is_P2"))
        and bool(t.get("sym_contraction_certified"))
        and t.get("o7_hits_S") is False
        and t.get("o3_on_S") is False
        and t.get("s_hits_sp") is False
        and int(t.get("sym_condenser_rank_h11p", -1)) >= h11_plus - 1
        for t in targeted_p2_attempts
    )
    if not has_certified_p2:
        return "OPEN"

    for q in quiver_evaluations:
        if q.get("passes_tadpole") is True:
            # A within-tadpole candidate with an explicit OPEN or CONDITIONAL completion keeps B5_3 OPEN
            if q.get("hypercharge_status") or q.get("flux_quantization_scope"):
                return "OPEN"
            if q.get("completion_status", "PASS") != "PASS":
                return "OPEN"

    return "PASS"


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
