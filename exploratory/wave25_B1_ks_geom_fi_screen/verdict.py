"""Grade-driven verdict engine for Wave 25 Lane B1 (frozen before sweep).

All verdicts are computed strictly from per-gate grades. No hard-coded literals
bypass gate inputs; every verdict class (B1-PASS, B1-HOLD, B1-STOP) is reachable
and verified by single-grade mutation tests.
"""

from __future__ import annotations

VALID_GRADES = frozenset({"PASS", "FAIL", "OPEN", "SEARCH_EXHAUSTED"})
REQUIRED_GATES = (
    "G0_lean_mukai_fi",
    "G1_controls",
    "G2_stage1_stage2_geom",
    "G3_orientifold_fi",
    "G4_b2_handoff",
)


def compute_verdict(grades: dict[str, str]) -> dict[str, object]:
    """Compute the Lane B1 verdict strictly from per-gate grades."""
    missing = [g for g in REQUIRED_GATES if g not in grades]
    if missing:
        raise ValueError(f"missing required gate grades: {missing}")
    extra = [g for g in grades if g not in REQUIRED_GATES]
    if extra:
        raise ValueError(f"unexpected gate keys: {extra}")
    for gate, val in grades.items():
        if val not in VALID_GRADES:
            raise ValueError(f"invalid grade {val!r} for gate {gate}")

    g0 = grades["G0_lean_mukai_fi"]
    g1 = grades["G1_controls"]
    g2 = grades["G2_stage1_stage2_geom"]
    g3 = grades["G3_orientifold_fi"]
    g4 = grades["G4_b2_handoff"]

    # Hard structural or calibration failures trigger B1-STOP
    if g0 == "FAIL" or g1 == "FAIL" or g2 == "FAIL":
        verdict = "B1-STOP"
        reason = "Failed formal theorem, audited X24G control, or exact geometric engine integrity gate."
        link3_c1_status = "OPEN"
        b2_ready = False
    elif g0 == "PASS" and g1 == "PASS" and g2 == "PASS" and g3 == "PASS" and g4 == "PASS":
        verdict = "B1-PASS"
        reason = (
            "All five frozen gates passed: Lean Mukai-FI theorem, audited X24G controls, "
            "certified P2/dP1 point-contraction with zero rigid-condenser deficit, "
            "smooth orientifold FI pass, and exact mirror-dual B2 handoff."
        )
        link3_c1_status = "PREREQUISITE_CERTIFIED"
        b2_ready = True
    else:
        verdict = "B1-HOLD"
        reason = (
            "Formal theorem and controls passed without engine failure, but at least one "
            "catalog discovery, orientifold FI, or B2 mirror-handoff gate remains OPEN, "
            "FAIL (post-control), or SEARCH_EXHAUSTED within the bounded slice."
        )
        link3_c1_status = "OPEN"
        b2_ready = False

    return {
        "verdict": verdict,
        "reason": reason,
        "gates": dict(grades),
        "link3_c1_prerequisite_status": link3_c1_status,
        "b2_handoff_ready": b2_ready,
    }
