"""Grade-driven verdict reducer for Wave 25 X-C1 cross-lab audit (Errata 33, 51)."""

from __future__ import annotations

from typing import Mapping

REQUIRED_GATES = (
    "A1_p1_algebra",
    "A2a_node_fibre_smoothness",
    "A2b_koszul_realizability",
    "A2c_yukawa_incidence_filter",
    "A3_p3_dp_enumeration",
    "A4_lean_formalization",
    "A6_hygiene",
)

AUDIT_INTEGRITY_GATES = (
    "A1_p1_algebra",
    "A3_p3_dp_enumeration",
    "A4_lean_formalization",
    "A6_hygiene",
)

PHYSICS_KILL_GATES = (
    "A2a_node_fibre_smoothness",
    "A2b_koszul_realizability",
    "A2c_yukawa_incidence_filter",
)

VALID_GRADES = frozenset({
    "VERIFIED_PASS",
    "PASS_WITH_CORRECTION",
    "FAIL",
    "OPEN",
})

VALID_VERDICTS = frozenset({
    "CONFIRMED",
    "CONFIRMED_WITH_CORRECTIONS",
    "OBSTRUCTED_SCOPED",
    "AUDIT_FAIL",
    "INCOMPLETE_OPEN",
})


def compute_verdict(grades: Mapping[str, str]) -> dict[str, object]:
    """Compute top-level audit verdict strictly from per-gate grades.

    No literal overrides are permitted; every verdict class is reachable via
    per-gate grade assignments and verified in test_gate.py.
    """
    missing = [g for g in REQUIRED_GATES if g not in grades]
    extra = [g for g in grades if g not in REQUIRED_GATES]
    if missing or extra:
        raise ValueError(f"Gate key mismatch: missing={missing}, extra={extra}")

    bad_vals = {k: v for k, v in grades.items() if v not in VALID_GRADES}
    if bad_vals:
        raise ValueError(f"Invalid gate grade(s): {bad_vals}")

    if grades["A6_hygiene"] == "PASS_WITH_CORRECTION":
        raise ValueError("A6_hygiene must be VERIFIED_PASS, FAIL, or OPEN")

    integrity_fails = [g for g in AUDIT_INTEGRITY_GATES if grades[g] == "FAIL"]
    physics_fails = [g for g in PHYSICS_KILL_GATES if grades[g] == "FAIL"]
    open_gates = [g for g in REQUIRED_GATES if grades[g] == "OPEN"]
    corrections = [g for g in REQUIRED_GATES if grades[g] == "PASS_WITH_CORRECTION"]

    if integrity_fails:
        verdict = "AUDIT_FAIL"
        reason = f"Integrity/reproduction failure in: {', '.join(integrity_fails)}"
    elif physics_fails:
        verdict = "OBSTRUCTED_SCOPED"
        reason = f"Scoped geometric/physical obstruction in: {', '.join(physics_fails)}"
    elif open_gates:
        verdict = "INCOMPLETE_OPEN"
        reason = f"Unresolved gate(s): {', '.join(open_gates)}"
    elif corrections:
        verdict = "CONFIRMED_WITH_CORRECTIONS"
        reason = f"Local P1-P3 survives with documented correction(s) in: {', '.join(corrections)}"
    else:
        verdict = "CONFIRMED"
        reason = "All 7 pre-registered P1-P3 and Lean/hygiene gates verified cleanly"

    tally = {
        "VERIFIED_PASS": sum(1 for g in REQUIRED_GATES if grades[g] == "VERIFIED_PASS"),
        "PASS_WITH_CORRECTION": len(corrections),
        "FAIL": len(integrity_fails) + len(physics_fails),
        "OPEN": len(open_gates),
    }

    return {
        "verdict": verdict,
        "reason": reason,
        "grades": {g: grades[g] for g in REQUIRED_GATES},
        "tally": tally,
        "correction_gates": corrections,
        "failed_gates": integrity_fails + physics_fails,
        "open_gates": open_gates,
    }
