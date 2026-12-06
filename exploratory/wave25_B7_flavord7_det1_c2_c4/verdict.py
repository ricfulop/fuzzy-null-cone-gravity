"""Frozen grade-driven verdict reducer for Wave 25 Lane B7-FlavorD7-C2C4.

All four verdict classes are strictly determined from probe grades (P1..P6)
and explicit boolean outcome flags without hardcoded overrides:
  - FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED
  - CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN
  - OBSTRUCTED_SCOPED_DET1_CHIRAL_C2C4
  - INCOMPLETE
"""

from __future__ import annotations

from typing import Any

REQUIRED_PROBES = ("P1", "P2", "P3", "P4", "P5", "P6")
ALLOWED_GRADES = frozenset(
    {"VERIFIED_PASS", "PASS_CONDITIONAL", "OBSTRUCTED_SCOPED", "FAIL", "OPEN"}
)
VERDICT_CLASSES = (
    "FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED",
    "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN",
    "OBSTRUCTED_SCOPED_DET1_CHIRAL_C2C4",
    "INCOMPLETE",
)


def _require_bool(flags: dict[str, Any], key: str) -> bool:
    if key not in flags:
        raise ValueError(f"Missing required boolean flag: {key}")
    val = flags[key]
    if not isinstance(val, bool):
        raise TypeError(f"Flag {key!r} must be strict bool, got {type(val).__name__}")
    return val


def compute_verdict(
    probe_grades: dict[str, str],
    outcome_flags: dict[str, Any],
) -> dict[str, Any]:
    """Compute the frozen 4-class verdict strictly from probe grades and boolean flags."""
    if not isinstance(probe_grades, dict):
        raise TypeError("probe_grades must be a dict")
    if not isinstance(outcome_flags, dict):
        raise TypeError("outcome_flags must be a dict")

    missing = [p for p in REQUIRED_PROBES if p not in probe_grades]
    extra = [p for p in probe_grades if p not in REQUIRED_PROBES]
    if missing or extra:
        raise ValueError(f"Probe key mismatch: missing={missing}, extra={extra}")

    for p, g in probe_grades.items():
        if not isinstance(g, str) or g not in ALLOWED_GRADES:
            raise ValueError(f"Invalid grade for {p}: {g!r}")

    pins_and_quarantine_ok = _require_bool(outcome_flags, "pins_and_quarantine_ok")
    case_i_survivor_found = _require_bool(outcome_flags, "case_i_survivor_found")
    local_flavor_d7_viable = _require_bool(outcome_flags, "local_flavor_d7_viable")
    geometric_d7_escape_open = _require_bool(outcome_flags, "geometric_d7_escape_open")
    rpv_and_tadpole_certified = _require_bool(outcome_flags, "rpv_and_tadpole_certified")

    # Precedence 1: Any integrity failure, OPEN probe, or FAIL probe -> INCOMPLETE
    if (
        (not pins_and_quarantine_ok)
        or any(probe_grades[p] in ("OPEN", "FAIL") for p in REQUIRED_PROBES)
        or (probe_grades["P5"] != "VERIFIED_PASS")
        or (probe_grades["P6"] != "VERIFIED_PASS")
    ):
        verdict = "INCOMPLETE"
        reason = (
            "Incomplete or failed gate integrity, unfinished probe, or uncertified "
            "Lean/packaging verification."
        )
    # Precedence 2: Full unconditioned C2+C4 candidate certified on a B1b det=1 CY3
    elif (
        all(probe_grades[p] == "VERIFIED_PASS" for p in REQUIRED_PROBES)
        and (case_i_survivor_found or local_flavor_d7_viable)
        and rpv_and_tadpole_certified
    ):
        verdict = "FLAVOR_D7_C2C4_CANDIDATE_CERTIFIED"
        reason = (
            "Certified torsion-free det=1 B1b C2+C4 chiral completion with verified "
            "anomaly cancellation, RPV control, Freed-Witten integrality, and tadpole margin."
        )
    # Precedence 3: Either a conditional Case I / flavor-D7 / geometric-D7 escape hatch remains open
    elif (
        case_i_survivor_found
        or local_flavor_d7_viable
        or geometric_d7_escape_open
        or any(probe_grades[p] == "PASS_CONDITIONAL" for p in ("P1", "P2", "P3", "P4"))
    ):
        verdict = "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN"
        reason = (
            "Local pure/flavor-D7 quiver obstructions hold or require additional global "
            "conditions, while an explicit conditional Case I, flavor-D7, or geometric-D7 "
            "completion avenue remains open with documented obligations."
        )
    # Precedence 4: All P1..P4 audited with scoped obstruction (no open Case I / flavor-D7 / geometric escape)
    else:
        verdict = "OBSTRUCTED_SCOPED_DET1_CHIRAL_C2C4"
        reason = (
            "Scoped structural obstruction across all audited B1/B1b Case I involutions, "
            "all perturbative flavor-D7 quiver completions on Case II dP0 / Case II dP1 / "
            "O7-disjoint F0, and global K3-O7 D7-tadpole mobility on all 5 B1b det=1 champions."
        )

    return {
        "verdict": verdict,
        "reason": reason,
        "probe_grades": dict(probe_grades),
        "outcome_flags": {
            "pins_and_quarantine_ok": pins_and_quarantine_ok,
            "case_i_survivor_found": case_i_survivor_found,
            "local_flavor_d7_viable": local_flavor_d7_viable,
            "geometric_d7_escape_open": geometric_d7_escape_open,
            "rpv_and_tadpole_certified": rpv_and_tadpole_certified,
        },
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
    }
