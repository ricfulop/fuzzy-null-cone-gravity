"""Frozen grade-driven 5-class verdict reducer for Wave 25 Lane B8d-KS106-Kahler-ExtCone.

All five verdict classes are strictly determined from probe grades (M1..M6)
and explicit strict-bool outcome flags without hardcoded overrides:
  - EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED
  - EXTCONE_ALIGNED_UNSTRETCHED_ONLY
  - SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN
  - OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT
  - INCOMPLETE
"""

from __future__ import annotations

from typing import Any

REQUIRED_PROBES = ("M1", "M2", "M3", "M4", "M5", "M6")
ALLOWED_GRADES = frozenset(
    {"VERIFIED_PASS", "PASS_CONDITIONAL", "OBSTRUCTED_SCOPED", "FAIL", "OPEN"}
)
VERDICT_CLASSES = (
    "EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED",
    "EXTCONE_ALIGNED_UNSTRETCHED_ONLY",
    "SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN",
    "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT",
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
    """Compute the frozen 5-class verdict strictly from probe grades and strict boolean flags."""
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
    aligned_interior_chamber_found = _require_bool(outcome_flags, "aligned_interior_chamber_found")
    stretched_curve_control_met = _require_bool(outcome_flags, "stretched_curve_control_met")
    extcone_exhaustively_obstructed = _require_bool(outcome_flags, "extcone_exhaustively_obstructed")

    if stretched_curve_control_met and not aligned_interior_chamber_found:
        raise ValueError("stretched_curve_control_met cannot be True without aligned_interior_chamber_found")
    if extcone_exhaustively_obstructed and aligned_interior_chamber_found:
        raise ValueError("extcone_exhaustively_obstructed and aligned_interior_chamber_found are mutually exclusive")

    # Precedence 1: Any integrity failure, OPEN/FAIL probe, or uncertified M1/M5/M6 -> INCOMPLETE
    if (
        (not pins_and_quarantine_ok)
        or any(probe_grades[p] in ("OPEN", "FAIL") for p in REQUIRED_PROBES)
        or (probe_grades["M1"] != "VERIFIED_PASS")
        or (probe_grades["M5"] != "VERIFIED_PASS")
        or (probe_grades["M6"] != "VERIFIED_PASS")
    ):
        verdict = "INCOMPLETE"
        reason = (
            "Incomplete or failed pin/quarantine integrity, unfinished probe, or uncertified "
            "geometry/Lean/packaging verification."
        )
    # Precedence 2: Interior aligned chamber in K_ext with stretched v_C >= 1 control at pinned B1c |W_0|
    elif aligned_interior_chamber_found and stretched_curve_control_met and all(
        probe_grades[p] == "VERIFIED_PASS" for p in REQUIRED_PROBES
    ):
        verdict = "EXTCONE_STRETCHED_ALIGNED_CHAMBER_CERTIFIED"
        reason = (
            "Certified Case I chamber in the extended Kahler cone of KS_106_4_17 realizing the KKLT "
            "target ray strictly inside the Kahler cone with stretched v_C >= 1 control at pinned B1c |W_0|."
        )
    # Precedence 3: Interior aligned chamber found in K_ext, but sub-stringy curves (v_C < 1) at pinned |W_0|
    elif aligned_interior_chamber_found and not stretched_curve_control_met:
        verdict = "EXTCONE_ALIGNED_UNSTRETCHED_ONLY"
        reason = (
            "An aligned interior chamber exists in K_ext, but at the pinned B1c |W_0| values "
            "one or more Mori curve volumes violate stretched control (v_C < 1)."
        )
    # Precedence 4: Exhaustive exact-Fraction / concave KKT equal-Pfaffian obstruction across audited cohort
    elif (
        extcone_exhaustively_obstructed
        and probe_grades["M2"] == "OBSTRUCTED_SCOPED"
        and probe_grades["M3"] == "OBSTRUCTED_SCOPED"
    ):
        verdict = "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT"
        reason = (
            "Rigorous triangulation-independent linear-equivalence (R*>1) and exact concave KKT / "
            "Farkas obstruction certified for equal-Pfaffian KKLT alignment across all audited chambers; "
            "non-uniform Pfaffian hierarchy bounds and 105-modulus chamber exports remain valid inputs for B8b."
        )
    # Precedence 5: Single-FRST cones obstructed while K_ext walk or non-uniform Pfaffian paths remain open
    else:
        verdict = "SINGLE_FRST_OBSTRUCTED_EXTCONE_PARTIAL_OR_OPEN"
        reason = (
            "Canonical single-FRST Kahler cones fail equal-Pfaffian KKLT alignment via exact certificates, "
            "while the bounded K_ext flop search or non-uniform Pfaffian hierarchy / alternate chambers remain open."
        )

    return {
        "verdict": verdict,
        "reason": reason,
        "probe_grades": dict(probe_grades),
        "outcome_flags": {
            "pins_and_quarantine_ok": pins_and_quarantine_ok,
            "aligned_interior_chamber_found": aligned_interior_chamber_found,
            "stretched_curve_control_met": stretched_curve_control_met,
            "extcone_exhaustively_obstructed": extcone_exhaustively_obstructed,
        },
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
    }
