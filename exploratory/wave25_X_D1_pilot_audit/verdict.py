"""Grade-driven fail-closed verdict reducer for Wave 25 X-D1-Pilot pre-launch audit.

Frozen before independent audit execution (Errata 33 and 51). Every overall verdict
label is reachable via a single-probe grade mutation from an all-pass baseline.
"""

from __future__ import annotations

from typing import Any

REQUIRED_PROBES: tuple[str, ...] = (
    "P1_stats_and_verdict",
    "P2_driver_guards_and_ledger",
    "P3_d4c_sidecar_contract",
    "P4_kernel_refresh_and_24i_anchor",
    "P5_lean4_formalization",
)

VALID_PROBE_GRADES: frozenset[str] = frozenset(
    {
        "VERIFIED_PASS",
        "PASS_WITH_AMENDMENTS",
        "BLOCKER_DEFECT",
        "OPEN",
    }
)

OVERALL_VERDICTS: tuple[str, ...] = (
    "VERIFIED_LAUNCH_READY",
    "CONFIRMED_WITH_AMENDMENTS",
    "HOLD_PRELAUNCH_FIXES_REQUIRED",
    "AUDIT_INCOMPLETE",
)


def _validate_probe_grades(probe_grades: Any) -> dict[str, str]:
    if not isinstance(probe_grades, dict):
        raise TypeError(f"probe_grades must be dict, got {type(probe_grades).__name__}")
    expected = set(REQUIRED_PROBES)
    actual = set(probe_grades.keys())
    if actual != expected:
        missing = sorted(expected - actual)
        extra = sorted(actual - expected)
        raise ValueError(f"probe_grades key mismatch: missing={missing}, extra={extra}")
    cleaned: dict[str, str] = {}
    for key in REQUIRED_PROBES:
        val = probe_grades[key]
        if type(val) is not str:
            raise TypeError(f"probe grade for {key} must be str, got {type(val).__name__}")
        if val not in VALID_PROBE_GRADES:
            raise ValueError(f"invalid probe grade for {key}: {val!r}")
        cleaned[key] = val
    return cleaned


def compute_verdict(probe_grades: dict[str, str]) -> dict[str, Any]:
    """Compute overall audit verdict strictly from pre-registered probe grades."""
    grades = _validate_probe_grades(probe_grades)

    blockers = [p for p in REQUIRED_PROBES if grades[p] == "BLOCKER_DEFECT"]
    opens = [p for p in REQUIRED_PROBES if grades[p] == "OPEN"]
    amended = [p for p in REQUIRED_PROBES if grades[p] == "PASS_WITH_AMENDMENTS"]
    passed = [p for p in REQUIRED_PROBES if grades[p] == "VERIFIED_PASS"]

    if blockers:
        overall = "HOLD_PRELAUNCH_FIXES_REQUIRED"
        reason = f"Blocking pre-launch defect(s) verified in: {', '.join(blockers)}"
    elif opens:
        overall = "AUDIT_INCOMPLETE"
        reason = f"Unfinished audit probe(s): {', '.join(opens)}"
    elif amended:
        overall = "CONFIRMED_WITH_AMENDMENTS"
        reason = f"All probes passed with non-blocking amendment(s) in: {', '.join(amended)}"
    else:
        overall = "VERIFIED_LAUNCH_READY"
        reason = "All 5 pre-launch audit probes passed with zero blocking defects."

    return {
        "overall_verdict": overall,
        "reason": reason,
        "probe_grades": grades,
        "counts": {
            "VERIFIED_PASS": len(passed),
            "PASS_WITH_AMENDMENTS": len(amended),
            "BLOCKER_DEFECT": len(blockers),
            "OPEN": len(opens),
        },
        "blocking_probes": blockers,
        "open_probes": opens,
        "amended_probes": amended,
    }
