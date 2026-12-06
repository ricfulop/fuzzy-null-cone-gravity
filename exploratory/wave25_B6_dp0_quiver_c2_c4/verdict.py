"""Grade-driven overall verdict reducer for Wave 25 B6 dP0/dP1/F0 Quiver C2+C4 Gate."""

from __future__ import annotations

from typing import Mapping

REQUIRED_PROBES = (
    "Q1_b1_b2_local_involution_classification",
    "Q2_dp0_caseII_and_caseI_quiver_c2_c4",
    "Q3_dp1_f0_and_h11minus_escape_hatches",
    "Q4_freed_witten_and_br2_torsion_check",
    "Q5_lean_formalization",
    "Q6_repro_hygiene",
)

ALLOWED_GRADES = frozenset(
    {
        "VERIFIED_PASS",
        "PASS_CONDITIONAL",
        "OBSTRUCTED_SCOPED",
        "FAIL",
        "OPEN",
    }
)

OVERALL_VERDICTS = (
    "C2_C4_PATH_OPEN_UNOBSTRUCTED",
    "CONDITIONAL_ESCAPE_HATCH_OPEN",
    "SCOPED_DP0_QUIVER_OBSTRUCTION",
    "FAIL_AUDIT",
    "INCOMPLETE",
)


def reduce_verdict(probe_grades: Mapping[str, str]) -> str:
    """Compute overall B6 verdict strictly from probe grades (Errata 33 & 51)."""
    if not isinstance(probe_grades, Mapping):
        raise TypeError("probe_grades must be a mapping")
    if set(probe_grades.keys()) != set(REQUIRED_PROBES):
        missing = sorted(set(REQUIRED_PROBES) - set(probe_grades.keys()))
        extra = sorted(set(probe_grades.keys()) - set(REQUIRED_PROBES))
        raise ValueError(f"probe_grades key mismatch: missing={missing}, extra={extra}")

    vals = {}
    for p in REQUIRED_PROBES:
        g = probe_grades[p]
        if type(g) is not str or g not in ALLOWED_GRADES:
            raise ValueError(f"invalid grade {g!r} for probe {p}")
        vals[p] = g

    if "FAIL" in vals.values():
        return "FAIL_AUDIT"
    if "OPEN" in vals.values():
        return "INCOMPLETE"
    if (
        vals["Q2_dp0_caseII_and_caseI_quiver_c2_c4"] == "OBSTRUCTED_SCOPED"
        and vals["Q3_dp1_f0_and_h11minus_escape_hatches"] == "OBSTRUCTED_SCOPED"
    ):
        return "SCOPED_DP0_QUIVER_OBSTRUCTION"
    if "PASS_CONDITIONAL" in vals.values() or "OBSTRUCTED_SCOPED" in vals.values():
        return "CONDITIONAL_ESCAPE_HATCH_OPEN"
    return "C2_C4_PATH_OPEN_UNOBSTRUCTED"
