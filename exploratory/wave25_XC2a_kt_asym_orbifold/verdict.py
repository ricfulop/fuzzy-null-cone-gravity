"""Grade-driven overall verdict reducer for Wave 25 X-C2a KT Asymmetric Orbifold Audit."""

from __future__ import annotations

from typing import Mapping

REQUIRED_PROBES = (
    "K1_c2a_g0_audit",
    "K2_full_spectrum_gs_anomalies",
    "K3_c2_dflat_matter_parity",
    "K4_c1_dilaton_stabilization",
    "K5_lean_formalization",
    "K6_repro_hygiene",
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
    "C1_C2_PATH_OPEN_UNOBSTRUCTED",
    "CONDITIONAL_C1_C2_OPEN",
    "SCOPED_OBSTRUCTION",
    "FAIL_AUDIT",
    "INCOMPLETE",
)


def reduce_verdict(probe_grades: Mapping[str, str]) -> str:
    """Compute overall C2a verdict strictly from probe grades (Errata 33 & 51)."""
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
        vals["K3_c2_dflat_matter_parity"] == "OBSTRUCTED_SCOPED"
        and vals["K4_c1_dilaton_stabilization"] == "OBSTRUCTED_SCOPED"
    ):
        return "SCOPED_OBSTRUCTION"
    if "PASS_CONDITIONAL" in vals.values() or "OBSTRUCTED_SCOPED" in vals.values():
        return "CONDITIONAL_C1_C2_OPEN"
    return "C1_C2_PATH_OPEN_UNOBSTRUCTED"
