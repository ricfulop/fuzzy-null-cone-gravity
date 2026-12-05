"""Grade-driven overall verdict reducer for Wave 25 X-E Track E Triad Audit."""

from __future__ import annotations

from typing import Mapping

REQUIRED_PROBES = (
    "P1_thermal_axiverse",
    "P2_proton_e1b_interface",
    "P3_kk_torque_envelope",
    "P4_lean_formalization",
    "P5_repro_hygiene",
)

ALLOWED_GRADES = frozenset(
    {
        "VERIFIED_PASS",
        "PASS_WITH_MINOR_NOTES",
        "PASS_WITH_CORRECTION",
        "FAIL",
        "OPEN",
    }
)

OVERALL_VERDICTS = (
    "CONFIRMED",
    "CONFIRMED_WITH_MINOR_NOTES",
    "CONFIRMED_WITH_CORRECTIONS",
    "REFUTED",
    "INCOMPLETE",
)


def reduce_verdict(probe_grades: Mapping[str, str]) -> str:
    """Compute overall audit verdict strictly from probe grades (Errata 33 & 51)."""
    if not isinstance(probe_grades, Mapping):
        raise TypeError("probe_grades must be a mapping")
    keys = set(probe_grades.keys())
    expected = set(REQUIRED_PROBES)
    if keys != expected:
        missing = sorted(expected - keys)
        extra = sorted(keys - expected)
        raise ValueError(f"probe_grades key mismatch: missing={missing}, extra={extra}")

    values = []
    for probe in REQUIRED_PROBES:
        grade = probe_grades[probe]
        if type(grade) is not str or grade not in ALLOWED_GRADES:
            raise ValueError(f"invalid grade {grade!r} for probe {probe}")
        values.append(grade)

    if "FAIL" in values:
        return "REFUTED"
    if "OPEN" in values:
        return "INCOMPLETE"
    if "PASS_WITH_CORRECTION" in values:
        return "CONFIRMED_WITH_CORRECTIONS"
    if "PASS_WITH_MINOR_NOTES" in values:
        return "CONFIRMED_WITH_MINOR_NOTES"
    return "CONFIRMED"
