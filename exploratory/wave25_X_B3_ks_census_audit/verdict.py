"""Grade-driven overall verdict reducer for Wave 25 X-B3 cross-lab audit.

Never hardcodes an overall conclusion string; reduces measured probe grades
strictly according to the frozen design_gate.json mapping.
"""

from __future__ import annotations

VALID_PROBE_GRADES = ("VERIFIED_PASS", "AMENDED", "FAIL", "OPEN")
VALID_OVERALL_VERDICTS = (
    "CONFIRMED",
    "CONFIRMED-WITH-AMENDMENTS",
    "REFUTED",
    "INCOMPLETE",
)
REQUIRED_PROBES = (
    "P1_provenance_freeze_and_replay",
    "P2_independent_census_and_mirror_symmetry",
    "P3_independent_b2_replay_and_lefschetz_reconciliation",
    "P4_f0_open_limit_and_lean_formalization",
    "P5_figures_tamper_and_mirror",
)


def compute_verdict(probe_grades: dict[str, str]) -> dict[str, object]:
    if set(probe_grades.keys()) != set(REQUIRED_PROBES):
        missing = sorted(set(REQUIRED_PROBES) - set(probe_grades.keys()))
        extra = sorted(set(probe_grades.keys()) - set(REQUIRED_PROBES))
        raise ValueError(f"probe_grades keys mismatch: missing={missing}, extra={extra}")

    for probe, grade in probe_grades.items():
        if not isinstance(grade, str) or grade not in VALID_PROBE_GRADES:
            raise ValueError(f"invalid grade {grade!r} for probe {probe}")

    counts = {g: sum(1 for v in probe_grades.values() if v == g) for g in VALID_PROBE_GRADES}

    if counts["FAIL"] > 0:
        overall = "REFUTED"
    elif counts["OPEN"] > 0:
        overall = "INCOMPLETE"
    elif counts["AMENDED"] > 0:
        overall = "CONFIRMED-WITH-AMENDMENTS"
    else:
        overall = "CONFIRMED"

    return {
        "overall_verdict": overall,
        "probe_grades": dict(probe_grades),
        "grade_counts": counts,
    }
