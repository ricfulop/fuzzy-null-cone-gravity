"""Grade-driven verdict reducer for Wave 25 X-D SU(5) readiness audit.

Frozen at Task 0 before any recomputation or Spark throughput measurement.
"""
from __future__ import annotations

CORE_PROBES = (
    "P1_provenance_and_hygiene",
    "P2_independent_ladder_recompute",
    "P3_stress_and_variance_physics",
    "P4_lean_formalization",
)
ALL_PROBES = CORE_PROBES + ("P5_spark_su5_throughput",)
VALID_PROBE_GRADES = ("VERIFIED_PASS", "AMENDED", "FAIL", "OPEN")
VALID_OVERALL_VERDICTS = (
    "CONFIRMED",
    "CONFIRMED-WITH-AMENDMENTS",
    "REFUTED",
    "INCOMPLETE",
)


def compute_verdict(probe_grades: dict[str, str]) -> dict[str, object]:
    """Compute the overall audit verdict strictly from measured per-probe grades."""
    missing = [p for p in ALL_PROBES if p not in probe_grades]
    if missing:
        raise ValueError(f"missing probe grades: {missing}")
    extra = [p for p in probe_grades if p not in ALL_PROBES]
    if extra:
        raise ValueError(f"unexpected probe keys: {extra}")
    for probe, grade in probe_grades.items():
        if grade not in VALID_PROBE_GRADES:
            raise ValueError(f"invalid grade {grade!r} for {probe}")

    core = [probe_grades[p] for p in CORE_PROBES]
    all_vals = [probe_grades[p] for p in ALL_PROBES]

    if "FAIL" in all_vals:
        overall = "REFUTED"
    elif "OPEN" in core:
        overall = "INCOMPLETE"
    elif "AMENDED" in all_vals:
        overall = "CONFIRMED-WITH-AMENDMENTS"
    else:
        overall = "CONFIRMED"

    return {
        "overall_verdict": overall,
        "probe_grades": dict(probe_grades),
        "counts": {g: all_vals.count(g) for g in VALID_PROBE_GRADES},
    }
