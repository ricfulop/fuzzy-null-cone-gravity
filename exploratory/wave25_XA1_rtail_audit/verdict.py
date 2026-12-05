"""Grade-driven audit verdict reducer for Wave 25 X-A1-Rtail cross-lab audit.

Enforces Errata 33 & 51: all four verdict classes are reachable and strictly
computed from measured per-task grades and finding severity counts.
"""
from __future__ import annotations

from typing import Any, Mapping

REQUIRED_TASKS = (
    "R1_cinf_global_arb_audit",
    "R2_finite_l_asymptotics_and_witnesses",
    "R3_lean_formalization",
    "R4_provenance_figure_handoff",
)

VALID_TASK_GRADES = frozenset(
    {"VERIFIED_PASS", "VERIFIED_WITH_CORRECTIONS", "REFUTED", "OPEN"}
)

VALID_OVERALL_VERDICTS = frozenset(
    {
        "AUDIT_VERIFIED_PASS",
        "AUDIT_VERIFIED_WITH_CORRECTIONS",
        "AUDIT_REFUTED_CRITICAL",
        "AUDIT_INCOMPLETE",
    }
)


def compute_overall_verdict(
    task_grades: Mapping[str, str],
    critical_findings_count: int,
    major_findings_count: int,
) -> str:
    if set(task_grades.keys()) != set(REQUIRED_TASKS):
        missing = sorted(set(REQUIRED_TASKS) - set(task_grades.keys()))
        extra = sorted(set(task_grades.keys()) - set(REQUIRED_TASKS))
        raise ValueError(
            f"task_grades keys mismatch: missing={missing}, extra={extra}"
        )
    if (
        not isinstance(critical_findings_count, int)
        or isinstance(critical_findings_count, bool)
        or critical_findings_count < 0
    ):
        raise ValueError("critical_findings_count must be a non-negative int.")
    if (
        not isinstance(major_findings_count, int)
        or isinstance(major_findings_count, bool)
        or major_findings_count < 0
    ):
        raise ValueError("major_findings_count must be a non-negative int.")
    for task, grade in task_grades.items():
        if grade not in VALID_TASK_GRADES:
            raise ValueError(f"Invalid grade {grade!r} for task {task!r}")

    grades = [task_grades[t] for t in REQUIRED_TASKS]
    if any(g == "REFUTED" for g in grades) or critical_findings_count > 0:
        return "AUDIT_REFUTED_CRITICAL"
    if any(g == "OPEN" for g in grades):
        return "AUDIT_INCOMPLETE"
    if (
        any(g == "VERIFIED_WITH_CORRECTIONS" for g in grades)
        or major_findings_count > 0
    ):
        return "AUDIT_VERIFIED_WITH_CORRECTIONS"
    return "AUDIT_VERIFIED_PASS"


def evaluate_gate_payload(payload: Mapping[str, Any]) -> dict[str, Any]:
    task_grades = payload["task_grades"]
    crit = payload["critical_findings_count"]
    maj = payload["major_findings_count"]
    verdict = compute_overall_verdict(task_grades, crit, maj)
    return {
        "overall_verdict": verdict,
        "task_grades": {t: task_grades[t] for t in REQUIRED_TASKS},
        "critical_findings_count": crit,
        "major_findings_count": maj,
        "all_tasks_closed": all(
            task_grades[t] != "OPEN" for t in REQUIRED_TASKS
        ),
    }
