"""Grade-driven audit verdict reducer for Wave 25 X-A1/A3a cross-lab audit.

Implements Erratum 33 (reachability) and Erratum 51 (verdicts computed strictly
from measured per-task grades and finding tallies, never hard-coded literals).
"""
from __future__ import annotations

from typing import Any, Mapping

REQUIRED_TASKS = (
    "T1_treekit_and_fermion_attraction",
    "T2_hmrv_g0_g1_r_low",
    "T3_hmrv_factor16_resolution",
    "T4_lean_formalization",
)

VALID_TASK_GRADES = frozenset(
    {"VERIFIED_PASS", "VERIFIED_WITH_CORRECTIONS", "FAIL", "OPEN"}
)

VALID_OVERALL_VERDICTS = frozenset(
    {
        "AUDIT_VERIFIED_PASS",
        "AUDIT_VERIFIED_WITH_CORRECTIONS",
        "AUDIT_FAIL",
        "AUDIT_INCOMPLETE",
    }
)


def compute_overall_verdict(
    task_grades: Mapping[str, str],
    critical_findings_count: int,
    major_findings_count: int,
) -> str:
    """Reduce per-task audit grades and severity counts to a single verdict."""
    if set(task_grades.keys()) != set(REQUIRED_TASKS):
        missing = sorted(set(REQUIRED_TASKS) - set(task_grades.keys()))
        extra = sorted(set(task_grades.keys()) - set(REQUIRED_TASKS))
        raise ValueError(
            f"task_grades keys mismatch: missing={missing}, extra={extra}"
        )
    if critical_findings_count < 0 or major_findings_count < 0:
        raise ValueError("Finding counts must be non-negative integers.")
    if not isinstance(critical_findings_count, int) or isinstance(
        critical_findings_count, bool
    ):
        raise ValueError("critical_findings_count must be an int.")
    if not isinstance(major_findings_count, int) or isinstance(
        major_findings_count, bool
    ):
        raise ValueError("major_findings_count must be an int.")

    for task, grade in task_grades.items():
        if grade not in VALID_TASK_GRADES:
            raise ValueError(f"Invalid grade {grade!r} for task {task!r}")

    grades = [task_grades[t] for t in REQUIRED_TASKS]
    if any(g == "FAIL" for g in grades) or critical_findings_count > 0:
        return "AUDIT_FAIL"
    if any(g == "OPEN" for g in grades):
        return "AUDIT_INCOMPLETE"
    if (
        any(g == "VERIFIED_WITH_CORRECTIONS" for g in grades)
        or major_findings_count > 0
    ):
        return "AUDIT_VERIFIED_WITH_CORRECTIONS"
    return "AUDIT_VERIFIED_PASS"


def evaluate_gate_payload(payload: Mapping[str, Any]) -> dict[str, Any]:
    """Compute overall verdict and structured summary from a measured payload."""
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
