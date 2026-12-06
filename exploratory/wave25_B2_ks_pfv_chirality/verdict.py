"""Pure deterministic verdict reducer for Wave 25 Lane B2 (v2 pre-sweep freeze).

Computes Stage 1, Stage 2, and overall verdicts strictly from per-item grades
(Errata 33, 51, 63). No verdict literal is ever hard-wired from outside inputs.
"""

from __future__ import annotations

from typing import Any


REQUIRED_CONTROL_KEYS = (
    "dkmmr_positive_control",
    "mmns_orome_L50_reject",
    "mmns_orome_L51_accept",
    "neg_non_orthogonal_K",
    "neg_reversed_cone",
    "neg_budget_exceeded",
    "neg_non_integral_shift",
)

REQUIRED_PFV_ROW_CHECKS = (
    "mirror_frst_certified",
    "mirror_monodromy_Sp_Z",
    "n_invertible",
    "p_solves_linear_system",
    "k_dot_p_zero",
    "cone_interior",
    "linear_shift_integral",
    "constant_shift_integral",
    "tadpole_positive",
    "tadpole_within_budget",
)

REQUIRED_QUIVER_ROW_CHECKS = (
    "mukai_fi_admissible",
    "nonabelian_anomaly_free",
    "three_generations",
    "massless_hypercharge_compatible",
    "ads_runaway_free",
    "tadpole_margin_nonnegative",
)


def controls_grade(controls: dict[str, str]) -> str:
    """Return PASS iff every required positive and negative control is PASS."""
    for key in REQUIRED_CONTROL_KEYS:
        if key not in controls:
            return "INCOMPLETE"
        val = controls[key]
        if val == "FAIL":
            return "FAIL"
        if val != "PASS":
            return "INCOMPLETE"
    return "PASS"


def pfv_row_grade(checks: dict[str, Any]) -> str:
    """Classify a single exact PFV flux candidate row."""
    for key in REQUIRED_PFV_ROW_CHECKS:
        if key not in checks:
            return "INCOMPLETE"
        val = checks[key]
        if val is False or val == "FAIL":
            return "FAIL"
        if val is None or val == "OPEN" or val == "INCOMPLETE":
            return "INCOMPLETE"
        if val is not True and val != "PASS":
            return "FAIL"
    return "PASS"


def stage1_verdict(
    controls: dict[str, str],
    polytope_summaries: list[dict[str, Any]],
    expected_cohort_count: int | None = None,
) -> str:
    """Compute Stage 1 verdict from control grades and scanned polytope summaries.

    Enforces:
    - Every SKIPPED_FILTER row MUST have certified_pfv_count == 0 (else INCOMPLETE).
    - SEARCH-EXHAUSTED requires completed >= 1 and (when expected_cohort_count is
      supplied) completed == expected_cohort_count.
    """
    c_grade = controls_grade(controls)
    if c_grade == "FAIL":
        return "B2-CONTROL-FAIL"
    if c_grade != "PASS":
        return "B2-INCOMPLETE"
    if not polytope_summaries:
        return "B2-INCOMPLETE"

    completed = 0
    total_passes = 0
    for poly in polytope_summaries:
        status = poly.get("scan_status")
        passes = poly.get("certified_pfv_count")
        if not isinstance(passes, int) or passes < 0:
            return "B2-INCOMPLETE"
        if status == "COMPLETE":
            completed += 1
            total_passes += passes
        elif status == "SKIPPED_FILTER":
            if passes != 0:
                return "B2-INCOMPLETE"
        else:
            return "B2-INCOMPLETE"

    if completed == 0:
        return "B2-INCOMPLETE"
    if expected_cohort_count is not None:
        if not isinstance(expected_cohort_count, int) or expected_cohort_count <= 0:
            return "B2-INCOMPLETE"
        if completed < expected_cohort_count and total_passes == 0:
            return "B2-INCOMPLETE"
        if completed != expected_cohort_count and total_passes == 0:
            return "B2-INCOMPLETE"

    if total_passes > 0:
        return "B2-PFV-FOUND"
    return "B2-SEARCH-EXHAUSTED"


def quiver_row_grade(checks: dict[str, Any]) -> str:
    """Classify a single (polytope, PFV, quiver_model) compatibility row."""
    has_open = False
    for key in REQUIRED_QUIVER_ROW_CHECKS:
        if key not in checks:
            return "INCOMPLETE"
        val = checks[key]
        if val is False or val == "FAIL":
            return "FAIL"
        if val is None or val == "OPEN" or val == "INCOMPLETE":
            has_open = True
        elif val is not True and val != "PASS":
            return "FAIL"
    if has_open:
        return "OPEN"
    return "PASS"


def stage2_verdict(
    s1_verdict: str,
    quiver_rows: list[dict[str, Any]],
) -> str:
    """Compute Stage 2 verdict from Stage 1 verdict and quiver evaluation rows."""
    if s1_verdict != "B2-PFV-FOUND":
        return "B2-INCOMPLETE"
    if not quiver_rows:
        return "B2-INCOMPLETE"

    grades = [quiver_row_grade(row.get("checks", {})) for row in quiver_rows]
    if any(g == "PASS" for g in grades):
        return "B2-CHIRAL-PASS"
    if any(g in ("INCOMPLETE", "OPEN") for g in grades):
        return "B2-INCOMPLETE"
    return "B2-CHIRAL-OBSTRUCTED"


def overall_verdict(
    controls: dict[str, str],
    polytope_summaries: list[dict[str, Any]],
    quiver_rows: list[dict[str, Any]],
    expected_cohort_count: int | None = None,
) -> dict[str, str]:
    """Compute all three verdicts strictly from measured inputs."""
    s1 = stage1_verdict(
        controls,
        polytope_summaries,
        expected_cohort_count=expected_cohort_count,
    )
    s2 = stage2_verdict(s1, quiver_rows)

    if s1 == "B2-CONTROL-FAIL":
        overall = "B2-CONTROL-FAIL"
    elif s1 == "B2-INCOMPLETE":
        overall = "B2-INCOMPLETE"
    elif s1 == "B2-SEARCH-EXHAUSTED":
        overall = "B2-SEARCH-EXHAUSTED"
    elif s1 == "B2-PFV-FOUND":
        if s2 == "B2-CHIRAL-PASS":
            overall = "B2-PFV-CHIRAL-CANDIDATE"
        elif s2 == "B2-CHIRAL-OBSTRUCTED":
            overall = "B2-CHIRAL-OBSTRUCTED"
        else:
            overall = "B2-PFV-ONLY"
    else:
        overall = "B2-INCOMPLETE"

    return {
        "controls_grade": controls_grade(controls),
        "stage1_verdict": s1,
        "stage2_verdict": s2,
        "overall_verdict": overall,
    }
