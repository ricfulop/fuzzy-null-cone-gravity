"""Grade-driven verdict classifier for Wave 25 Lane A2.

All verdict classes are computed deterministically from measured task grades and
quantitative exclusion envelopes with zero hard-coded verdict literals.
"""

from __future__ import annotations

from typing import Any

VALID_TASK_GRADES = ("PASS", "PARTIAL", "FAIL", "OPEN")
REQUIRED_TASKS = (
    "M1_BRIDGE_LEAN",
    "M2_STRIPPED_IR",
    "M3_DD_STRIP",
    "M4_NONLINEAR_SDP",
)
VALID_VERDICTS = (
    "SIGN_ESCAPE_T6",
    "SIGN_ESCAPE_STRONG",
    "SIGN_ESCAPE_PARTIAL",
    "SIGN_ESCAPE_FAIL",
    "INCOMPLETE",
)


def compute_verdict(
    task_grades: dict[str, str],
    reach_metrics: dict[str, Any],
    gate: dict[str, Any],
) -> dict[str, Any]:
    """Compute the Lane A2 verdict strictly from frozen gate thresholds and measured grades."""
    missing = [t for t in REQUIRED_TASKS if t not in task_grades]
    if missing:
        raise ValueError(f"Missing required task grades: {missing}")

    invalid = {
        t: g for t, g in task_grades.items() if g not in VALID_TASK_GRADES
    }
    if invalid:
        raise ValueError(f"Invalid task grades: {invalid}")

    # Incomplete if any task remains OPEN
    if any(task_grades[t] == "OPEN" for t in REQUIRED_TASKS):
        return {
            "overall_verdict": "INCOMPLETE",
            "link1_recommendation": "HOLD_PARTIAL",
            "c5_sign_upgrade_ready": False,
            "reason": "One or more required tasks remain OPEN.",
            "task_grades": dict(task_grades),
            "control_exclusions": {},
        }

    # Check quantitative sign-discrimination reach in certified/valid perturbative regime
    x21g_floor = float(gate["erratum_41_baseline"]["reference_single_row_g0_floor"])
    imp_factor = float(gate["verdict_thresholds"]["strong_improvement_factor_over_x21g_at_1_800"])
    t6_thr = float(gate["verdict_thresholds"]["t6_exclusion_threshold"])
    strong_thr = float(gate["verdict_thresholds"]["strong_neg_exclusion_threshold"])

    best_abs_g0_ir_scalar = reach_metrics.get("best_abs_g0_ir_scalar")
    best_abs_g0_ir_mhv = reach_metrics.get("best_abs_g0_ir_mhv")
    best_abs_g0_dd_strip = reach_metrics.get("best_abs_g0_dd_strip")
    best_abs_g0_nonlinear_sdp = reach_metrics.get("best_abs_g0_nonlinear_sdp")
    t6_positive_retained = bool(reach_metrics.get("t6_positive_retained", False))
    nonlinear_symmetry_broken = bool(reach_metrics.get("nonlinear_symmetry_broken", False))
    mhv_certified_valid = bool(reach_metrics.get("mhv_certified_valid", False))

    # Only include certified/valid bounds in finite_candidates; never let an uncertified
    # MHV 1-loop scaling estimate (mhv_certified_valid=False) claim control exclusions.
    raw_candidates = [
        best_abs_g0_ir_scalar,
        best_abs_g0_ir_mhv if mhv_certified_valid else None,
        best_abs_g0_dd_strip,
        best_abs_g0_nonlinear_sdp,
    ]
    finite_candidates = [
        float(v) for v in raw_candidates if v is not None and float(v) > 0.0
    ]
    best_overall_abs_g0 = min(finite_candidates) if finite_candidates else float("inf")

    control_exclusions: dict[str, bool] = {}
    for name, ctrl in gate["controls"].items():
        if ctrl.get("target_exclusion"):
            mag = abs(float(ctrl["g0_tree"]))
            control_exclusions[name] = bool(t6_positive_retained and best_overall_abs_g0 < mag)

    # Check M1 lean foundation
    m1_ok = task_grades["M1_BRIDGE_LEAN"] == "PASS"
    any_method_pass = any(
        task_grades[t] == "PASS"
        for t in ("M2_STRIPPED_IR", "M3_DD_STRIP", "M4_NONLINEAR_SDP")
    )
    all_methods_fail = all(
        task_grades[t] == "FAIL"
        for t in ("M2_STRIPPED_IR", "M3_DD_STRIP", "M4_NONLINEAR_SDP")
    )

    beats_x21g_strong = (
        t6_positive_retained
        and best_overall_abs_g0 <= x21g_floor / imp_factor
        and best_overall_abs_g0 < strong_thr
    )
    excludes_reverse_t6_mhv = (
        t6_positive_retained
        and mhv_certified_valid
        and best_abs_g0_ir_mhv is not None
        and float(best_abs_g0_ir_mhv) < t6_thr
    )

    if not m1_ok or all_methods_fail:
        verdict = "SIGN_ESCAPE_FAIL"
        rec = "HOLD_INCLUSION_ONLY"
        c5_ready = False
        reason = "Foundation failed or all non-zero-transfer method classes failed to improve on Erratum 41."
    elif excludes_reverse_t6_mhv and any_method_pass:
        verdict = "SIGN_ESCAPE_T6"
        rec = "UPGRADE_SIGN_DISCRIMINATION_CANDIDATE"
        c5_ready = True
        reason = (
            "Certified MHV IR-regulated/nonlinear bound excludes reverse_T6 while retaining T6 "
            "inside a valid perturbative window."
        )
    elif beats_x21g_strong and any_method_pass:
        verdict = "SIGN_ESCAPE_STRONG"
        rec = "ADVANCE_METHOD_CLASS_BEYOND_PARSEVAL_FLOOR"
        c5_ready = False
        reason = (
            "Overcomes Erratum-41 O(1/lambda) Parseval floor by >=5x at lambda=1/800 and excludes "
            "strong negative controls while retaining T6; reverse_T6 reach remains quantified."
        )
    elif any_method_pass or nonlinear_symmetry_broken or (
        best_overall_abs_g0 < x21g_floor and t6_positive_retained
    ):
        verdict = "SIGN_ESCAPE_PARTIAL"
        rec = "HOLD_PARTIAL_WITH_SYMMETRY_BREAKING_CREDIT"
        c5_ready = False
        reason = (
            "Demonstrates certified reflection-symmetry breaking or sub-floor scalar improvement, "
            "without yet clearing the >=5x strong-control threshold or reverse_T6 in MHV gravity."
        )
    else:
        verdict = "SIGN_ESCAPE_FAIL"
        rec = "HOLD_INCLUSION_ONLY"
        c5_ready = False
        reason = "No method class broke Erratum-41 sign blindness or improved on the Parseval floor."

    return {
        "overall_verdict": verdict,
        "link1_recommendation": rec,
        "c5_sign_upgrade_ready": c5_ready,
        "reason": reason,
        "best_overall_abs_g0": best_overall_abs_g0 if finite_candidates else None,
        "improvement_factor_vs_x21g_single_row": (
            x21g_floor / best_overall_abs_g0 if finite_candidates else 0.0
        ),
        "task_grades": dict(task_grades),
        "control_exclusions": control_exclusions,
    }
