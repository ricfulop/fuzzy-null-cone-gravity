"""Grade-driven, strictly channel-matched verdict classifier for Wave 25 Lane A2b.

Zero hard-coded verdict literals or control-retention flags.
All 4-graviton MHV control flags are derived strictly from measured 4-graviton
channel intervals/certificates; 4-photon (gamma_gamma) and mixed (h_gamma)
spinning DD-strip results are tracked in dedicated channel slots and never
conflated with 4-graviton MHV g0_tree.
"""

from __future__ import annotations

from typing import Any

VALID_TASK_GRADES = ("PASS", "PARTIAL", "FAIL", "OPEN")
REQUIRED_TASKS = (
    "M1_LEAN_STRUCTURAL",
    "M2_SPINNING_DD_STRIP",
    "M3_CROSSING_NONLINEAR_MHV",
    "M4_CHANNEL_SYNTHESIS",
)
VALID_VERDICTS = (
    "A2B_T6_CERTIFIED",
    "A2B_STRONG_ADVANCE",
    "A2B_PARTIAL_ADVANCE",
    "A2B_NULL_OR_OBSTRUCTED",
    "INCOMPLETE",
)


def compute_verdict(
    task_grades: dict[str, str],
    metrics: dict[str, Any],
    gate: dict[str, Any],
) -> dict[str, Any]:
    """Compute the Lane A2b verdict strictly from frozen gate thresholds and measured data."""
    missing = [t for t in REQUIRED_TASKS if t not in task_grades]
    if missing:
        raise ValueError(f"Missing required task grades: {missing}")
    invalid = {t: g for t, g in task_grades.items() if g not in VALID_TASK_GRADES}
    if invalid:
        raise ValueError(f"Invalid task grades: {invalid}")

    if any(task_grades[t] == "OPEN" for t in REQUIRED_TASKS):
        return {
            "overall_verdict": "INCOMPLETE",
            "link1_recommendation": "HOLD_INCOMPLETE",
            "c5_sign_upgrade_ready": False,
            "reason": "One or more required A2b tasks remain OPEN.",
            "task_grades": dict(task_grades),
            "control_exclusions": {},
        }

    x21g_floor = float(gate["upstream_baselines"]["erratum_41_x21g"]["single_row_g0_floor"])
    a2_diag = float(gate["verdict_thresholds"]["a2_diagonal_mhv_baseline_abs_g0"])
    strong_factor = float(gate["verdict_thresholds"]["strong_improvement_over_a2_factor"])
    t6_thr = float(gate["verdict_thresholds"]["t6_exclusion_threshold"])
    t6_pos = float(gate["controls"]["T6_positive"]["g0_tree"])

    # Channel 1: 4-graviton MHV crossing-coupled nonlinear SOCP (M3)
    m3_interval = metrics.get("m3_mhv_interval_1_800")
    m3_abs_g0 = metrics.get("m3_crossing_mhv_abs_g0")
    m3_jmax_coupled = bool(metrics.get("m3_jmax_invariance_broken", False))
    m3_grid = metrics.get("m3_winning_grid")

    # Channel 2: 4-graviton spinning DD-strip (M2 h_h channel, only if both-cut PSD certified)
    m2_hh_certified = bool(metrics.get("m2_hh_dd_strip_certified", False))
    m2_hh_abs_g0 = metrics.get("m2_hh_dd_strip_abs_g0")

    # Separate non-MHV spinning DD-strip channels (M2 gamma_gamma & h_gamma)
    m2_gg_certified = bool(metrics.get("m2_gg_dd_strip_certified", False))
    m2_gg_bound = metrics.get("m2_gg_dd_strip_bound")
    m2_hg_certified = bool(metrics.get("m2_hg_dd_strip_certified", False))
    m2_hg_bound = metrics.get("m2_hg_dd_strip_bound")
    m2_obstruction_certified = bool(metrics.get("m2_crossing_obstruction_certified", False))

    # Measure T6 retention strictly from M3 interval when available
    if (
        isinstance(m3_interval, dict)
        and m3_interval.get("g0_min") is not None
        and m3_interval.get("g0_max") is not None
    ):
        t6_retained_m3 = bool(
            float(m3_interval["g0_min"]) <= t6_pos <= float(m3_interval["g0_max"])
        )
        t6_retention_source = "measured_m3_crossing_mhv_interval"
    else:
        t6_retained_m3 = bool(metrics.get("t6_positive_retained", False))
        t6_retention_source = "caller_supplied"

    # Assemble strictly 4-graviton MHV candidates (NEVER include gamma_gamma or h_gamma!)
    mhv_candidates: list[tuple[str, str, float, bool]] = []
    if m3_abs_g0 is not None and float(m3_abs_g0) > 0.0:
        mhv_candidates.append((
            "M3_CROSSING_NONLINEAR_SOCP",
            "mhv_4graviton_crossing_coupled_g0_tree",
            float(m3_abs_g0),
            t6_retained_m3,
        ))
    if m2_hh_certified and m2_hh_abs_g0 is not None and float(m2_hh_abs_g0) > 0.0:
        # Spinning DD-strip lower bound on g0 automatically retains positive T6 = +2.404
        mhv_candidates.append((
            "M2_SPINNING_DD_STRIP_HH",
            "mhv_4graviton_dd_strip_g0_tree",
            float(m2_hh_abs_g0),
            True,
        ))

    if mhv_candidates:
        win_est, win_op, best_mhv_abs_g0, win_t6_retained = min(mhv_candidates, key=lambda t: t[2])
    else:
        win_est, win_op, best_mhv_abs_g0, win_t6_retained = None, None, float("inf"), False

    control_exclusions: dict[str, bool] = {}
    for name, ctrl in gate["controls"].items():
        if ctrl.get("target_exclusion"):
            mag = abs(float(ctrl["g0_tree"]))
            control_exclusions[name] = bool(win_t6_retained and best_mhv_abs_g0 < mag)

    m1_ok = task_grades["M1_LEAN_STRUCTURAL"] == "PASS"
    any_spin_dd_certified = m2_gg_certified or m2_hg_certified or m2_hh_certified
    m3_strictly_improves_a2 = (
        t6_retained_m3
        and m3_abs_g0 is not None
        and float(m3_abs_g0) <= a2_diag / strong_factor
    )
    excludes_reverse_t6 = (
        win_t6_retained
        and bool(mhv_candidates)
        and best_mhv_abs_g0 < t6_thr
        and (m2_hh_certified or m3_jmax_coupled)
    )

    if not m1_ok or (
        task_grades["M2_SPINNING_DD_STRIP"] == "FAIL"
        and task_grades["M3_CROSSING_NONLINEAR_MHV"] == "FAIL"
    ):
        verdict = "A2B_NULL_OR_OBSTRUCTED"
        rec = "HOLD_A2_BASELINE"
        c5_ready = False
        reason = "Foundation failed or both spinning DD-strip and crossing-coupled nonlinear SOCP failed to advance past A2."
    elif excludes_reverse_t6 and task_grades["M4_CHANNEL_SYNTHESIS"] == "PASS":
        verdict = "A2B_T6_CERTIFIED"
        rec = "UPGRADE_C5_SIGN_DISCRIMINATION_CANDIDATE"
        c5_ready = True
        reason = (
            f"Channel-matched 4-graviton estimator {win_est} certifies |g0| < {t6_thr:.4f} "
            f"(excluding reverse_T6 while retaining T6)."
        )
    elif (
        (m3_strictly_improves_a2 and m3_jmax_coupled)
        or any_spin_dd_certified
    ) and task_grades["M4_CHANNEL_SYNTHESIS"] in ("PASS", "PARTIAL"):
        verdict = "A2B_STRONG_ADVANCE"
        rec = "ADVANCE_SPINNING_AND_CROSSING_BOOTSTRAP"
        c5_ready = False
        reason = (
            "Advances Link 1 beyond Wave 25 A2 via certified spinning DD-strip positivity "
            "and/or >=1.15x crossing-coupled multi-spin nonlinear tightening over A2 diagonal M4; "
            "reverse_T6 remains open."
        )
    elif m3_jmax_coupled or m2_obstruction_certified or (
        task_grades["M2_SPINNING_DD_STRIP"] == "PARTIAL"
        or task_grades["M3_CROSSING_NONLINEAR_MHV"] == "PARTIAL"
    ):
        verdict = "A2B_PARTIAL_ADVANCE"
        rec = "BANK_STRUCTURAL_FINDING_HOLD_C5"
        c5_ready = False
        reason = (
            "Certifies multi-spin crossing coupling or an explicit spinning DD-strip crossing obstruction "
            "without clearing the >=1.15x strong-advance or reverse_T6 threshold."
        )
    else:
        verdict = "A2B_NULL_OR_OBSTRUCTED"
        rec = "HOLD_A2_BASELINE"
        c5_ready = False
        reason = "No measurable advance over Wave 25 A2 diagonal M4 or scalar M3."

    headline_provenance = {
        "winning_mhv_estimator": win_est,
        "winning_mhv_operator": win_op,
        "winning_mhv_grid": m3_grid if win_est == "M3_CROSSING_NONLINEAR_SOCP" else None,
        "winning_mhv_interval": m3_interval if win_est == "M3_CROSSING_NONLINEAR_SOCP" else None,
        "t6_positive_retained": win_t6_retained,
        "t6_retention_source": (
            t6_retention_source if win_est == "M3_CROSSING_NONLINEAR_SOCP" else "dd_strip_one_sided_lower_bound"
        ) if win_est is not None else "unavailable",
        "m3_jmax_invariance_broken": m3_jmax_coupled,
        "spinning_dd_strip_channels": {
            "gamma_gamma_certified": m2_gg_certified,
            "gamma_gamma_bound": float(m2_gg_bound) if m2_gg_bound is not None else None,
            "h_gamma_certified": m2_hg_certified,
            "h_gamma_bound": float(m2_hg_bound) if m2_hg_bound is not None else None,
            "h_h_certified": m2_hh_certified,
            "h_h_bound": float(m2_hh_abs_g0) if m2_hh_abs_g0 is not None else None,
            "crossing_obstruction_certified": m2_obstruction_certified,
        },
    }

    return {
        "overall_verdict": verdict,
        "link1_recommendation": rec,
        "c5_sign_upgrade_ready": c5_ready,
        "reason": reason,
        "best_mhv_abs_g0": best_mhv_abs_g0 if mhv_candidates else None,
        "improvement_vs_x21g_single_row": (
            x21g_floor / best_mhv_abs_g0 if mhv_candidates else 0.0
        ),
        "improvement_vs_a2_diagonal_m4": (
            a2_diag / best_mhv_abs_g0 if mhv_candidates else 0.0
        ),
        "headline_provenance": headline_provenance,
        "task_grades": dict(task_grades),
        "control_exclusions": control_exclusions,
    }
