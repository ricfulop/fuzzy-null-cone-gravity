"""Grade-driven verdict classifier for Wave 25 Lane A2.

All verdict classes are computed deterministically from measured task grades and
channel-matched quantitative exclusion envelopes with zero hard-coded verdict
or control-retention literals.

Decision D12 / D13 provenance discipline:
- 4-graviton MHV g0_tree bounds (M4 finite-model SOCP; M2 MHV ONLY when
  mhv_certified_valid=True) are strictly separated from scalar+GR (g2 / c_hat_20)
  bounds (M2 scalar, M3 DD-strip).
- MHV control_exclusions and SIGN_ESCAPE_STRONG / SIGN_ESCAPE_T6 thresholds are
  evaluated strictly against channel-matched 4-graviton MHV certificates and
  measured T6 retention (g0_min <= g0_T6 <= g0_max).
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
    t6_pos_val = float(gate["controls"]["T6_positive"]["g0_tree"])

    best_abs_g0_ir_scalar = reach_metrics.get("best_abs_g0_ir_scalar")
    best_abs_g0_ir_mhv = reach_metrics.get("best_abs_g0_ir_mhv")
    best_abs_g0_dd_strip = reach_metrics.get("best_abs_g0_dd_strip")
    best_abs_g0_nonlinear_sdp = reach_metrics.get("best_abs_g0_nonlinear_sdp")
    nonlinear_symmetry_broken = bool(reach_metrics.get("nonlinear_symmetry_broken", False))
    mhv_certified_valid = bool(reach_metrics.get("mhv_certified_valid", False))

    # Derive T6 positive retention from measured interval when provided (never hard-coded)
    mhv_interval = reach_metrics.get("m4_mhv_interval_1_800")
    if (
        isinstance(mhv_interval, dict)
        and mhv_interval.get("g0_min") is not None
        and mhv_interval.get("g0_max") is not None
    ):
        t6_positive_retained = bool(
            float(mhv_interval["g0_min"]) <= t6_pos_val <= float(mhv_interval["g0_max"])
        )
        t6_retention_source = "measured_m4_mhv_interval"
    else:
        t6_positive_retained = bool(reach_metrics.get("t6_positive_retained", False))
        t6_retention_source = "caller_supplied_reach_metric"

    # Strictly separate 4-graviton MHV channel-matched bounds from scalar+GR bounds.
    # Uncertified M2 1-loop MHV estimates (mhv_certified_valid=False) are NEVER admitted.
    mhv_entries: list[tuple[str, str, float]] = []
    if mhv_certified_valid and best_abs_g0_ir_mhv is not None and float(best_abs_g0_ir_mhv) > 0.0:
        mhv_entries.append((
            "M2_STRIPPED_IR_MHV_CERTIFIED",
            "mhv_4graviton_B4_g0_tree",
            float(best_abs_g0_ir_mhv),
        ))
    if best_abs_g0_nonlinear_sdp is not None and float(best_abs_g0_nonlinear_sdp) > 0.0:
        mhv_entries.append((
            "M4_NONLINEAR_SOCP_FINITE_MODEL",
            "mhv_4graviton_s3_beta22_g0_tree_finite_grid",
            float(best_abs_g0_nonlinear_sdp),
        ))

    scalar_entries: list[tuple[str, str, float]] = []
    if best_abs_g0_ir_scalar is not None and float(best_abs_g0_ir_scalar) > 0.0:
        scalar_entries.append((
            "M2_STRIPPED_IR_SCALAR_CERTIFIED",
            "scalar_stu_c_hat_20_over_8pi_G",
            float(best_abs_g0_ir_scalar),
        ))
    if best_abs_g0_dd_strip is not None and float(best_abs_g0_dd_strip) > 0.0:
        scalar_entries.append((
            "M3_DD_STRIP_SCALAR_CERTIFIED",
            "scalar_stu_g2_over_8pi_GN_Lambda2",
            float(best_abs_g0_dd_strip),
        ))

    if mhv_entries:
        win_mhv_est, win_mhv_op, best_mhv_abs_g0 = min(mhv_entries, key=lambda t: t[2])
    else:
        win_mhv_est, win_mhv_op, best_mhv_abs_g0 = None, None, float("inf")

    if scalar_entries:
        win_sc_est, win_sc_op, best_scalar_abs_g2 = min(scalar_entries, key=lambda t: t[2])
    else:
        win_sc_est, win_sc_op, best_scalar_abs_g2 = None, None, float("inf")

    # Control exclusions are strictly channel-matched to 4-graviton MHV g0_tree!
    # Scalar bounds (M2 scalar, M3 DD-strip) stay separately labeled and NEVER flip MHV controls.
    control_exclusions: dict[str, bool] = {}
    for name, ctrl in gate["controls"].items():
        if ctrl.get("target_exclusion"):
            mag = abs(float(ctrl["g0_tree"]))
            control_exclusions[name] = bool(t6_positive_retained and best_mhv_abs_g0 < mag)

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

    beats_x21g_strong_mhv = (
        t6_positive_retained
        and bool(mhv_entries)
        and best_mhv_abs_g0 <= x21g_floor / imp_factor
        and best_mhv_abs_g0 < strong_thr
    )
    excludes_reverse_t6_mhv = (
        t6_positive_retained
        and mhv_certified_valid
        and best_abs_g0_ir_mhv is not None
        and float(best_abs_g0_ir_mhv) < t6_thr
    )

    winning_grid = reach_metrics.get("m4_winning_grid") if win_mhv_est == "M4_NONLINEAR_SOCP_FINITE_MODEL" else None
    grid_tag = (
        f" (finite grid J_max={winning_grid['J_max']}, N_x={winning_grid['N_x']}, "
        f"x_max={winning_grid['x_max']}, bounded_uv_tail={winning_grid['bounded_uv_tail']})"
        if isinstance(winning_grid, dict)
        else ""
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
    elif beats_x21g_strong_mhv and any_method_pass:
        verdict = "SIGN_ESCAPE_STRONG"
        rec = "ADVANCE_METHOD_CLASS_BEYOND_PARSEVAL_FLOOR"
        c5_ready = False
        reason = (
            f"Channel-matched MHV estimator {win_mhv_est}{grid_tag} overcomes Erratum-41 O(1/lambda) "
            f"Parseval floor by >=5x at lambda=1/800 and excludes strong negative control (-100) while "
            f"retaining T6; reverse_T6 reach remains open. Scalar-channel bounds (M3 DD-strip, M2 scalar) "
            f"are reported separately."
        )
    elif any_method_pass or nonlinear_symmetry_broken or (
        best_mhv_abs_g0 < x21g_floor and t6_positive_retained
    ) or (
        best_scalar_abs_g2 < x21g_floor
    ):
        verdict = "SIGN_ESCAPE_PARTIAL"
        rec = "HOLD_PARTIAL_WITH_SYMMETRY_BREAKING_CREDIT"
        c5_ready = False
        reason = (
            "Demonstrates certified reflection-symmetry breaking or sub-floor scalar-channel improvement, "
            "without clearing the >=5x channel-matched MHV strong-control threshold or reverse_T6."
        )
    else:
        verdict = "SIGN_ESCAPE_FAIL"
        rec = "HOLD_INCLUSION_ONLY"
        c5_ready = False
        reason = "No method class broke Erratum-41 sign blindness or improved on the Parseval floor."

    headline_provenance = {
        "winning_mhv_estimator": win_mhv_est,
        "winning_mhv_operator": win_mhv_op,
        "winning_mhv_grid": winning_grid,
        "winning_mhv_interval": mhv_interval if win_mhv_est == "M4_NONLINEAR_SOCP_FINITE_MODEL" else None,
        "t6_positive_retained": t6_positive_retained,
        "t6_retention_source": t6_retention_source,
        "best_scalar_channel_estimator": win_sc_est,
        "best_scalar_channel_operator": win_sc_op,
        "best_scalar_channel_bound": best_scalar_abs_g2 if scalar_entries else None,
        "uncertified_m2_mhv_1loop_estimate_excluded": (
            float(best_abs_g0_ir_mhv)
            if (not mhv_certified_valid and best_abs_g0_ir_mhv is not None)
            else None
        ),
    }

    return {
        "overall_verdict": verdict,
        "link1_recommendation": rec,
        "c5_sign_upgrade_ready": c5_ready,
        "reason": reason,
        "best_overall_abs_g0": best_mhv_abs_g0 if mhv_entries else None,
        "best_mhv_abs_g0": best_mhv_abs_g0 if mhv_entries else None,
        "best_scalar_abs_g2": best_scalar_abs_g2 if scalar_entries else None,
        "improvement_factor_vs_x21g_single_row": (
            x21g_floor / best_mhv_abs_g0 if mhv_entries else 0.0
        ),
        "headline_provenance": headline_provenance,
        "task_grades": dict(task_grades),
        "control_exclusions": control_exclusions,
    }
