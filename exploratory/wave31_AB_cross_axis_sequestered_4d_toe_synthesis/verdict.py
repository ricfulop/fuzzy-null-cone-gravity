"""Frozen fail-closed verdict reducer for Wave 31 Track W31-AB."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"

VERDICT_SURVIVOR = "SURVIVOR_CROSS_AXIS_AB_TOE_CANDIDATE"
VERDICT_SCOPED_OBSTRUCTION = "SCOPED_OBSTRUCTION_CROSS_AXIS_AB"
VERDICT_HOLD = "HOLD_EXACT_OPEN_GAP"

VALID_VERDICTS = (
    VERDICT_SURVIVOR,
    VERDICT_SCOPED_OBSTRUCTION,
    VERDICT_HOLD,
)


def load_design_gate(path: Path | None = None) -> dict[str, Any]:
    target = path or GATE_PATH
    with target.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _is_finite_number(val: Any) -> bool:
    return (
        isinstance(val, (int, float))
        and not isinstance(val, bool)
        and math.isfinite(float(val))
    )


def _check_governance(gov: dict[str, Any], reasons: list[str]) -> bool:
    ok = True
    checks = [
        ("fabricated_proxy_spectrum_used", False),
        ("refuted_w26_1_cited_as_valid", False),
        ("quarantine_checks_all_exit_1", True),
        ("wave25_handoffs_sha256_verified", True),
        ("pdf_grounding_complete", True),
        ("task0_frozen_parity_verified", True),
    ]
    for key, expected in checks:
        if gov.get(key) is not expected:
            reasons.append(f"governance.{key} must be {expected!r}")
            ok = False

    if gov.get("remote_cloud_spend_usd") != 0 or isinstance(
        gov.get("remote_cloud_spend_usd"), bool
    ):
        reasons.append("governance.remote_cloud_spend_usd must be 0")
        ok = False
    if gov.get("tracked_cloud_runs") != 0 or isinstance(
        gov.get("tracked_cloud_runs"), bool
    ):
        reasons.append("governance.tracked_cloud_runs must be 0")
        ok = False
    if gov.get("banned_token_hits") != 0 or isinstance(
        gov.get("banned_token_hits"), bool
    ):
        reasons.append("governance.banned_token_hits must be 0")
        ok = False
    return ok


def _check_verification(
    ver: dict[str, Any], gate: dict[str, Any], reasons: list[str]
) -> bool:
    th = gate["thresholds"]
    ok = True
    bool_reqs = [
        "crosscheck_passed",
        "crosscheck_zero_local_imports",
        "lean_passed",
        "lean_pure_init",
        "figures_arial_only",
        "figures_300dpi",
        "strict_json_verified",
    ]
    for key in bool_reqs:
        if ver.get(key) is not True:
            reasons.append(f"verification.{key} must be True")
            ok = False

    if ver.get("lean_sorry_count") != 0 or isinstance(ver.get("lean_sorry_count"), bool):
        reasons.append("verification.lean_sorry_count must be 0")
        ok = False

    mut_rej = ver.get("lean_mutations_rejected")
    if not isinstance(mut_rej, int) or isinstance(mut_rej, bool) or mut_rej < int(
        th["lean_min_rejected_mutations"]
    ):
        reasons.append(
            f"verification.lean_mutations_rejected must be >= {th['lean_min_rejected_mutations']}"
        )
        ok = False

    fig_n = ver.get("figures_count")
    if not isinstance(fig_n, int) or isinstance(fig_n, bool) or fig_n < int(
        th["figures_min_count"]
    ):
        reasons.append(
            f"verification.figures_count must be >= {th['figures_min_count']}"
        )
        ok = False

    rk4_err = ver.get("rk4_crosscheck_max_rel_err")
    if not _is_finite_number(rk4_err) or float(rk4_err) > float(
        th["pillar2_rk4_crosscheck_max_rel_err"]
    ):
        reasons.append("verification.rk4_crosscheck_max_rel_err exceeds threshold")
        ok = False
    return ok


def _evaluate_pillar1(
    p1: dict[str, Any], gate: dict[str, Any], reasons: list[str]
) -> tuple[str, int]:
    th = gate["thresholds"]
    req_audited = int(th["pillar1_audited_cells_required"])

    if p1.get("milp_z3_agreement_all") is not True:
        reasons.append("pillar1.milp_z3_agreement_all must be True")
        return "HOLD_EXACT_OPEN_GAP", 0

    audited_m0 = p1.get("audited_unsat_count_mode0")
    audited_m1 = p1.get("audited_unsat_count_mode1")
    audited_tot = p1.get("audited_cell_count")
    constructed = p1.get("mode1_constructed_survivor_count", 0)
    novel_gaps_open = p1.get("mode1_novel_sat_all_have_open_gaps")

    for name, val in [
        ("audited_cell_count", audited_tot),
        ("audited_unsat_count_mode0", audited_m0),
        ("audited_unsat_count_mode1", audited_m1),
        ("mode1_constructed_survivor_count", constructed),
    ]:
        if not isinstance(val, int) or isinstance(val, bool) or val < 0:
            reasons.append(f"pillar1.{name} must be a non-negative integer")
            return "HOLD_EXACT_OPEN_GAP", 0

    if audited_tot < req_audited:
        reasons.append(
            f"pillar1.audited_cell_count ({audited_tot}) < required ({req_audited})"
        )
        return "HOLD_EXACT_OPEN_GAP", 0

    if constructed >= 1:
        if p1.get("constructed_survivor_all_gates_closed") is True:
            return "SURVIVOR", constructed
        reasons.append(
            "pillar1 has constructed survivor candidate but not all quantitative gates closed"
        )
        return "HOLD_EXACT_OPEN_GAP", 0

    if (
        audited_m0 == audited_tot
        and audited_m1 == audited_tot
        and novel_gaps_open is True
        and p1.get("non_cc_mus_verified_all_audited") is True
    ):
        return "SCOPED_OBSTRUCTION", 0

    reasons.append("pillar1 did not close all audited cells in Mode 0 and Mode 1")
    return "HOLD_EXACT_OPEN_GAP", 0


def _evaluate_pillar2(
    p2: dict[str, Any], gate: dict[str, Any], reasons: list[str]
) -> tuple[str, int]:
    th = gate["thresholds"]

    if p2.get("three_loop_five_coupling_used") is not True:
        reasons.append("pillar2.three_loop_five_coupling_used must be True")
        return "HOLD_EXACT_OPEN_GAP", 0

    b_err = p2.get("buttazzo_benchmark_max_abs_err")
    w_err = p2.get("w29l_mh_zero_lambda_abs_err_gev")
    if not _is_finite_number(b_err) or float(b_err) > float(
        th["pillar2_buttazzo_max_abs_err"]
    ):
        reasons.append("pillar2 Buttazzo benchmark error exceeds threshold")
        return "HOLD_EXACT_OPEN_GAP", 0
    if not _is_finite_number(w_err) or float(w_err) > float(
        th["pillar2_w29l_mh_max_abs_err_gev"]
    ):
        reasons.append("pillar2 W29-L Higgs mass benchmark error exceeds threshold")
        return "HOLD_EXACT_OPEN_GAP", 0

    regimes = p2.get("local_regime_verdicts")
    if not isinstance(regimes, dict):
        reasons.append("pillar2.local_regime_verdicts must be a dict")
        return "HOLD_EXACT_OPEN_GAP", 0

    constructed = p2.get("constructed_survivor_count", 0)
    if not isinstance(constructed, int) or isinstance(constructed, bool) or constructed < 0:
        reasons.append("pillar2.constructed_survivor_count must be a non-negative integer")
        return "HOLD_EXACT_OPEN_GAP", 0

    if constructed >= 1:
        if p2.get("constructed_survivor_all_gates_closed") is True:
            return "SURVIVOR", constructed
        reasons.append(
            "pillar2 has constructed survivor candidate but not all quantitative gates closed"
        )
        return "HOLD_EXACT_OPEN_GAP", 0

    req_regimes = th["pillar2_required_local_regimes"]
    missing = [r for r in req_regimes if r not in regimes]
    if missing:
        reasons.append(f"pillar2 missing local regimes: {missing}")
        return "HOLD_EXACT_OPEN_GAP", 0

    if all(regimes[r] == "SCOPED_OBSTRUCTION" for r in req_regimes) and (
        p2.get("nonlocal_lorentzian_unimodular_status") == "HOLD_EXACT_OPEN_GAP"
    ):
        return "SCOPED_OBSTRUCTION", 0

    reasons.append("pillar2 local unimodular AS regimes not uniformly obstructed")
    return "HOLD_EXACT_OPEN_GAP", 0


def _evaluate_pillar3(
    p3: dict[str, Any], gate: dict[str, Any], reasons: list[str]
) -> str:
    th = gate["thresholds"]
    sub = p3.get("subaudit_verdicts")
    if not isinstance(sub, dict):
        reasons.append("pillar3.subaudit_verdicts must be a dict")
        return "HOLD_EXACT_OPEN_GAP"

    req = th["pillar3_required_subaudits"]
    missing = [k for k in req if k not in sub]
    if missing:
        reasons.append(f"pillar3 missing subaudits: {missing}")
        return "HOLD_EXACT_OPEN_GAP"

    if p3.get("wave25_floor_anchored") is not True:
        reasons.append("pillar3.wave25_floor_anchored must be True")
        return "HOLD_EXACT_OPEN_GAP"

    if p3.get("link1_full_pass_granted") is True:
        if p3.get("link1_full_pass_strictly_proved") is True:
            return "SURVIVOR"
        reasons.append("pillar3 cannot claim link1_full_pass_granted without strict proof")
        return "HOLD_EXACT_OPEN_GAP"

    if all(sub[k] == "SCOPED_OBSTRUCTION" for k in req):
        return "SCOPED_OBSTRUCTION"

    reasons.append("pillar3 subaudits not uniformly closed")
    return "HOLD_EXACT_OPEN_GAP"


def evaluate_verdict(
    payload: dict[str, Any], gate: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Deterministically evaluate the Wave 31 W31-AB verdict from structured evidence."""
    active_gate = gate if gate is not None else load_design_gate()
    reasons: list[str] = []

    gov = payload.get("governance", {})
    ver = payload.get("verification", {})
    p1 = payload.get("pillar1", {})
    p2 = payload.get("pillar2", {})
    p3 = payload.get("pillar3", {})
    p4 = payload.get("pillar4", {})

    gov_ok = _check_governance(gov, reasons)
    ver_ok = _check_verification(ver, active_gate, reasons)
    p1_status, p1_surv = _evaluate_pillar1(p1, active_gate, reasons)
    p2_status, p2_surv = _evaluate_pillar2(p2, active_gate, reasons)
    p3_status = _evaluate_pillar3(p3, active_gate, reasons)

    rows = p4.get("decision_matrix_row_count")
    min_rows = int(active_gate["thresholds"]["pillar4_min_decision_matrix_rows"])
    p4_ok = isinstance(rows, int) and not isinstance(rows, bool) and rows >= min_rows
    if not p4_ok:
        reasons.append(
            f"pillar4.decision_matrix_row_count must be >= {min_rows}"
        )

    if not (gov_ok and ver_ok and p4_ok):
        verdict = VERDICT_HOLD
    elif (p1_surv >= 1 and p1_status == "SURVIVOR") or (
        p2_surv >= 1 and p2_status == "SURVIVOR" and p3_status == "SURVIVOR"
    ):
        if (
            p4.get("all_links_1_to_4_strictly_closed") is True
            and p4.get("gate_5_strictly_closed") is True
        ):
            verdict = VERDICT_SURVIVOR
        else:
            reasons.append(
                "survivor candidate does not close all Links 1-4 and Gate 5"
            )
            verdict = VERDICT_HOLD
    elif (
        p1_status == "SCOPED_OBSTRUCTION"
        and p2_status == "SCOPED_OBSTRUCTION"
        and p3_status == "SCOPED_OBSTRUCTION"
    ):
        verdict = VERDICT_SCOPED_OBSTRUCTION
    else:
        verdict = VERDICT_HOLD

    is_survivor = verdict == VERDICT_SURVIVOR
    return {
        "verdict": verdict,
        "pillar_statuses": {
            "pillar1_sequestered_z3_milp": p1_status,
            "pillar2_unimodular_as_3loop_sm": p2_status,
            "pillar3_link1_curvature_audit": p3_status,
            "pillar4_decision_matrix_complete": p4_ok,
        },
        "governance_passed": gov_ok,
        "verification_passed": ver_ok,
        "fabricated_proxy_spectrum_used": False if gov_ok else bool(
            gov.get("fabricated_proxy_spectrum_used", True)
        ),
        "link3_full_pass_claimed": is_survivor,
        "link4_day0_pass_claimed": is_survivor,
        "gate_5_credit": "CLOSED" if is_survivor else "OPEN",
        "reasons": reasons,
    }
