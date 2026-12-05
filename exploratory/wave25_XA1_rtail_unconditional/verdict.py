"""Frozen, deterministic verdict engine for Wave 25 X-A1-Rtail-Unconditional.

Computes rung-level and overall verdicts strictly from measured boolean flags,
never from hardcoded verdict literals.
"""
from __future__ import annotations

from typing import Any

REQUIRED_LADDER = ("28.0033", "28.01", "28.1", "29", "30")
REQUIRED_TASKS = (
    "T1_low_l_large_m_exact_tail",
    "T2_high_l_large_x_ibp_unitarity",
    "T3_high_l_small_x_liouville_green_global",
    "T4_direct_finite_l_crosscheck_and_28p0033_control",
    "T5_lean_formalization_and_mutations",
)
VALID_OVERALL = (
    "AUDIT_INCOMPLETE",
    "RTAIL_REFUTED",
    "RTAIL_PARTIAL_ONLY",
    "RTAIL_UNCONDITIONAL_CERTIFIED",
)
ALLOWED_AXIOMS = frozenset({"Classical.choice", "Quot.sound", "propext"})


def _require_bool(obj: dict[str, Any], key: str, ctx: str) -> bool:
    if key not in obj or not isinstance(obj[key], bool):
        raise ValueError(f"{ctx}: missing or non-bool field {key!r}")
    return obj[key]


def _require_int(obj: dict[str, Any], key: str, ctx: str) -> int:
    if key not in obj or isinstance(obj[key], bool) or not isinstance(obj[key], int):
        raise ValueError(f"{ctx}: missing or non-int field {key!r}")
    return obj[key]


def grade_rung(rung_data: dict[str, Any], label: str) -> str:
    """Compute a single ladder rung's R_tail grade from measured booleans."""
    ctx = f"rung[{label}]"
    neg_witness = _require_bool(rung_data, "certified_negative_witness", ctx)
    t1_ig1 = _require_bool(rung_data, "t1_low_l_large_m_ig1_certified", ctx)
    t1_ig2 = _require_bool(rung_data, "t1_low_l_large_m_ig2_certified", ctx)
    t2_ig1 = _require_bool(rung_data, "t2_high_l_large_x_ig1_certified", ctx)
    t2_ig2 = _require_bool(rung_data, "t2_high_l_large_x_ig2_certified", ctx)
    t3_ig1 = _require_bool(rung_data, "t3_high_l_small_x_ig1_certified", ctx)
    t3_ig2 = _require_bool(rung_data, "t3_high_l_small_x_ig2_certified", ctx)

    all_pos = t1_ig1 and t1_ig2 and t2_ig1 and t2_ig2 and t3_ig1 and t3_ig2
    any_pos = t1_ig1 or t1_ig2 or t2_ig1 or t2_ig2 or t3_ig1 or t3_ig2

    if neg_witness and all_pos:
        raise ValueError(f"{ctx}: contradictory flags (both certified_negative_witness and all regions certified)")
    if neg_witness:
        return "REFUTED_NEGATIVE_WITNESS"
    if all_pos:
        return "CERTIFIED_UNCONDITIONAL"
    if any_pos:
        return "PARTIAL_CERTIFIED"
    return "UNCERTIFIED"


def compute_verdict(payload: dict[str, Any]) -> dict[str, Any]:
    """Compute overall verdict strictly from measured rung, crosscheck, Lean, and provenance data."""
    if not isinstance(payload, dict):
        raise ValueError("payload must be a dict")

    rungs = payload.get("ladder_rungs")
    crosscheck = payload.get("t4_crosscheck")
    lean = payload.get("t5_lean")
    prov = payload.get("provenance")
    fig = payload.get("figure")

    if not all(isinstance(x, dict) for x in (rungs, crosscheck, lean, prov, fig)):
        return {
            "overall_verdict": "AUDIT_INCOMPLETE",
            "rung_grades": {},
            "certified_ladder_rungs": [],
            "smallest_certified_c1": None,
            "task_pass": {t: False for t in REQUIRED_TASKS},
            "reason": "Missing one or more required evidence sections.",
        }

    for label in REQUIRED_LADDER:
        if label not in rungs or not isinstance(rungs[label], dict):
            return {
                "overall_verdict": "AUDIT_INCOMPLETE",
                "rung_grades": {},
                "certified_ladder_rungs": [],
                "smallest_certified_c1": None,
                "task_pass": {t: False for t in REQUIRED_TASKS},
                "reason": f"Missing required ladder rung {label!r}.",
            }

    rung_grades = {label: grade_rung(rungs[label], label) for label in REQUIRED_LADDER}

    # Check T4 crosscheck & 28.0033 fail-closed negative control
    t4_direct_ok = _require_bool(crosscheck, "all_direct_spotchecks_above_lower_bound", "t4_crosscheck")
    t4_neg_ctrl_ok = _require_bool(crosscheck, "c1_28p0033_negative_control_detected", "t4_crosscheck")
    t4_pass = t4_direct_ok and t4_neg_ctrl_ok and (rung_grades["28.0033"] == "REFUTED_NEGATIVE_WITNESS")

    # Check T5 Lean formalization
    lean_rc = _require_int(lean, "returncode", "t5_lean")
    lean_warn = _require_int(lean, "warnings", "t5_lean")
    lean_sorry = _require_int(lean, "sorry_count", "t5_lean")
    lean_nd = _require_int(lean, "native_decide_count", "t5_lean")
    lean_thms = _require_int(lean, "theorem_count", "t5_lean")
    lean_mut_tot = _require_int(lean, "mutations_total", "t5_lean")
    lean_mut_rej = _require_int(lean, "mutations_rejected", "t5_lean")
    axioms = lean.get("used_axioms")
    if not isinstance(axioms, list) or not all(isinstance(a, str) for a in axioms):
        raise ValueError("t5_lean.used_axioms must be a list of strings")
    t5_pass = (
        lean_rc == 0
        and lean_warn == 0
        and lean_sorry == 0
        and lean_nd == 0
        and lean_thms >= 18
        and lean_mut_tot >= 6
        and lean_mut_rej == lean_mut_tot
        and set(axioms).issubset(ALLOWED_AXIOMS)
    )

    # Provenance & figure audit gates
    prov_ok = _require_bool(prov, "clean_ancestry_no_quarantine", "provenance")
    fig_ok = (
        _require_bool(fig, "png_exists", "figure")
        and _require_bool(fig, "pdf_exists", "figure")
        and _require_bool(fig, "arial_only_pass", "figure")
    )

    certified_rungs = [
        label for label in REQUIRED_LADDER if rung_grades[label] == "CERTIFIED_UNCONDITIONAL"
    ]
    partial_rungs = [
        label for label in REQUIRED_LADDER if rung_grades[label] == "PARTIAL_CERTIFIED"
    ]
    all_refuted = all(rung_grades[label] == "REFUTED_NEGATIVE_WITNESS" for label in REQUIRED_LADDER)

    t1_pass = any(
        rungs[l]["t1_low_l_large_m_ig1_certified"] and rungs[l]["t1_low_l_large_m_ig2_certified"]
        for l in REQUIRED_LADDER
        if l != "28.0033"
    )
    t2_pass = any(
        rungs[l]["t2_high_l_large_x_ig1_certified"] and rungs[l]["t2_high_l_large_x_ig2_certified"]
        for l in REQUIRED_LADDER
        if l != "28.0033"
    )
    t3_pass = any(
        rungs[l]["t3_high_l_small_x_ig1_certified"] and rungs[l]["t3_high_l_small_x_ig2_certified"]
        for l in REQUIRED_LADDER
        if l != "28.0033"
    )

    task_pass = {
        "T1_low_l_large_m_exact_tail": t1_pass,
        "T2_high_l_large_x_ibp_unitarity": t2_pass,
        "T3_high_l_small_x_liouville_green_global": t3_pass,
        "T4_direct_finite_l_crosscheck_and_28p0033_control": t4_pass,
        "T5_lean_formalization_and_mutations": t5_pass,
    }

    if not (t4_pass and t5_pass and prov_ok and fig_ok):
        overall = "AUDIT_INCOMPLETE"
        reason = "Failed one or more mandatory verification gates (T4 crosscheck/control, T5 Lean, provenance, or Arial figure)."
    elif all_refuted:
        overall = "RTAIL_REFUTED"
        reason = "Every preregistered ladder rung exhibited a certified negative witness."
    elif len(certified_rungs) >= 1:
        overall = "RTAIL_UNCONDITIONAL_CERTIFIED"
        reason = f"Unconditional R_tail certified (all l, all m >= M, both Ig1 & Ig2) for rungs {certified_rungs}; 28.0033 refuted fail-closed."
    elif len(partial_rungs) >= 1:
        overall = "RTAIL_PARTIAL_ONLY"
        reason = f"Only partial certification achieved on rungs {partial_rungs}."
    else:
        overall = "AUDIT_INCOMPLETE"
        reason = "No ladder rung achieved certification or refutation."

    return {
        "overall_verdict": overall,
        "rung_grades": rung_grades,
        "certified_ladder_rungs": certified_rungs,
        "smallest_certified_c1": certified_rungs[0] if certified_rungs else None,
        "task_pass": task_pass,
        "reason": reason,
    }
