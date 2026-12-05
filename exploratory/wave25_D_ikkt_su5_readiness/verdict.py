"""Frozen verdict reducer for Wave 25 Lane D-SU5 (massless IKKT SU(5) readiness & Holomorphic Flow).

All top-level and sub-track verdicts are computed strictly from per-item grades,
never hard-coded (Erratum 33 reachability rule & Erratum 51 grade-driven verdict rule).
"""
from __future__ import annotations

from typing import Dict, Any

REQUIRED_SU5_KEYS = (
    "kernel_cross_check",
    "negative_fermion",
    "negative_truncation",
    "calibration_su2_su3",
    "su5_mobility",
    "su5_phase_snr",
    "su5_ward",
    "su5_start_agreement",
    "su5_block_stability",
    "su5_cutoff_stability",
)

REQUIRED_HOLOFLOW_KEYS = (
    "holoflow_exact_control",
    "holoflow_n3_cauchy_stability",
    "holoflow_n3_phase_gain",
    "holoflow_n5_cost_viable",
)

VALID_ITEM_GRADES = {"PASS", "MARGINAL", "FAIL", "INCOMPLETE", "OPEN"}


def _check_grades(grades: Dict[str, str], required: tuple[str, ...]) -> None:
    missing = [k for k in required if k not in grades]
    if missing:
        raise ValueError(f"Missing required grade keys: {missing}")
    bad = {k: grades[k] for k in required if grades[k] not in VALID_ITEM_GRADES}
    if bad:
        raise ValueError(f"Invalid item grade values: {bad}")


def reduce_su5_verdict(grades: Dict[str, str]) -> str:
    """Compute top-level SU(5) readiness verdict strictly from frozen per-item grades."""
    _check_grades(grades, REQUIRED_SU5_KEYS)

    # 1. Kernel or negative-control or small-N calibration failure is an immediate kernel fail.
    kernel_keys = ("kernel_cross_check", "negative_fermion", "negative_truncation", "calibration_su2_su3")
    if any(grades[k] == "FAIL" for k in kernel_keys):
        return "SU5-KERNEL-FAIL"
    if any(grades[k] in ("INCOMPLETE", "OPEN") for k in kernel_keys):
        return "SU5-INCOMPLETE"

    # 2. Decisive direct SU(5) failure after qualified mobility:
    #    either phase SNR < 2.0 (FAIL) or independent starts diverge after mobility (FAIL).
    if grades["su5_mobility"] == "PASS":
        if grades["su5_phase_snr"] == "FAIL" or grades["su5_start_agreement"] == "FAIL":
            return "SU5-SIGN-DECAY-SWITCH-TO-SOLVER"

    # 3. Missing mobility or failed/incomplete Ward prevents qualification.
    if grades["su5_mobility"] != "PASS" or grades["su5_ward"] != "PASS":
        return "SU5-INCOMPLETE"

    # 4. Remaining required items must not be INCOMPLETE/OPEN for a GO or MARGINAL verdict.
    post_mobility = ("su5_phase_snr", "su5_start_agreement", "su5_block_stability", "su5_cutoff_stability")
    if any(grades[k] in ("INCOMPLETE", "OPEN") for k in post_mobility):
        return "SU5-INCOMPLETE"

    # 5. All PASS -> SU5-REWEIGHT-GO.
    if all(grades[k] == "PASS" for k in post_mobility):
        return "SU5-REWEIGHT-GO"

    # 6. Marginal phase SNR (2 <= SNR < 5) or a single secondary robustness failure/marginal.
    secondary_issues = sum(
        1 for k in ("su5_block_stability", "su5_cutoff_stability") if grades[k] != "PASS"
    )
    if grades["su5_start_agreement"] == "PASS" and grades["su5_phase_snr"] in ("PASS", "MARGINAL"):
        if secondary_issues <= 1:
            return "SU5-REWEIGHT-MARGINAL-PREP-SOLVER"

    # Multiple robustness failures without decisive sign-decay kill -> INCOMPLETE.
    return "SU5-INCOMPLETE"


def reduce_holoflow_verdict(grades: Dict[str, str]) -> str:
    """Compute Holomorphic Gradient Flow preflight verdict strictly from per-item grades."""
    _check_grades(grades, REQUIRED_HOLOFLOW_KEYS)

    if grades["holoflow_exact_control"] != "PASS":
        return "HOLOFLOW-FAIL"

    if grades["holoflow_n3_cauchy_stability"] != "PASS" or grades["holoflow_n3_phase_gain"] == "FAIL":
        return "HOLOFLOW-STOKES-OR-PHASE-BLOCKED"

    if grades["holoflow_n5_cost_viable"] != "PASS":
        return "HOLOFLOW-COST-LIMITED"

    if grades["holoflow_n3_phase_gain"] == "PASS":
        return "HOLOFLOW-VIABLE-PREFLIGHT"

    return "HOLOFLOW-STOKES-OR-PHASE-BLOCKED"


def reduce_all(grades: Dict[str, str]) -> Dict[str, Any]:
    """Return both computed verdicts and per-link status summary."""
    su5_v = reduce_su5_verdict(grades)
    hf_v = reduce_holoflow_verdict(grades)
    return {
        "su5_verdict": su5_v,
        "holoflow_verdict": hf_v,
        "core_link2_status": "PARTIAL",
        "gate4_status": "OPEN",
        "dgx_spark_ready_for_gate_i_review": (
            su5_v in ("SU5-REWEIGHT-GO", "SU5-REWEIGHT-MARGINAL-PREP-SOLVER", "SU5-SIGN-DECAY-SWITCH-TO-SOLVER")
            and hf_v != "HOLOFLOW-FAIL"
        ),
    }
