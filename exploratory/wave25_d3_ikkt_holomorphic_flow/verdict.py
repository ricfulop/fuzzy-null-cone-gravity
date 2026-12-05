"""Frozen pure grade-driven verdict reducer for Wave 25 Lane D3.

No hardcoded verdict literals; every verdict class (HF-GO, HF-HOLD, HF-STOP,
HF-INCOMPLETE) is computed strictly from per-item grades and verified reachable
in test_verdict.py (Errata 33 and 51).
"""
from __future__ import annotations

REQUIRED_KEYS = (
    "kernel_cross_check",
    "jacobian_fd_check",
    "negative_controls",
    "su2_zero_bias_control",
    "su3_mobility_and_starts",
    "su3_cauchy_ward",
    "su3_flow_stability",
    "su3_phase_improvement",
    "su3_jacobian_phase",
    "su3_efficiency_vs_reweight",
    "su4_cost_feasibility",
)

ALLOWED_GRADES = {
    "kernel_cross_check": {"PASS", "FAIL"},
    "jacobian_fd_check": {"PASS", "FAIL"},
    "negative_controls": {"PASS", "FAIL"},
    "su2_zero_bias_control": {"PASS", "FAIL"},
    "su3_mobility_and_starts": {"PASS", "FAIL"},
    "su3_cauchy_ward": {"PASS", "FAIL"},
    "su3_flow_stability": {"PASS", "FAIL"},
    "su3_phase_improvement": {"IMPROVED", "NEUTRAL", "DEGRADED"},
    "su3_jacobian_phase": {"PASS", "FAIL"},
    "su3_efficiency_vs_reweight": {"PASS", "FAIL"},
    "su4_cost_feasibility": {"PASS", "FAIL"},
}


def compute_verdict(grades: dict[str, str]) -> str:
    """Reduce per-item grades to one of HF-GO, HF-HOLD, HF-STOP, HF-INCOMPLETE."""
    missing = [k for k in REQUIRED_KEYS if k not in grades]
    if missing:
        raise ValueError(f"Missing required grade keys: {missing}")
    for key in REQUIRED_KEYS:
        val = grades[key]
        if val not in ALLOWED_GRADES[key]:
            raise ValueError(f"Invalid grade {val!r} for {key!r}")

    # Qualification & control checks must pass before any scientific verdict.
    qualification_keys = (
        "kernel_cross_check",
        "jacobian_fd_check",
        "negative_controls",
        "su2_zero_bias_control",
        "su3_mobility_and_starts",
        "su3_cauchy_ward",
    )
    if any(grades[k] != "PASS" for k in qualification_keys):
        return "HF-INCOMPLETE"

    # Decisive failure modes: flow instability (trapping/folding) or significant phase degradation.
    if grades["su3_flow_stability"] == "FAIL":
        return "HF-STOP"
    if grades["su3_phase_improvement"] == "DEGRADED":
        return "HF-STOP"

    # Promotion to HF-GO requires significant phase improvement, non-collapsing Jacobian phase,
    # acceptable efficiency ratio, and feasible N=4->5 GPU cost scaling.
    if (
        grades["su3_phase_improvement"] == "IMPROVED"
        and grades["su3_jacobian_phase"] == "PASS"
        and grades["su3_efficiency_vs_reweight"] == "PASS"
        and grades["su4_cost_feasibility"] == "PASS"
    ):
        return "HF-GO"

    # Otherwise controls pass cleanly and flow is valid, but net gain or scaling is insufficient
    # to displace direct reweighting / LLR density-of-states without cheaper Jacobian estimators.
    return "HF-HOLD"
