"""Frozen pure grade-driven verdict reducer for Wave 25 Lane D3 (v2, AMD-01).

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
    "su3_real_invariance_obstruction",
    "su4_mobility_and_starts",
    "su4_cauchy_ward",
    "su4_flow_stability",
    "su4_phase_improvement",
    "su4_jacobian_phase",
    "su4_efficiency_vs_reweight",
    "su4_dgx_cost_feasibility",
)

ALLOWED_GRADES = {
    "kernel_cross_check": {"PASS", "FAIL"},
    "jacobian_fd_check": {"PASS", "FAIL"},
    "negative_controls": {"PASS", "FAIL"},
    "su2_zero_bias_control": {"PASS", "FAIL"},
    "su3_real_invariance_obstruction": {"CERTIFIED", "FAIL"},
    "su4_mobility_and_starts": {"PASS", "FAIL"},
    "su4_cauchy_ward": {"PASS", "FAIL"},
    "su4_flow_stability": {"PASS", "FAIL"},
    "su4_phase_improvement": {"IMPROVED", "NEUTRAL", "DEGRADED"},
    "su4_jacobian_phase": {"PASS", "FAIL"},
    "su4_efficiency_vs_reweight": {"PASS", "FAIL"},
    "su4_dgx_cost_feasibility": {"PASS", "FAIL"},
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
    if (
        grades["kernel_cross_check"] != "PASS"
        or grades["jacobian_fd_check"] != "PASS"
        or grades["negative_controls"] != "PASS"
        or grades["su2_zero_bias_control"] != "PASS"
        or grades["su3_real_invariance_obstruction"] != "CERTIFIED"
        or grades["su4_mobility_and_starts"] != "PASS"
        or grades["su4_cauchy_ward"] != "PASS"
    ):
        return "HF-INCOMPLETE"

    # Decisive failure modes: flow instability (trapping/folding) or significant phase degradation.
    if grades["su4_flow_stability"] == "FAIL":
        return "HF-STOP"
    if grades["su4_phase_improvement"] == "DEGRADED":
        return "HF-STOP"

    # Promotion to HF-GO requires significant complex-phase improvement at SU(4),
    # non-collapsing Jacobian phase, acceptable efficiency vs plain reweighting,
    # and feasible DGX Spark FP64 scaling to SU(5).
    if (
        grades["su4_phase_improvement"] == "IMPROVED"
        and grades["su4_jacobian_phase"] == "PASS"
        and grades["su4_efficiency_vs_reweight"] == "PASS"
        and grades["su4_dgx_cost_feasibility"] == "PASS"
    ):
        return "HF-GO"

    # Controls pass cleanly and flow is valid, but net gain or O(D^4) Jacobian scaling
    # does not beat direct reweighting / LLR density-of-states without cheaper Jacobian estimators.
    return "HF-HOLD"
