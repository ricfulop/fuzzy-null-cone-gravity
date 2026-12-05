"""Reachability and mutation tests for frozen Lane D3 verdict.py (Errata 33 & 51)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from verdict import ALLOWED_GRADES, REQUIRED_KEYS, compute_verdict

ROOT = Path(__file__).resolve().parent


def _base_go_grades() -> dict[str, str]:
    return {
        "kernel_cross_check": "PASS",
        "jacobian_fd_check": "PASS",
        "negative_controls": "PASS",
        "su2_zero_bias_control": "PASS",
        "su3_mobility_and_starts": "PASS",
        "su3_cauchy_ward": "PASS",
        "su3_flow_stability": "PASS",
        "su3_phase_improvement": "IMPROVED",
        "su3_jacobian_phase": "PASS",
        "su3_efficiency_vs_reweight": "PASS",
        "su4_cost_feasibility": "PASS",
    }


def test_design_gate_strict_rfc8259_and_verdict_classes():
    def reject_constant(value):
        raise ValueError(f"Non-RFC8259 constant: {value}")

    gate = json.loads((ROOT / "design_gate.json").read_text(), parse_constant=reject_constant)
    assert gate["verdict_classes"] == ["HF-GO", "HF-HOLD", "HF-STOP", "HF-INCOMPLETE"]
    assert gate["method_guardrails"]["complex_langevin_allowed"] is False
    assert gate["method_guardrails"]["linear_contour_allowed"] is False
    assert gate["method_guardrails"]["remote_spend_usd"] == 0.0


def test_every_verdict_class_is_reachable():
    go_grades = _base_go_grades()
    assert compute_verdict(go_grades) == "HF-GO"

    hold_neutral = dict(go_grades, su3_phase_improvement="NEUTRAL")
    assert compute_verdict(hold_neutral) == "HF-HOLD"

    hold_cost = dict(go_grades, su3_efficiency_vs_reweight="FAIL")
    assert compute_verdict(hold_cost) == "HF-HOLD"

    hold_su4 = dict(go_grades, su4_cost_feasibility="FAIL")
    assert compute_verdict(hold_su4) == "HF-HOLD"

    hold_jac_phase = dict(go_grades, su3_jacobian_phase="FAIL")
    assert compute_verdict(hold_jac_phase) == "HF-HOLD"

    stop_degraded = dict(go_grades, su3_phase_improvement="DEGRADED")
    assert compute_verdict(stop_degraded) == "HF-STOP"

    stop_unstable = dict(go_grades, su3_flow_stability="FAIL")
    assert compute_verdict(stop_unstable) == "HF-STOP"

    incomplete_su2 = dict(go_grades, su2_zero_bias_control="FAIL")
    assert compute_verdict(incomplete_su2) == "HF-INCOMPLETE"


@pytest.mark.parametrize(
    "qual_key",
    [
        "kernel_cross_check",
        "jacobian_fd_check",
        "negative_controls",
        "su2_zero_bias_control",
        "su3_mobility_and_starts",
        "su3_cauchy_ward",
    ],
)
def test_qualification_grade_flip_changes_go_to_incomplete(qual_key: str):
    mutated = _base_go_grades()
    mutated[qual_key] = "FAIL"
    assert compute_verdict(mutated) == "HF-INCOMPLETE"


def test_missing_or_invalid_grade_fails_closed():
    g = _base_go_grades()
    del g[REQUIRED_KEYS[0]]
    with pytest.raises(ValueError, match="Missing"):
        compute_verdict(g)

    g2 = _base_go_grades()
    g2["su3_phase_improvement"] = "PASS"
    with pytest.raises(ValueError, match="Invalid grade"):
        compute_verdict(g2)

    assert set(REQUIRED_KEYS) == set(ALLOWED_GRADES.keys())
