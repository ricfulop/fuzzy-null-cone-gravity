"""Reachability and mutation tests for frozen Lane D3 verdict.py v2 (Errata 33 & 51)."""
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
        "su3_real_invariance_obstruction": "CERTIFIED",
        "su4_mobility_and_starts": "PASS",
        "su4_cauchy_ward": "PASS",
        "su4_flow_stability": "PASS",
        "su4_phase_improvement": "IMPROVED",
        "su4_jacobian_phase": "PASS",
        "su4_efficiency_vs_reweight": "PASS",
        "su4_dgx_cost_feasibility": "PASS",
    }


def test_design_gate_strict_rfc8259_and_verdict_classes():
    def reject_constant(value):
        raise ValueError(f"Non-RFC8259 constant: {value}")

    gate = json.loads((ROOT / "design_gate.json").read_text(), parse_constant=reject_constant)
    assert gate["schema_version"] == "wave25-d3-v2"
    assert gate["verdict_classes"] == ["HF-GO", "HF-HOLD", "HF-STOP", "HF-INCOMPLETE"]
    assert gate["method_guardrails"]["complex_langevin_allowed"] is False
    assert gate["method_guardrails"]["linear_contour_allowed"] is False
    assert gate["method_guardrails"]["remote_spend_usd"] == 0.0


def test_every_verdict_class_is_reachable():
    go_grades = _base_go_grades()
    assert compute_verdict(go_grades) == "HF-GO"

    assert compute_verdict(dict(go_grades, su4_phase_improvement="NEUTRAL")) == "HF-HOLD"
    assert compute_verdict(dict(go_grades, su4_efficiency_vs_reweight="FAIL")) == "HF-HOLD"
    assert compute_verdict(dict(go_grades, su4_dgx_cost_feasibility="FAIL")) == "HF-HOLD"
    assert compute_verdict(dict(go_grades, su4_jacobian_phase="FAIL")) == "HF-HOLD"

    assert compute_verdict(dict(go_grades, su4_phase_improvement="DEGRADED")) == "HF-STOP"
    assert compute_verdict(dict(go_grades, su4_flow_stability="FAIL")) == "HF-STOP"

    assert compute_verdict(dict(go_grades, su2_zero_bias_control="FAIL")) == "HF-INCOMPLETE"
    assert compute_verdict(dict(go_grades, su3_real_invariance_obstruction="FAIL")) == "HF-INCOMPLETE"


@pytest.mark.parametrize(
    "qual_key",
    [
        "kernel_cross_check",
        "jacobian_fd_check",
        "negative_controls",
        "su2_zero_bias_control",
        "su3_real_invariance_obstruction",
        "su4_mobility_and_starts",
        "su4_cauchy_ward",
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
    g2["su4_phase_improvement"] = "PASS"
    with pytest.raises(ValueError, match="Invalid grade"):
        compute_verdict(g2)

    assert set(REQUIRED_KEYS) == set(ALLOWED_GRADES.keys())
