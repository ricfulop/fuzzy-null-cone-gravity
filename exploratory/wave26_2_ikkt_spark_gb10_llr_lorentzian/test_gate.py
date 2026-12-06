"""Reachability and live evidence mutations for the frozen gate."""
import pytest

from verdict import evaluate


def passing_evidence():
    return {
        "gpu": {
            "cuda_completed": True, "sizes": [3, 4, 5, 6, 8],
            "fixed_case_counts": {"4": 9, "5": 5}, "fp64_max_scaled_residual": 1e-13,
        },
        "refinement": {
            start: {"trajectories": 24, "jump_fractions": {"1": 0.067, "2": 0.01, "4": 0.002}}
            for start in ("spread", "near-commuting")
        },
        "density": {
            str(n): {
                "replicas": 4, "held_out": True, "mixing_pass": True,
                "reference_z": 1.2, "efficiency_gain": 1.1,
            }
            for n in (4, 5)
        },
        "lorentzian": {
            "sizes": [4, 5], "signed_pfaffian": True, "bosonic_control": True,
            "two_regulators": True, "max_control_residual": 1e-11, "min_weight_snr": 3,
        },
    }


def test_reachability_and_scope():
    result = evaluate(passing_evidence())
    assert result["grade"] == "FINITE-PILOT-PASS"
    assert result["link2_full_pass_granted"] is False
    assert evaluate({})["grade"] == "HOLD"


@pytest.mark.parametrize(("path", "value"), [
    (("gpu", "cuda_completed"), False),
    (("gpu", "fp64_max_scaled_residual"), 1.001e-12),
    (("refinement", "spread", "jump_fractions", "2"), 0.0101),
    (("refinement", "near-commuting", "trajectories"), 23),
    (("density", "4", "held_out"), False),
    (("density", "5", "efficiency_gain"), 0.999),
    (("lorentzian", "max_control_residual"), float("nan")),
    (("lorentzian", "min_weight_snr"), 2.99),
])
def test_live_grade_flip(path, value):
    evidence = passing_evidence()
    entry = evidence
    for key in path[:-1]:
        entry = entry[key]
    entry[path[-1]] = value
    assert evaluate(evidence)["grade"] == "HOLD"
