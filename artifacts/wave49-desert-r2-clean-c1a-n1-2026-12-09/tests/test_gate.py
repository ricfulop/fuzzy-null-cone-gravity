from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import agrees, coverage, evaluate, flow_pass, keyed


def test_missing_and_secondary_cannot_certify():
    result = evaluate({"N2": {"stable": True}, "full_2loop_consistent_rges": True})
    assert result["verdict"] == "C1A_N1_DESERT_NOT_ESTABLISHED"
    assert "phi_cross_quartic" in result["missing_two_loop_sectors"]


def test_grid_rejects_duplicate_missing_and_altered_coordinates():
    expected = {(1,), (2,)}
    assert keyed([{"i": 1}, {"i": 2}], ("i",), expected)
    for bad in ([1], [1, 1, 2], [1, 3]):
        assert not keyed([{"i": i} for i in bad], ("i",), expected)


def test_coverage_requires_nontrivial_independent_coefficient_and_operators():
    row = dict(sector="gauge", operators_expected=["b"], operators_implemented=["b"],
               measured_coefficients=[4.1], reference_coefficients=[4.1])
    assert not coverage([row], ["gauge"])
    for change in ({"operators_implemented": []}, {"reference_coefficients": [0]},
                   {"measured_coefficients": [4.0]}, {"measured_coefficients": [float("nan")]}):
        assert coverage([row | change], ["gauge"]) == ["gauge"]


def test_flow_pass_checks_both_floors_ceiling_endpoint_and_nonfinite():
    row = dict(mu=1.2e16, proton_floor=1.0e16, ceiling=4e16, mismatch=0.0,
               lambda_min=0.01, max_q=1.0, end_scale=2e18, planck=2e18)
    assert flow_pass(row)
    for change in ({"mu": 1.10e16}, {"proton_floor": 1.3e16}, {"mu": 4.01e16},
                   {"end_scale": 1e18}, {"max_q": 13}, {"lambda_min": -0.01},
                   {"mismatch": float("nan")}):
        assert not flow_pass(row | change)
    assert not agrees(float("inf"), float("inf"), 1e-6)
