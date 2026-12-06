from fractions import Fraction as Q

import pytest

from control import ball, cumulative_weight, f_components, pole_smearing, verify_endpoint
from verdict import COMMON, grade


@pytest.mark.parametrize("energy, expected", [(1, Q(3)), (2, Q(2)), (4, Q(3, 2)),
                                               (16, Q(9, 8)), (64, Q(33, 32))])
def test_endpoint_and_strict_separation(energy, expected):
    assert verify_endpoint(energy) == expected
    r, y = f_components(energy)
    above = expected + Q(1, 10000)
    assert ball(above*y - above**2*(r*r + y*y)) < 0


def test_continuum_absorption_near_zero():
    assert cumulative_weight(0).is_zero()
    assert 0 < cumulative_weight(Q(1, 10)) < cumulative_weight(1)


@pytest.mark.parametrize("eps", [Q(1, 100), Q(1, 10000), Q(1, 1000000)])
def test_integrable_full_pole_smear(eps):
    result = pole_smearing(2, eps)
    assert Q(result["pole_moment"]) == Q(1, 3)
    assert Q(0) < Q(result["omitted_pole_moment"]) < eps


def test_no_physical_credit_for_control():
    assert grade({"verified_positive_separation_arb": True}, (Q(0), Q(0))) == {
        "L1-OPEN-03": "OPEN", "C4": "HOLD_TRUNCATION_GAP"
    }


@pytest.mark.parametrize("gap", [Q(-1, 100), Q(101, 10000), 0.0])
def test_reject_unusable_brackets(gap):
    flags = dict.fromkeys(COMMON, True) | {"physical_primal_and_dual_bracket": True}
    assert grade(flags, (Q(0), gap))["L1-OPEN-03"] == "OPEN"


def test_bracket_gate_requires_two_valid_endpoints_and_real_bools():
    flags = dict.fromkeys(COMMON, True) | {"physical_primal_and_dual_bracket": True}
    assert grade(flags, (Q(0), Q(1, 100)))["L1-OPEN-03"] == "CLOSED"
    assert grade(flags, (Q(0),))["L1-OPEN-03"] == "OPEN"
    assert grade(flags | {COMMON[0]: 1}, (Q(0), Q(0)))["L1-OPEN-03"] == "OPEN"


def test_c4_requires_pole_evidence_and_rejects_conflict():
    flags = dict.fromkeys(COMMON, True)
    primal = {"verified_small_cubic_primal": True, "pole_free_sub_planckian_window": True}
    dual = {"verified_positive_separation_arb": True,
            "verified_pole_sensitive_no_resonance_exclusion": True}
    assert grade(flags | primal)["C4"] == "NO_RESONANCE_SURVIVES"
    assert grade(flags | dual)["C4"] == "HIGHER_SPIN_FORCED"
    assert grade(flags | dual | {"verified_pole_sensitive_no_resonance_exclusion": False})[
        "C4"] == "HOLD_TRUNCATION_GAP"
    assert grade(flags | primal | dual)["C4"] == "HOLD_TRUNCATION_GAP"
