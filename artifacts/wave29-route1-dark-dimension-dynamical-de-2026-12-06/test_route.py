from fractions import Fraction as Q
import json
from pathlib import Path

import mpmath as mp
import pytest

from physics import bounds, encloses, localized_sm_checks, point_force_tail
from verdict import decide

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def evidence():
    return json.loads((HERE/"results.json").read_text())


def decision(gates, **flags):
    state = dict.fromkeys(("verified_shared_box", "matching_uv", "named_uv_gaps",
                           "interval_empty", "lean_empty"), False)
    return decide(dict.fromkeys(("I1", "I2", "I3", "I4"), gates), **(state | flags))


@pytest.mark.parametrize(("flags", "status"), [
    ({}, "HOLD_EXACT_OPEN_GAP"),
    ({"interval_empty": True}, "HOLD_EXACT_OPEN_GAP"),
    ({"lean_empty": True}, "HOLD_EXACT_OPEN_GAP"),
    ({"interval_empty": True, "lean_empty": True}, "SCOPED_OBSTRUCTION"),
    ({"verified_shared_box": True}, "HOLD_EXACT_OPEN_GAP"),
    ({"verified_shared_box": True, "matching_uv": True}, "PASS"),
    ({"verified_shared_box": True, "named_uv_gaps": True}, "CONDITIONAL_VIABLE"),
])
def test_frozen_outcomes(flags, status):
    assert decision(True, **flags) == status


def test_result_refuses_hypothetical_uv_to_waive_gate():
    assert decision(False, verified_shared_box=True, matching_uv=True) == "HOLD_EXACT_OPEN_GAP"


def test_contradictory_coverage_refuses():
    with pytest.raises(ValueError, match="contradicts"):
        decision(True, verified_shared_box=True, lean_empty=True)


def test_truthy_integer_gate_refuses():
    with pytest.raises(ValueError, match="Boolean"):
        decision(1)


@pytest.mark.parametrize("fraction", [Q(1,3), Q(6,7), Q(0), Q(-1,7), Q("2.435e18")])
def test_outward_decimal(fraction):
    lo, hi = map(Q, bounds(encloses(fraction, fraction)))
    assert lo <= fraction <= hi


def test_force_tail_at_circle_crossing():
    measured = point_force_tail(1, 30)[0]
    assert measured == pytest.approx(0.3799, abs=3e-4)


def test_lattice_tail_sanity():
    assert point_force_tail(2, 9)[0] > point_force_tail(1, 9)[0]
    assert point_force_tail(2, 9)[1] >= point_force_tail(2, 9)[0]


def test_sm_chiral_assignment_and_normalization():
    checks = localized_sm_checks()
    assert set(checks["SM_anomalies_per_generation"].values()) == {"0"}
    assert checks["generations_assigned_to_boundary"] == 3
    assert Q(checks["SU5_embedding_kY"]) == Q(5,3)
    assert checks["chiral_index_derived_from_geometry"] is False


def test_report_discriminates_casimir_and_force_eta(evidence):
    for row in evidence["dd_boxes"]:
        c_lo, c_hi = map(Q, row["casimir_Ceff_5pct"])
        l_lo, l_hi = map(Q, row["lambda_dd_5pct"])
        assert c_lo <= l_lo**4 <= l_hi**4 <= c_hi
        assert Q(row["alpha_yukawa_spin2"]) == Q(8*row["n"], 3)
        assert row["gravity_full_spectrum"] == "TEMPLATE_CHECK_REQUIRED"


def test_subclass_results_do_not_give_global_verdict(evidence):
    assert all(evidence["subclass_exclusions"].values())
    assert not any(evidence["gate_clearance"].values())
    assert evidence["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_LCDM_control_on_pinned_likelihood(evidence):
    lcdm = evidence["cosmology"]["rows"][0]
    assert (lcdm["w0"], lcdm["wa"]) == (-1, 0)
    for key, factor in lcdm["factors"].items():
        assert factor["inside_CPL"]
        assert factor["delta_chi2_CPL"] == pytest.approx(
            evidence["cosmology"]["pinned_lcdm_delta_chi2"][key], abs=1e-7)
        assert factor["whitened_trajectory_vs_CPL_at_profile"] < 1e-8


def test_n2_and_n1_are_both_replayed(evidence):
    assert {row["n"] for row in evidence["dd_boxes"]} == {1, 2}
    assert {row["family"] for row in evidence["cosmology"]["rows"]} == {
        "exponential", "radion_taylor", "casimir_runaway"}
    assert len(evidence["cosmology"]["rows"]) == 98
    assert mp.iv.dps == 45
