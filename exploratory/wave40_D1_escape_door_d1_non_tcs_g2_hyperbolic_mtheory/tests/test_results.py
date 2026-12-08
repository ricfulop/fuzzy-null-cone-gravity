"""Regression tests for the scoped scientific boundaries."""

import math

from calculate import calculate


def test_compactness_cannot_be_inferred_from_diagnostics():
    result = calculate()
    assert result["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert result["gate5_credit"] == "OPEN"
    assert result["fabricated_proxy_spectrum_used"] is False
    assert result["hyperbolic"]["physical_plane_projected_region"] is None
    assert result["topology"]["associative_count_lower_bound_from_b3"] is None


def test_joyce_fixed_tori_and_betti_count():
    t = calculate()["topology"]
    assert t["invariant_betti"] == [1,0,0,7,7,0,0,1]
    assert (t["singular_tori"],t["resolved_b2"],t["resolved_b3"]) == (12,12,43)
    assert len(t["mixed_resolution_betti"]) == 9
    assert min(r["b3"] for r in t["mixed_resolution_betti"]) == 39


def test_hyperbolic_region_conditional_nonempty_point():
    h = calculate()["hyperbolic"]
    sample = h["at_r5"]
    assert 0 < 1e-35 < sample["vw_max_GUT"] < sample["vw_max_EW"] < 1 < sample["vw_max_KK"]
    assert sample["vw_max_GUT"] < sample["vw_min_regular_product_cap"] < sample["vw_max_EW"]
    assert h["regular_cap_diagnostic"]["cap_floor_to_GUT_ceiling_ratio_at_r5"] > 10_000
    assert sample["local_R4_over_EH"] < h["R4_trial_tolerance"]
    assert h["per_unit_vw_r_max"]["EW"] < 5 < h["per_unit_vw_r_max"]["Lee"]


def test_thermal_strict_bounds_and_retuning_scaling():
    g = calculate()["g2"]
    assert 0.04317 < g["maximum_dark_fraction_at_BBN"] < 0.0432
    assert math.isclose(g["minimum_width_multiple"],38718.8729554,rel_tol=1e-10)
    assert g["gravity_only_m32_at_dark_cap_min_TeV"] > g["gravity_only_m32_min_TeV"] > 2700
    base, selected = g["rows"][0], g["rows"][4]
    a = selected["common_W_amplitude_multiplier"]
    assert base["max_real_M2_A_after_hypothetical_CC_retune"] > selected["max_real_M2_A_after_hypothetical_CC_retune"]
    assert math.isclose(base["max_Kahler_c_after_hypothetical_CC_retune"],
                        selected["max_Kahler_c_after_hypothetical_CC_retune"]*a*a)
