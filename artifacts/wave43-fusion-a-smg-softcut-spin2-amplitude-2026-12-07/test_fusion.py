"""Regression tests for the exact decisions and interval calculator."""
from fractions import Fraction as Q
import json
from pathlib import Path

from flint import acb, arb, ctx
import pytest

from custody import check_chain, compare, read_pins
from dispersion import (MODELS, band_moments, ball, dispersion_results, inverse,
                        kernel, subtraction_moment)
from optical import mps_diagnostic, optical_dual
from verdict import verdict

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


@pytest.fixture(scope="module")
def interval_results():
    return dispersion_results()


@pytest.mark.parametrize(("flags", "expected"), [
    ((True, True, True, False), "FUSION_GHOST_FREE_ACHIEVED"),
    ((True, False, False, True), "PARTIAL_PROPAGATOR_ONLY"),
    ((False, False, True, False), "PARTIAL_AMPLITUDE_ONLY"),
    ((False, False, False, True), "OBSTRUCTED_EXACT_BOUND"),
])
def test_frozen_verdict(flags, expected):
    keys = ("signed_propagator", "physical_propagator", "physical_amplitude", "exact_obstruction")
    assert verdict(**dict(zip(keys, flags, strict=True))) == expected


def test_no_inferred_verdict():
    with pytest.raises(TypeError):
        verdict(signed_propagator=1, physical_propagator=False,
                physical_amplitude=False, exact_obstruction=True)


def test_band_moments():
    assert band_moments(3) == (Q(3, 2), Q(7, 6), Q(5, 4))


def test_form_factor_removable_point():
    assert kernel(acb(-1), "threshold_form_factor")[0] == acb(1)/2


@pytest.mark.parametrize("shape", MODELS)
def test_positive_cut_and_einstein_limit(shape):
    with ctx.workprec(144):
        s = acb(arb("0.001"), arb("1e-20"))
        f, _ = inverse(s, arb(1), arb(0), shape, 0, True)
        g = -1/(s**2 * f)
        assert g.imag > 0
        s = acb(0, arb("1e-25"))
        f, _ = inverse(s, arb(1), arb(0), shape, 0, True)
        assert abs(-1/(s*f)-1) < arb("1e-20")


@pytest.mark.parametrize("shape", MODELS)
def test_frontiers_enclose_exact_equation(shape, interval_results):
    with ctx.workprec(144):
        for gravity, row in interval_results["fixed_alpha_1_over_32"][shape].items():
            lo, hi = map(Q, row["dyadic_endpoints"])
            assert 0 < hi-lo < Q(1, 10**12)
            assert subtraction_moment(ball(lo), shape, gravity) < arb(1)/32
            assert subtraction_moment(ball(hi), shape, gravity) > arb(1)/32


def test_interval_controls(interval_results):
    rows = interval_results["contours"]
    assert len(rows) == 60
    assert sum(row["winding"] for row in rows) == 11
    assert all(row["edge_boxes"] >= 4 for row in rows)
    assert interval_results == json.loads((HERE/"results.json").read_text())["dispersion"]


def test_exact_dual_and_saturator():
    witness = optical_dual()
    d = Q(witness["normalized_real_difference"])
    a0, a4 = map(Q, witness["local_saturator_a"])
    b0, b4 = map(Q, witness["local_saturator_b"])
    assert a0 - a4 == d == Q(25, 3)
    assert b0 == a0**2 and b4 == a4**2
    assert Q(witness["dual_trace"]) == -(b0+b4) == -Q(625, 18)


def test_custody_and_comparators():
    check_chain(REPO, HERE)
    raw, _ = read_pins(REPO)
    score = compare(raw)
    assert score["a5_status"] == "LINK1-CONDITIONAL"
    assert score["a5_c4_mutations"] == [30, 30]
    assert all(x is None for x in score["physical_amplitude_residuals"].values())


def test_mps_spin_two_orthogonality():
    _, mps = read_pins(REPO)
    data = mps_diagnostic(mps)
    assert len(data) == 3
    for row in data.values():
        assert row["defects"][:3] == ["0"]*3 and row["defects"][3] != "0"
        assert row["spin2_projection"] == "0"
        assert arb(row["normalized_J0_optical_margin_upper"]) < 0
