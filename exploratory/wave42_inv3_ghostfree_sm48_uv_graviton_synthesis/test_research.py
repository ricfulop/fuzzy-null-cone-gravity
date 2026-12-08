from fractions import Fraction
from itertools import product
from pathlib import Path

from flint import acb, arb, ctx
import pytest

from continuum import continuum_results
from dispersion import CASES, model, rectangle_winding
from link1 import link1_results
from verdict import classify


@pytest.mark.parametrize("key,name,bounds,expected", CASES)
def test_certified_rectangle(key, name, bounds, expected):
    with ctx.workprec(112):
        result = rectangle_winding(name, bounds)
    assert result["winding"] == expected, key
    assert result["edge_boxes"] >= 4


def test_cut_domain_guard():
    with pytest.raises(ValueError, match="first-sheet"):
        rectangle_winding("matter", (0, 1, -1, 1))


@pytest.mark.parametrize("name", ("matter", "log_enhanced", "regge_tail", "fractional_power"))
def test_grav_additions_preserve_positive_cut(name):
    with ctx.workprec(112):
        for x in ("0.01", "0.9", "1.01", "3", "100"):
            s = acb(x, "1e-10")
            pi = model(s, True, name)[0]
            assert pi.imag > 0
            if name != "matter":
                assert (pi - model(s, True, "matter")[0]).imag > 0


def test_essential_example_retains_cut_floor_and_grows():
    with ctx.workprec(112):
        floor = 73 / (480 * arb.pi())
        for x in ("0.01", "0.9", "1.01", "3", "100"):
            pi, _ = model(acb(x, "1e-10"), True, "essential")
            assert pi.imag > floor
        from dispersion import inverse_f
        f, _ = inverse_f(acb(-20), True, "essential")
        assert abs(1 / (400 * f)) > 100000


def test_continuum_scope():
    result = continuum_results()
    assert float(result["spin4_weight_below_planck"]) > 0
    assert Fraction(result["small_s_F0_over_s_squared"]) == Fraction(5, 96)
    assert result["physical_helicity_match_residual"] is None
    assert result["restricted_farkas"] == {"y": "-1", "yT_A": "0", "yT_b": "-1"}


def test_exact_wave25_links():
    result = link1_results(Path(__file__).resolve().parents[2])
    assert len(result["pinned_sha256"]) == 9
    assert result["A5_c1"] == "2801/100"
    assert result["A1c_g2_c1"] == "3243/125"
    assert Fraction(result["A1c_mixed_c1"]) == Fraction(19191, 250)
    assert result["A5_C4_mutations"] == [30, 30]
    assert result["A5_global_verdict"] == "LINK1-CONDITIONAL"
    assert not any(result["physical_residuals"].values())
    assert result["W_RFF_pinned_status"] == "OPEN"


def test_frozen_binary_verdict():
    labels = [classify(*gates) for gates in product((False, True), repeat=6)]
    assert labels.count("WALL_BROKEN_CONSTRUCTIVE") == 4
    assert labels.count("EXACT_HERGLOTZ_NOGO_PROVED") == 15
    assert labels.count("PARTIAL_BREAKTHROUGH") == 45
    with pytest.raises(TypeError):
        classify(1, True, True, True, True, True)
