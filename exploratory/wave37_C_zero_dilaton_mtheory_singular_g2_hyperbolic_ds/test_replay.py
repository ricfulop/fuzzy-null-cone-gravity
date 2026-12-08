from fractions import Fraction

import pytest

from reproduce import independent_imports, measurements
from verdict import HOLD


@pytest.fixture(scope="module")
def replay():
    return measurements()


@pytest.mark.parametrize("mode", ["one_tuned", "one_rounded", "one_positive_tilt",
                                  "one_negative_tilt"])
def test_one_modulus_exact_flat_phase(mode, replay):
    row = replay["g2"][mode]
    assert min(row["mass_squared_over_m32_squared"]) == 0
    assert sum(v > 0 for v in row["mass_squared_over_m32_squared"]) == 3


def test_two_modulus_phase_changes_the_hessian(replay):
    rows = replay["g2"]
    aligned, opposite = (rows[key] for key in
                         ("two_positive_tilt", "two_opposite_phase_positive_tilt"))
    assert aligned["V_over_M4_to_fourth"] > 0
    assert opposite["V_over_M4_to_fourth"] > 0
    assert min(aligned["mass_squared_over_m32_squared"]) < 0
    assert all(x > 0 for x in opposite["mass_squared_over_m32_squared"])
    assert all(s > 1 for s in opposite["cycle_volumes_l11_cubed"])
    assert rows["two_opposite_phase_negative_tilt"]["V_over_M4_to_fourth"] < 0


def test_g2_negative_detunings_and_tuned_benchmark(replay):
    rows = replay["g2"]
    assert rows["one_tuned"]["m32_TeV"] == pytest.approx(57.3, abs=0.1)
    assert rows["one_negative_tilt"]["V_over_M4_to_fourth"] < 0
    assert rows["two_negative_tilt"]["V_over_M4_to_fourth"] < 0
    assert rows["two_opposite_phase_tuned"]["V_over_M4_to_fourth"] == 0


def test_exact_radion_window(replay):
    vol = replay["hyperbolic"]["volume"]
    assert Fraction(vol["minimum_canonical_m2_normalized_exact"]) == Fraction(10, 7)
    assert vol["positive_minimum_flux_ratio"] == ["9/7", "3"]
    assert vol["barrier_v"] > float(Fraction(vol["minimum_v_exact"]))


def test_patch_stability_of_the_discretized_constraint(replay):
    patch = replay["hyperbolic"]["radial_patch"]
    control = patch["mesh_sequence"][-1]
    assert max(patch["held_out_excited_relative_errors"]) < 0.05
    assert 1 < patch["Rc_at_filled_end_over_l11"] < 2
    assert control["warp_min_mean_max"][0] > 0
    assert control["constraint_max_absolute_residual"] < 1e-11
    assert control["V_over_inverse_G_in_l11_units"] == pytest.approx(control["C_l11_squared"]/4)
    assert control["warp_response_spectral"] == pytest.approx(
        control["warp_response_finite_difference"], rel=0.001)
    assert control["C_ell_squared"] > 1


def test_exact_floor_and_fail_closed_contract(replay):
    assert replay["link1_floor"]["sha256_count"] == 5
    assert replay["link1_floor"]["c4_negative_determinant"] == "-95/256"
    assert len(replay["link1_floor"]["replayed_corridors"]) == 3
    assert replay["verdict"] == HOLD
    assert replay["link1_status"] == "LINK1-CONDITIONAL"
    assert not any(replay[key] for key in [
        "link1_full_pass", "link3_full_pass", "link4_day0_pass", "fabricated_proxy_spectrum_used"])
    assert replay["gate5_credit"] == "OPEN"


def test_independent_imports_and_certificate(replay):
    assert independent_imports() == ["argparse", "fractions", "json", "mpmath", "numpy", "pathlib", "scipy"]
    assert replay["independent"]["hyperbolic"]["max_radial_absolute_difference"] < 2e-7
    assert len(replay["independent"]["g2"]) == 10
    assert replay["lean"] == {"version": "4.36.0", "theorems": 16, "external_imports": 0,
                              "warnings": 0, "live_mutations_rejected": 12}
