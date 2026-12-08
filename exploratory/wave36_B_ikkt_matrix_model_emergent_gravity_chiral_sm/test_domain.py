"""Regression checks for the exact finite constructions and scoped comparisons."""
from fractions import Fraction as Q

import pytest

from chirality import calculate as chirality, gauge_control
from covariant import cutoff, diagonal_saddles
from floor import verify as verify_floor
from loop import matter_control, sphere_loop, spin_traces
from observables import calculate as observables


@pytest.mark.parametrize(("n", "cap", "dim", "rank"), [(0, 0, 1, 1), (0, 6, 140, 49), (2, 6, 196, 63)])
def test_fock_projection_defect_from_explicit_matrix(n, cap, dim, rank):
    actual = cutoff(n, cap)
    assert actual["matrix_dimension"] == dim
    assert actual["defect_rank"] == actual["defect_operator_norm"] == rank


def test_lorentzian_metric_signs_and_modes():
    timelike, spacelike, null, coincident = diagonal_saddles()
    assert timelike["transverse_metric_inertia"] == [9, 0, 0]
    assert spacelike["transverse_metric_inertia"] == [8, 1, 0]
    assert null["transverse_quotient_metric_inertia"] == [8, 0, 0]
    assert [row["linearized_eom_nullity"] - row["gauge_orbit_dimension"]
            for row in (timelike, spacelike, null, coincident)] == [0, 0, 8, 10]
    assert coincident["gaussian_nonzero_mode_log_coefficient"] is None


def test_compact_spectrum_exposes_off_shell_singularity():
    result = sphere_loop(2)
    assert result["signed_log_weights"] == {
        "0": "5/2", "1": "-8", "2": "15/2", "4": "-5/2", "6": "1/2",
    }
    assert result["newton_trace_over_top_laplacian"] == "3"


def test_character_and_first_surviving_order():
    result = spin_traces()
    assert all(row["weighted_moments_F0_to_F5"][:4] == ["0"] * 4 for row in result)
    assert result[0]["weighted_moments_F0_to_F5"][4] == "3/2"
    assert result[1]["weighted_moments_F0_to_F5"][4] == "0"
    assert result[2]["weighted_moments_F0_to_F5"][5] == "-3600"


def test_finite_chirality_mirror_spectrum():
    rows = {row["geometry"]: row for row in chirality()}
    expected = {"sphere_adjoint": 4, "torus_2_adjoint": 8, "torus_4_adjoint": 8,
                "squashed_cp2_adjoint": 7, "squashed_cp2_to_point": 3,
                "sphere_product_intersection": 1, "sphere_product_intersection_rescaled": 1,
                "orthogonal_spheres": 0, "orthogonal_spheres_shifted": 0}
    assert rows.keys() == expected.keys()
    for name, count in expected.items():
        row = rows[name]
        assert row["trace_gamma"] == 0 and row["nullity_plus"] == row["nullity_minus"] == count


def test_stack_assignment_only_reproduces_charge_roster():
    data = gauge_control()
    assert list(data["hypercharge_times_6"].values()) == [1, -4, 2, -3, 6, 0]
    assert data["extra_relative_u1_count"] == 3


def test_scoped_eft_values():
    result = matter_control()
    assert result["conventional_Weyl_log_coefficient"] == "73/30"
    assert result["conventional_R2_log_coefficient_xi0"] == "1/18"
    assert result["benchmarks"][2]["local_stelle_mass_over_Mp"] == pytest.approx(0.720917, rel=1e-6)
    assert result["benchmarks"][2]["local_stelle_pole_relative_residue"] == -1


def test_observation_translations():
    result = observables()
    assert result["linear_tensor_response"][3]["mirage_source_response"] == "1/99"
    assert result["EG"][0]["measurement_over_GR"] == "360/401"
    assert result["open_flrw"]["conditional_curvature_radius_over_hubble_radius_lower"] == pytest.approx(36.86, abs=0.01)


def test_live_audited_floor():
    result = verify_floor()
    assert len(result["pins"]) == 5
    assert result["c4_pinned_mutations_killed"] == 30
    assert Q(result["schemes"]["1e-6"]["A5_Mb"]) == Q("484.7891076")
