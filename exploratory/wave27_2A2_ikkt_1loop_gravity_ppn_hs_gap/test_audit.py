from fractions import Fraction as Q

import pytest

from audit import calculate, cassini_control, cp_shell, moments, spin_spectrum


@pytest.fixture(scope="module")
def audit():
    return calculate()


@pytest.mark.parametrize("k", range(6))
def test_cp_representation_dimension(k):
    assert sum(cp_shell(k).values()) == (k+1)**3


def test_explicit_finite_matrix_checks(audit):
    assert audit["matrix_blocks_checked"] == 90
    assert audit["CP2_explicit_matrix_eom_checks"] == 24


def test_compact_mixed_sum(audit):
    for row in audit["A"]["compact_rows"]:
        assert Q(row["mixed_sum_at_zero_fiber_mass"]) > 0
        if row["geometry"] == "S2xS2":
            assert Q(row["mixed_sum_at_zero_fiber_mass"]) == 2*(row["N"]**4-1)
    assert audit["A"]["compact_rows"][4]["mixed_sum_at_zero_fiber_mass"] == "2728/35"


def test_soft_moments(audit):
    for row in audit["B"]["compact_rows"]:
        n, m = row["compact_dimensions"]
        dimension = n*n*m*m
        k = Q(3, 4)*dimension*(n*n+m*m-2)
        assert row["str_powers_0_1_2"] == [0, -30*dimension, 90*dimension-60*k]
        assert row["compact_dilation_log_tadpole_over_Omega4_before_external_density"] == 30*k


@pytest.mark.parametrize("n, count", zip(range(2, 7), [1, 4, 9, 16, 16], strict=True))
def test_polarized_modes_and_moments(audit, n, count):
    small, large = [r for r in audit["C"]["compact_rows"] if r["N"] == n]
    assert small["compact_transverse_tree_negative_count"] == count
    assert large["compact_transverse_tree_negative_count"] == 0
    assert small["compact_radial_tree_eigenvalue_over_Omega2"] == "-1/16"
    assert large["compact_radial_tree_eigenvalue_over_Omega2"] == "3/16"
    for row in (small, large):
        str_moments = row["str_powers_0_1_2"]
        assert list(map(Q, str_moments["published"])) == [0, 0, Q(n*n, 512)]
        assert Q(str_moments["requested_same_orientation"][1]) == -4*n*n


def test_exact_controls():
    assert spin_spectrum(1, 2) == {-2: 1, -1: 3, 1: 5}
    assert moments([(10, 2)], [(1, 2)], [(16, 2)]) == [0, 0, 0]
    roots = cassini_control()
    for key in ("positive_scalar_relative_residue_strict_upper",
                "negative_scalar_relative_residue_strict_lower"):
        e = Q(roots[key])
        assert abs(4*e/(1+2*e)) == Q(23, 1_000_000)


def test_unknowns_stay_ungraded(audit):
    assert audit["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert audit["link1"] == "WITHHELD"
    assert audit["fabricated_proxy_spectrum_used"] is False
    for branch in "ABC":
        assert all(value is None for value in audit[branch]["physical"].values())
