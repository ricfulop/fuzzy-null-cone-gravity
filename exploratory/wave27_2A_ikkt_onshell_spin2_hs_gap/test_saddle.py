from fractions import Fraction

import pytest

from reproduce import audit, exact_json
from saddle import compact_contractions, polarized_residuals, spacetime_double_commutator
from verdict import HOLD


@pytest.mark.parametrize(("axis", "expected"), [(4, 3), (5, -3)])
def test_all_spacetime_components(axis, expected):
    assert spacetime_double_commutator(axis) == [expected] * 4


@pytest.mark.parametrize("radius", [Fraction(3, 8), Fraction(1, 8)])
def test_polarized_radii(radius):
    compact, cubic = compact_contractions()
    assert polarized_residuals([-3] * 4, compact, cubic, radius) == [0] * 10


def test_bad_radius_and_missing_flux_fail_the_exact_equations():
    compact, cubic = compact_contractions()
    with pytest.raises(AssertionError):
        polarized_residuals([-3] * 4, compact, cubic, Fraction(1, 4))
    with pytest.raises(AssertionError):
        polarized_residuals([-3] * 4, compact, [0] * 3, Fraction(3, 8))


def test_exact_classical_solution_cannot_fill_quantum_poles():
    results = audit()
    assert results["evidence"]["admissible_saddle"]
    assert results["verdict"] == HOLD
    assert results["fabricated_proxy_spectrum_used"] is False
    assert results["physical_one_loop"]["saddle_residual"] is None
    for spin, record in results["physical_one_loop"]["higher_spin"].items():
        assert results["soft_tree_compact_singlet"]["compact_laplacian_and_flux_addends"][spin] == [0, 0]
        assert record == {"pole_mass_over_H": None, "stress_source_residue": None}


@pytest.mark.parametrize("invalid", [float("NaN"), float("Inf"), float("-Inf")])
def test_json_rejects_non_rfc_numbers(invalid):
    with pytest.raises(ValueError):
        exact_json({"value": invalid})
