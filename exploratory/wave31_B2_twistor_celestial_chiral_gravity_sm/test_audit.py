import pytest
import sympy as s

from audit import a, b, c, y, q, r4, calculate, t, x
from reproduce import verify_provenance, record


@pytest.fixture(scope="module")
def results():
    return calculate()


def test_three_generation_spin_index(results):
    all_rows = results["SM_6D_spin_index"]
    same = all_rows["same_positive_chirality"]
    assert same["signed_dimension"] == 45
    polynomial = s.Poly(same["I8_vector_tangent_traces"], a, b, c, y, q, r4)
    assert polynomial.coeff_monomial(y*c) == s.Rational(1, 3)
    assert polynomial.coeff_monomial(y**2*a) == s.Rational(11, 24)
    assert polynomial.coeff_monomial(y**2*b) == s.Rational(1, 4)
    assert polynomial.coeff_monomial(y**4) == s.Rational(95, 432)
    assert polynomial.coeff_monomial(q*y**2) == s.Rational(-5, 48)
    assert polynomial.coeff_monomial(r4) == s.Rational(1, 128)
    assert all_rows["with_three_positive_sterile_neutrinos"]["signed_dimension"] == 48
    assert all_rows["same_chirality_with_ordinary_Higgs"] == same
    alt = all_rows["opposite_chirality_control_with_three_negative_sterile_neutrinos"]
    assert alt["signed_dimension"] == alt["odd_color_cubic_coefficient"] == 0


def test_trace_identities_and_rank(results):
    classical, exceptional = results["classical"], results["exceptional"]
    assert classical["SU(2)"]["lambda_vs_defining_squared"] == 8
    assert classical["SU(3)"]["lambda_vs_defining_squared"] == 9
    assert classical["SO(8)"]["lambda_vs_defining_squared"] == 3
    assert classical["Sp(1)"]["lambda_vs_defining_squared"] == 8
    assert classical["SO(10)"]["lambda_vs_defining_squared"] is None
    assert exceptional["E8"]["lambda_vs_adjoint_squared"] == s.Rational(1, 100)
    assert results["published_holomorphic_field_content"]["SM_with_one_eta_determinant"] != 0


def test_poles_and_loops(results):
    ghost = results["poles"]
    assert ghost["residue_at_zero"] == -ghost["residue_at_mass_squared"] == -1/t
    assert ghost["auxiliary_pure_fourth_order_determinant"] == -x**2
    assert ghost["fixed_source_mass_limit"] == 0
    assert results["loops"]["minimal_SM"]["all_plus_coefficient_relative_to_pure_GR"] == -30


def test_frozen_reducer_and_provenance(results):
    outcome = record(results, verify_provenance())
    assert outcome["verdict"] == "SCOPED_OBSTRUCTION_4D_TWISTOR_CELESTIAL"
    assert not outcome["link1_full_pass_granted"]
    assert not outcome["fabricated_proxy_spectrum_used"]
    assert outcome["gate5_credit"] == "OPEN"
