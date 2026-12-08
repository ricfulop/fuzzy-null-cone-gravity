from fractions import Fraction

import numpy as np
import pytest

from boost import arb_diagonal, opnorm, pareto, petz_rotation
from entropy import run_entropy
from qpr import bell_control, pentagons


def test_transition_coefficients():
    signed = {j: Fraction(x["exact"]) for j, x in arb_diagonal()["transition_diagonals"].items()}
    assert sum(signed.values()) == -5
    assert 5 + signed["3->2"] == Fraction(50, 7)


def test_reference_dependent_Petz_preserves_positive_success_block():
    w = np.array([1., 0.15, 0.])
    u = petz_rotation(w, [0, 1]).toarray()
    assert opnorm(u.conj().T @ u - np.diag([1., 1., 0.])) < 1e-14
    assert abs(u[1, 0]) > 0.01
    assert np.array_equal(petz_rotation(np.array([1., 0., 0.]), [0, 1]).toarray(),
                          np.diag([1., 0., 0.]))


def test_pareto_dominance_checks_all_objectives():
    cases = [dict(x=0, y=5), dict(x=2, y=3), dict(x=2, y=2), dict(x=5, y=1)]
    assert pareto(cases, ["x", "y"]) == [0, 2, 3]


def test_exact_fusion_and_marginal_obstruction():
    assert pentagons()["nonempty_total_charge_sectors"] == 106
    bell = bell_control()
    assert bell["achieving_acceptances"] == pytest.approx([0.75, 0.75])
    assert bell["pair_L1_spectral"] == 0


def test_finite_jump_and_same_stress():
    evidence = run_entropy()
    jump = next(r for r in evidence["rows"] if r["q"] == "3/4")
    assert jump["linear_Sgen_delta_nats"] == pytest.approx(-0.5493061443340549)
    assert jump["nonlinear_area_delta_nats"] == 0
    assert evidence["same_stress_coherent_entropy_gap_nats"] > 0.1
    assert evidence["noncommuting_path"]["endpoint_commutator_Frobenius"] > 0
