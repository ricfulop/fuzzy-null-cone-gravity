from pathlib import Path

import numpy as np
import pytest

from checks import low_dimension_controls, published_controls
from contour import Contour, Integrand, validations
from gem import ANSAETZE, coefficients
from planar import diagrams
from reference_model import pf_skew
from summarize import CONTOURS, read
from verdict import grade


def test_analytic_jacobian_and_toy():
    data = validations()
    assert data["jacobian_checks"] == 48
    assert data["max_complex_logdet_error"] < 1e-13
    assert data["max_finite_difference_error"] < 1e-8
    assert max(t["deformed_error"] for t in data["toy"]) < 1e-10


@pytest.mark.parametrize("radii,point", [((1.,), [1.01, 0., 0.]),
                                        ((1., 1.), [1.01, .2, 0.]),
                                        ((1., 1.), [.3, 1.01, 0.])])
def test_boundary_identity(radii, point):
    chart = Contour(radii, 1, 2, np.array([.5, .3, .1]), (.7, .8))
    vec, jac = chart.map(point)
    np.testing.assert_array_equal(vec, point)
    assert jac == 0


@pytest.mark.parametrize("lorentzian", [False, True])
def test_holomorphic_kernel_and_pfaffian_square(lorentzian):
    integrand = Integrand(3, lorentzian)
    x = np.random.default_rng(769).normal(size=80) * (.25+.03j)
    matrix = integrand.model.matrix(integrand.model.adjoint(x.reshape(10, 8)))
    np.testing.assert_allclose(matrix + matrix.T, 0, atol=5e-15)
    pf_phase, pf_log = pf_skew(matrix)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        determinant, logabs = np.linalg.slogdet(matrix)
    assert np.isfinite(logabs) and np.isfinite(determinant)
    assert abs(pf_phase**2 - determinant) < 1e-11
    assert abs(2*pf_log - logabs) < 1e-10
    value = integrand.eval(x)
    rescaled = integrand.eval((1+.1j)*x)
    assert np.allclose(rescaled[2][1:], (1+.1j)**4 * value[2][1:])
    matrices = integrand.model.basis
    field = np.einsum("ma,aij->mij", x.reshape(10, 8), matrices)
    comm = field[:, None] @ field[None, :]
    comm = comm - comm.swapaxes(0, 1)
    independently = -.25 * np.einsum("a,b,abij,abji->", integrand.metric, integrand.metric, comm, comm)
    assert np.isclose(value[2][1], 4*independently)


def test_fixed_benchmark_crosscheck():
    for name, expected in [("lorentzian_su4_cutoff_0p5", 1.575743610487773),
                           ("lorentzian_su4_cutoff_1", 1.321812019027321)]:
        assert read(name + ".json")["real"]["snr"] == pytest.approx(expected, abs=1e-11)


def test_first_order_10d_and_planar_topology():
    spec = next(a for a in ANSAETZE if a.label == "SO7_Kawai")
    assert coefficients(spec)[0][0] == {
        (2, 0, 0): 21, (1, 1, 0): 21, (0, 2, 0): 3,
        (1, 0, 2): -56, (0, 1, 2): 24,
    }
    assert diagrams(3)[1] == {(3, 0): 1728, (2, 2): 864, (1, 4): 2448, (0, 6): 25920}
    assert all(row["exact_first_order"] for row in low_dimension_controls().values())


def test_gem_literature_and_even_order_statuses():
    rows = read("gem_results.json")
    assert all(max(x.values()) < 1e-6 for x in published_controls(rows).values())
    assert len([r for r in rows if r["status"] == "SINGULAR_FERMION_GAUSSIAN"]) == 2
    for r in rows:
        for x in r["roots"]:
            assert float(x["residual"]) < 1e-25


def test_strict_json_and_live_summary():
    for path in Path(__file__).resolve().parent.glob("*.json"):
        read(path.name)
    for name, _ in CONTOURS:
        assert read(name + ".json")["rows"] >= 128
    result = read("summary.json")
    assert grade(result["signals"]) == result["verdict"]
    assert result["link2_full_pass_granted"] is False
