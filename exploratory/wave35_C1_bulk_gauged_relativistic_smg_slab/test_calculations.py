"""Regressions for the compact Gauss reduction and the relativistic control."""

import json

import numpy as np
from numpy.testing import assert_allclose

from reproduce import OUT
from slab import build, green_control
from sources import custody, link1
from symmetry import diagnostics
from verdict import OBSTRUCTION, decide
from wilson import blocks, hamiltonian


def test_free_squared_dispersion_and_corner_threshold():
    p = [0.43, -0.29, 0.4]
    d, _ = blocks(4, p)
    h = hamiltonian(4, p)
    expected = np.repeat(np.sum(np.sin(p)**2) + np.linalg.svd(d, compute_uv=False)**2, 4)
    assert_allclose(np.linalg.eigvalsh(h @ h), sorted(expected), rtol=1e-13, atol=1e-13)
    assert np.min(abs(np.linalg.eigvalsh(hamiltonian(4, [np.pi,0,0])))) >= 0.25


def test_bulk_gauge_hops_are_active_and_dress_both_faces():
    h, _, electric, *_ = build(3, 2, "uniform", 4.0)
    elements = h.tocoo()
    assert h.shape == (2208, 2208)
    assert (h - h.T).nnz == 0
    assert np.max(abs(elements.data * (electric[elements.row] - electric[elements.col]))) > 0
    result = green_control(2, "uniform", 0.0)
    assert result["car_diagonal_error"] < 1e-12
    assert result["positive_imaginary_resolvent_residual_max"] < 1e-9
    assert result["responses"][0]["between_wall_elementary_magnitude"] > 0
    assert result["full_Lehmann"].keys() == {"-1", "1"}


def test_spinful_charge_mismatch_and_triality():
    charge = diagnostics()
    assert charge["weak_index_three_families_3B_L"] == [9,3]
    assert charge["unit_instanton_three_family_triality"] == 0
    assert charge["three_family_vertex_nonzero"]
    for name, triality in (("V_q", [0]), ("V_l", [0]), ("QQQL", [1]), ("uude", [2])):
        assert charge["vertices"][name]["triality"] == triality
        assert not any(charge["vertices"][name]["nonzero_terms_in_commutators"].values())
    assert charge["spinful_lepton_atom"]["ground_degeneracy"] == 1


def test_final_interface_is_scoped_and_keeps_custody():
    value = json.loads((OUT / "w35c1_interface.json").read_bytes())
    assert value["custody"] == custody()
    assert value["link1_floor"] == link1()
    assert value["verdict"] == decide(value["evidence"]) == OBSTRUCTION
    assert not value["golterman_shamir"]["physical_interacting_resolution"]
    assert value["tracked_cloud_runs"] == value["remote_cloud_spend_usd"] == 0
