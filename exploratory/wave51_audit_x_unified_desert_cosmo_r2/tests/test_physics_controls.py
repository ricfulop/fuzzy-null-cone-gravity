import importlib.util
from pathlib import Path

import numpy as np
import pytest

LANE = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, LANE/f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_sm_two_loop_group_coefficients():
    beta, matrix = load("gauge_sweep").coefficients(())
    np.testing.assert_allclose(beta, [41/10,-19/6,-7], rtol=1e-14)
    np.testing.assert_allclose(matrix, [[199/50,27/10,44/5],[9/10,35/6,12],[11/10,9/2,-26]],
                               rtol=1e-14)


def test_angular_bound_detects_missing_portal_counterexample():
    bound = load("quartics").orthant_bound
    diagonal = [0.0143,0.05]
    assert bound(diagonal,[[0,0.07],[0.07,0]]) > 0
    assert bound(diagonal,[[0,-0.07],[-0.07,0]]) < 0
    assert sum(diagonal)-0.07 < 0


def test_independent_optical_normalization():
    moments = load("physics").optical_moments()
    assert moments["photon_forward_calibration"] == pytest.approx(2/45,rel=1e-8)
    for key,expected in (("hg_moments_scalar_dirac",(1/25200,11/50400)),
                         ("hf_moments_heavy_scalar_fermion",(1/1600,13/19200))):
        for row,target in zip(moments[key],expected,strict=True):
            assert sum(row) == pytest.approx(target,rel=1e-8)
