"""Regression checks on the independent certificates and replay inputs."""
import math
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from angular import bracket, full_potential
from source_audit import moment_checks
from thermal import osc_floquet


def test_complex_squared_overlap_can_reverse_the_sign():
    values = {"lH": .1, "lS": .1, "lPQ": .1, "lP1": .05, "lP2": .05, "lP12_5i": .2}
    def coupling(name):
        return values.get(name, 0.)
    zero = np.zeros(2)
    doublet = np.array([.5, 0.])
    positive = full_potential(coupling, zero, 0., 0., doublet, np.exp(1j*math.pi/4)*doublet)
    negative = full_potential(coupling, zero, 0., 0., doublet, np.exp(-1j*math.pi/4)*doublet)
    bound, _, minor, _ = bracket(coupling, (True,True,True,True,True))
    assert positive > 0 > negative >= bound
    assert minor < 0


def test_partner_portal_reduces_only_active_subspace():
    values = {"lH": .3, "lS": .2, "lPQ": .4, "lP1": .25, "lP2": .4, "lP12_6r": .7}
    def coupling(name):
        return values.get(name, 0.)
    assert bracket(coupling, (True,True,False,True,False))[0] > 0.
    assert bracket(coupling, (True,True,False,True,True))[0] < 0.


def test_crossing_sample_integrals():
    assert max(row["relative_error"] for row in moment_checks().values()) < 1e-8


def test_vacuum_floquet_peak():
    result = osc_floquet()
    assert result["max_dimensionless_amplitude_exponent"] == pytest.approx(.03598, rel=.001)
    assert 1.5 < result["kappa_squared"] < math.sqrt(3.)
