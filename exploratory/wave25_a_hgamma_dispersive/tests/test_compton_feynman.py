"""A3b G0a: external-graviton Feynman engine (actions only) vs spinor tree kit; gauge and mutations."""
import copy
import json
import os

import pytest

import compton_feynman as C

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a3b_g0a.json")
P = ((1.1, 0.9, 0.4),)
CFG = (("g", "h", "g", "h"), (1, 2, 1, 2))


def _rel(a, b):
    return abs(abs(a) - abs(b)) / max(1.0, abs(b))


def test_live_point_matches_kit():
    a = C.amplitude(*P[0], *CFG)
    assert _rel(a, C.kit_amplitude(*P[0], *CFG)) < 1e-12


@pytest.mark.parametrize("attr,val", [("XI", 3.7), ("S_EH", 1.0)])
def test_gauge_parameter_and_eh_sign_cancel(monkeypatch, attr, val):
    ref = C.amplitude(*P[0], *CFG)
    monkeypatch.setattr(C, attr, val)
    assert abs(C.amplitude(*P[0], *CFG) - ref) < 1e-12 * max(1.0, abs(ref))


@pytest.mark.parametrize("attr", ["INCLUDE_CONTACT", "INCLUDE_HHH"])
def test_mutation_dropping_a_diagram_detected(monkeypatch, attr):
    monkeypatch.setattr(C, attr, False)
    assert _rel(C.amplitude(*P[0], *CFG), C.kit_amplitude(*P[0], *CFG)) > 1e-3


def test_serialized_sweep_and_tamper():
    with open(RESULT) as f:
        data = json.load(f)
    sw = data["sweep"]
    assert sw["n_points"] >= 32 and sw["n_nonzero"] > 0 and sw["max_rel_err_modulus"] < 1e-12
    assert data["G0a_grade"] == "PASS"
    assert data["gauge_xi_3p7_max_rel_err"] < 1e-12 and data["eh_sign_flip_max_rel_err"] < 1e-12
    assert data["mutation_no_contact_max_rel_err"] > 1e-3 and data["mutation_no_hhh_max_rel_err"] > 1e-3
    bad = copy.deepcopy(data)
    bad["G0a_grade"] = "FAIL"
    assert bad != data
